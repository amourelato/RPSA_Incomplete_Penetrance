"""
Family-aware test of the association between predicted WT RPSA expression
group and spleen phenotype.

Requirements:
- numpy==1.26.0
- pandas==2.1.1
- scipy==1.11.3



"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logsumexp


N_SIMS = 100_000          #B, number of null simulations
SEED = 2026               
RUN_SENSITIVITY = True    #repeat the test over the grid of fixed sigma_b values
SIGMA_GRID = [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0]

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
INPUT_PATH = REPO_ROOT / "data" / "Individual_Blocks_Group_Phenotype" / "ICA_Cohort_regression_analysis.tsv"
OUTPUT_DIR = REPO_ROOT / "results" / "Family_Aware_Regression_Outputs"

# Column names expected in the .tsv file.  Edit these if yours differ.
COLUMN_NAMES = {
    "id": "Individual",
    "block": "Block",
    "variant": "Pathogenic_variant",
    "group": "WT_expression_group",
    "spleen": "Phenotype",
}

# Number of Gauss-Hermite points used to integrate over the random intercept.
N_QUADRATURE_POINTS = 40


def code_variant_type(value):
    """Return U = 1 for a 5'UTR variant and U = 0 for a coding variant."""
    text = str(value).strip().lower()
    if text in ("1", "5utr", "5'utr", "5_utr", "utr", "5′utr"):
        return 1
    if text in ("0", "coding", "cds", "coding_sequence"):
        return 0
    raise ValueError(f"Do not know how to code variant_type = {value!r}")


def code_expression_group(value):
    """Return G as an integer 0-3 (accepts 2, '2', 'G2', 'g2')."""
    text = str(value).strip().upper().lstrip("G")
    return int(text)


def code_spleen(value):
    """Return Y = 1 for a normal spleen and Y = 0 for ICA."""
    text = str(value).strip().lower()
    if text in ("1", "spleen", "normal", "normal_spleen", "present"):
        return 1
    if text in ("0", "ica", "asplenia", "absent"):
        return 0
    raise ValueError(f"Do not know how to code spleen = {value!r}")


def load_data(tsv_path):
    """
    Read the .tsv file and return a tidy table with columns:
        id, block, U, G, Y, block_index
    block_index is 0, 1, 2, ... (one integer per sibling block), which is
    what the model code uses to know who shares a random intercept.
    """
    raw = pd.read_csv(tsv_path, sep="\t", dtype=str)

    missing = [name for name in COLUMN_NAMES.values() if name not in raw.columns]
    if missing:
        raise ValueError(f"Missing column(s) in {tsv_path}: {missing}. "
                         f"Columns found: {list(raw.columns)}")

    data = pd.DataFrame({
        "id":    raw[COLUMN_NAMES["id"]],
        "block": raw[COLUMN_NAMES["block"]],
        "U":     raw[COLUMN_NAMES["variant"]].apply(code_variant_type),
        "G":     raw[COLUMN_NAMES["group"]].apply(code_expression_group),
        "Y":     raw[COLUMN_NAMES["spleen"]].apply(code_spleen),
    })

    #Block labels may restart within each variant type (e.g. "Block_1" is a
    #coding family AND a different 5'UTR family).  Siblings always share the
    #same variant type, so a block is identified by (variant type, label).
    data["block"] = data["U"].map({0: "coding", 1: "5UTR"}) + "_" + data["block"]

    #Give every sibling block an integer index 0 .. (number of blocks - 1)
    data["block_index"] = pd.factorize(data["block"])[0]
    return data


def describe_data(data):
    """Print counts so you can check the file was read correctly."""
    n_blocks = data["block_index"].nunique()
    block_sizes = data.groupby("block_index").size()
    print(f"Individuals: {len(data)}    Sibling blocks: {n_blocks} "
          f"(singletons: {(block_sizes == 1).sum()}, "
          f"largest block: {block_sizes.max()})")

    table = data.assign(
        variant=data["U"].map({0: "coding", 1: "5'UTR"}),
        phenotype=data["Y"].map({0: "ICA", 1: "spleen"}),
    )
    counts = pd.crosstab([table["variant"], table["G"]], table["phenotype"])
    print("\nPhenotype counts by variant type and expression group:")
    print(counts.to_string())
    print()


def build_design_matrix(data):
    """
    Columns of X:  [ intercept (a) | U (c) | G (delta) ]
    X never changes during the simulation, only Y does.
    """
    intercept = np.ones(len(data))
    X = np.column_stack([intercept, data["U"].to_numpy(), data["G"].to_numpy()])
    return X



def ols_delta(X, y):
    """
    Ordinary least squares via the normal equations  (X'X) beta = X'y.
    Returns delta_hat, the adjusted slope for expression group G.
    This is always finite, even when the data are completely separated,
    which is why it is used as the test statistic instead of beta_G.
    """
    XtX = X.T @ X
    Xty = X.T @ y
    beta_hat = np.linalg.solve(XtX, Xty)   # [a_hat, c_hat, delta_hat]
    delta_hat = beta_hat[2]
    return delta_hat


def block_log_likelihood(y_block, eta_block, sigma_b, nodes, weights):
    """
    Log-likelihood of ONE sibling block, integrating out its random intercept.

    y_block   : outcomes (0/1) of the siblings in this block
    eta_block : alpha + gamma * U  for those siblings (fixed-effect part)
    sigma_b   : standard deviation of the random intercept
    nodes, weights : Gauss-Hermite quadrature points / weights

    Change of variables b = sqrt(2) * sigma_b * x turns the Normal integral
    into the Gauss-Hermite form  (1 / sqrt(pi)) * sum_k w_k f(sqrt(2) sigma x_k).
    """
    b_values = np.sqrt(2.0) * sigma_b * nodes            # candidate b_s values

    # log P(siblings' outcomes | b) at every candidate b value
    log_prob_given_b = np.zeros(len(nodes))
    for y_i, eta_i in zip(y_block, eta_block):
        linear_predictor = eta_i + b_values
        # Bernoulli log-likelihood written stably: y*lp - log(1 + e^lp)
        log_prob_given_b += y_i * linear_predictor - np.logaddexp(0.0, linear_predictor)

    # Average over the Normal distribution of b (weighted sum, on log scale)
    return logsumexp(log_prob_given_b + np.log(weights)) - 0.5 * np.log(np.pi)


def null_model_negative_log_likelihood(alpha, gamma, sigma_b, data, nodes, weights):
    """Sum of block log-likelihoods for the null model, with a minus sign."""
    eta = alpha + gamma * data["U"].to_numpy()
    y = data["Y"].to_numpy()
    block_index = data["block_index"].to_numpy()

    total = 0.0
    for block in np.unique(block_index):
        in_block = block_index == block
        total += block_log_likelihood(y[in_block], eta[in_block], sigma_b, nodes, weights)
    return -total

def fit_null_model(data, fixed_sigma_b=None):
    """
    Fit the null logistic mixed model by maximum likelihood.

    If fixed_sigma_b is None, sigma_b is estimated along with alpha and gamma
    (this is the main analysis).  If a number is given, sigma_b is held at that
    value and only alpha and gamma are estimated (used for the sensitivity
    analysis over a range of sigma_b values).

    sigma_b is optimised on the log scale so it always stays positive.
    Returns a dict with alpha, gamma, sigma_b and the maximised log-likelihood.
    """
    nodes, weights = np.polynomial.hermite.hermgauss(N_QUADRATURE_POINTS)

    if fixed_sigma_b is None:
        def objective(params):
            alpha, gamma, log_sigma_b = params
            return null_model_negative_log_likelihood(
                alpha, gamma, np.exp(log_sigma_b), data, nodes, weights)
        start = [0.0, 0.0, np.log(0.5)]
    else:
        def objective(params):
            alpha, gamma = params
            return null_model_negative_log_likelihood(
                alpha, gamma, fixed_sigma_b, data, nodes, weights)
        start = [0.0, 0.0]

    result = minimize(objective, start, method="Nelder-Mead",
                      options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 20000})
    if not result.success:
        print(f"WARNING: null-model optimiser reported: {result.message}")

    alpha_hat, gamma_hat = result.x[0], result.x[1]
    sigma_b_hat = np.exp(result.x[2]) if fixed_sigma_b is None else fixed_sigma_b
    return {
        "alpha": alpha_hat,
        "gamma": gamma_hat,
        "sigma_b": sigma_b_hat,
        "log_likelihood": -result.fun,
    }

def simulate_one_null_dataset(data, null_fit, rng):
    """
    One simulated replicate under H0:
      1. draw one random intercept b_s ~ N(0, sigma_b^2) for each sibling block
      2. p_i = expit(alpha + gamma * U_i + b_s(i))     (no G term: H0 is true)
      3. Y_i ~ Bernoulli(p_i), independently given the b_s
    """
    n_blocks = data["block_index"].nunique()
    b = rng.normal(loc=0.0, scale=null_fit["sigma_b"], size=n_blocks)

    b_for_each_person = b[data["block_index"].to_numpy()]
    logit_p = null_fit["alpha"] + null_fit["gamma"] * data["U"].to_numpy() + b_for_each_person
    p = expit(logit_p)

    y_simulated = rng.binomial(n=1, p=p)
    return y_simulated


def simulate_null_deltas(data, X, null_fit, n_sims, rng):
    """Repeat the null simulation n_sims times and return all simulated delta_hats."""
    simulated_deltas = np.empty(n_sims)
    for r in range(n_sims):
        y_simulated = simulate_one_null_dataset(data, null_fit, rng)
        simulated_deltas[r] = ols_delta(X, y_simulated)
    return simulated_deltas


def empirical_p_value(simulated_deltas, observed_delta):
    """
    The +1 in the numerator and denominator counts the observed data as one of
    the draws, so the p-value can never be exactly 0 (smallest = 1 / (B + 1)).
    """
    n_at_least_as_extreme = int(np.sum(simulated_deltas >= observed_delta))
    n_sims = len(simulated_deltas)
    p_value = (1 + n_at_least_as_extreme) / (n_sims + 1)
    return p_value, n_at_least_as_extreme



def main():
    """
    Main function

    This function:
    - Loads the cohort (individual, block, variant type, expression group, phenotype)
    - Fits the linear model on the observed data to get the observed slope
    - Fits the null logistic mixed model to estimate alpha, gamma and sigma_b
    - Simulates N_SIMS null datasets and computes the empirical one-sided p-value
    - Optionally repeats the test with sigma_b fixed at each value in SIGMA_GRID
    - Prints a summary and writes it, with the simulated null slopes, to results/

    Returns:
        None
    """

   
    report = []

    def say(text=""):
        print(text)
        report.append(text)

    #Data input
    data = load_data(INPUT_PATH)
    say(f"Input file: {INPUT_PATH}")
    describe_data(data)

    #Linear model + OLS coefficient on the OBSERVED data
    X = build_design_matrix(data)
    observed_delta = ols_delta(X, data["Y"].to_numpy())
    say(f"Observed adjusted slope delta_hat (OLS, Y ~ U + G): {observed_delta:.4f}")
    say("  (change in P(normal spleen) per one-step increase in expression "
        "group, adjusted for variant type)\n")

    #Logistic model + variance under the null 
    null_fit = fit_null_model(data)
    say("Null logistic mixed model  logit(p) = alpha + gamma*U + b_s:")
    say(f"  alpha_hat   = {null_fit['alpha']:.4f}")
    say(f"  gamma_hat   = {null_fit['gamma']:.4f}")
    say(f"  sigma_b_hat = {null_fit['sigma_b']:.4f}   "
        f"(between-block variance = {null_fit['sigma_b'] ** 2:.4f})")
    say(f"  log-likelihood = {null_fit['log_likelihood']:.4f}\n")

    #Simulation 
    say(f"Simulating {N_SIMS:,} datasets under H0 (seed {SEED}) ...")
    rng = np.random.default_rng(SEED)
    simulated_deltas = simulate_null_deltas(data, X, null_fit, N_SIMS, rng)
    say(f"  null delta_hat: mean = {simulated_deltas.mean():.4f}, "
        f"95th pct = {np.percentile(simulated_deltas, 95):.4f}, "
        f"99th pct = {np.percentile(simulated_deltas, 99):.4f}, "
        f"max = {simulated_deltas.max():.4f}\n")

    #P-value 
    p_value, n_extreme = empirical_p_value(simulated_deltas, observed_delta)
    say("RESULT")
    say(f"  {n_extreme} of {N_SIMS:,} null simulations had delta_hat >= "
        f"observed ({observed_delta:.4f})")
    say(f"  one-sided p_hat = (1 + {n_extreme}) / ({N_SIMS:,} + 1) = {p_value:.3g}\n")

    #Optional sensitivity analysis 
    if RUN_SENSITIVITY:
        say(f"Sensitivity analysis: p-value with sigma_b held fixed "
            f"({N_SIMS:,} simulations per value)")
        say(f"{'sigma_b':>8} {'alpha':>8} {'gamma':>8} {'# >= obs':>9} {'p_hat':>12}")
        for sigma_b in SIGMA_GRID:
            fit = fit_null_model(data, fixed_sigma_b=sigma_b)
            rng = np.random.default_rng(SEED)
            deltas = simulate_null_deltas(data, X, fit, N_SIMS, rng)
            p_fixed, n_fixed = empirical_p_value(deltas, observed_delta)
            say(f"{sigma_b:>8.3f} {fit['alpha']:>8.3f} {fit['gamma']:>8.3f} "
                f"{n_fixed:>9d} {p_fixed:>12.3g}")
        say()

    #Export results
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    summary_path = OUTPUT_DIR / "Family_Aware_Regression_Summary.txt"
    summary_path.write_text("\n".join(report) + "\n")
    print(f"Results written to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
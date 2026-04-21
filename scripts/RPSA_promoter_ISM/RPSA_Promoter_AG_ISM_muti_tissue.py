from alphagenome.data import genome
from alphagenome.interpretation import ism
from alphagenome.models import dna_client
from alphagenome.models import variant_scorers
from alphagenome.visualization import plot_components
import numpy as np
from pathlib import Path


API_KEY = '' #replace with valid API key
GENE_NAME = 'RPSA'
VARIANT_STR = 'chr3:39406645:GCCCTTCTTCCGCTCGACTTT>G'
ISM_INTERVAL_STR = 'chr3:39406635-39406725'

#Set list linking ontology to tissue/output file name
TISSUES = [
    ('UBERON:0002190', 'RPSA_CS1_ISM_Adipose_Sub.pdf'),
    ('UBERON:0010414', 'RPSA_CS1_ISM_Adipose_Visc_Oment.pdf'),
    ('UBERON:0007610', 'RPSA_CS1_ISM_Adipose_Tib_Art.pdf'),
    ('UBERON:0006920', 'RPSA_CS1_ISM_Adipose_Eso_Muc.pdf'),
    ('UBERON:0004648', 'RPSA_CS1_ISM_Adipose_Eso_Musc.pdf'),
    ('EFO:0002009', 'RPSA_CS1_ISM_Adipose_Cells_Fibro.pdf'),
    ('UBERON:0008952', 'RPSA_CS1_ISM_Adipose_Lung.pdf'),
    ('UBERON:0011907', 'RPSA_CS1_ISM_Adipose_Muscle_Skel.pdf'),
    ('UBERON:0001323', 'RPSA_CS1_ISM_Adipose_Nerve_Tib.pdf'),
    ('UBERON:0004264', 'RPSA_CS1_ISM_Adipose_Skin_Sun.pdf'),
    ('UBERON:0036149', 'RPSA_CS1_ISM_Adipose_Skin_Not_Sun.pdf'),
    ('UBERON:0002046', 'RPSA_CS1_ISM_Adipose_Thyroid.pdf'),
    ('UBERON:0013756', 'RPSA_CS1_ISM_Whole_Blood.pdf'),
]


def run_ism_for_tissue(scores_ref, ontology_curie):
    """Run in-silico mutagenesis extraction for one tissue ontology."""

    def _extract(adata):
        v = adata.X[
            adata.obs['gene_name'] == GENE_NAME,
            adata.var['ontology_curie'] == ontology_curie,
        ]
        return np.nanmax(v)

    return ism.ism_matrix(
        [_extract(x[0]) for x in scores_ref],
        variants=[v[0].uns['variant'] for v in scores_ref],
    )


def plot_ism_result(ism_result, ism_interval, variant, output_filename):
    """Create and save the ISM SeqLogo plot."""
    fig = plot_components.plot(
        [
            plot_components.SeqLogo(
                scores=ism_result,
                scores_interval=ism_interval,
            )
        ],
        annotations=[plot_components.VariantAnnotation([variant])],
        interval=ism_interval,
        fig_width=10,
    )

    fig.savefig(
        output_filename,
        format='pdf',
        bbox_inches='tight',
    )


def main():
    output_dir = Path(__file__).resolve().parent.parent.parent / 'results' / 'AlphaGenome_ISM_Output'
    output_dir.mkdir(parents=True, exist_ok=True)

    variant = genome.Variant.from_str(VARIANT_STR)
    interval = variant.reference_interval.resize(2**20)
    ism_interval = genome.Interval.from_str(ISM_INTERVAL_STR)

    model = dna_client.create(API_KEY)
    scores_ref = model.score_ism_variants(
        interval,
        ism_interval,
        variant_scorers=[variant_scorers.RECOMMENDED_VARIANT_SCORERS['RNA_SEQ']],
    )

    for ontology_curie, output_filename in TISSUES:
        ism_result = run_ism_for_tissue(scores_ref, ontology_curie)
        plot_ism_result(ism_result, ism_interval, variant, output_dir / output_filename)


if __name__ == '__main__':
    main()

"""Load the checksum-verified public Squidpy/Jackson IMC example."""
from pathlib import Path
import hashlib
import anndata as ad

DATA_PATH = Path(__file__).resolve().parent / 'data' / 'imc.h5ad'
SHA256 = '950c44c785ea86c4262140b0229e0b4f77110a765c3b6874cdb5e0e52973c6fe'


def load_imc():
    if hashlib.sha256(DATA_PATH.read_bytes()).hexdigest() != SHA256:
        raise ValueError('IMC checksum does not match the Squidpy dataset registry')
    data = ad.read_h5ad(DATA_PATH)
    labels = data.obs['cell type'].astype(str)
    # Keep original fine-grained labels alongside the explicit analysis grouping.
    data.obs['cell_type'] = labels.where(~labels.str.contains('tumor', case=False), 'Tumour')
    data.obs['cell_type'] = data.obs['cell_type'].replace({'macrophages': 'Macrophages'})
    # This distributed subset has no sample/patient IDs. Treat it as one example
    # coordinate field; do not infer patient identity or cohort replication.
    data.obs['sample_id'] = 'imc-example-field'
    data.uns['source'] = 'Squidpy IMC subset, Jackson et al., Nature 2020'
    data.uns['coordinate_units'] = 'dataset coordinate units; physical calibration unverified'
    data.uns['sample_id_note'] = 'Analysis field ID assigned locally; original sample IDs absent'
    return data

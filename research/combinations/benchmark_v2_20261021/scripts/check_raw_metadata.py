"""Verify canonical metadata using the original audited label normalization."""
import anndata as ad
import numpy as np
import pandas as pd
from common import ROOT, RESOURCES, write_json

b = RESOURCES.parent / 'cytokine_combinations_20261008'
s = ROOT / 'PBMC/shared'
a = ad.read_h5ad(b / 'raw/Integrated_raw.h5ad', backed='r')
o = pd.read_csv(s / 'obs.tsv', sep='\t', index_col=0)
m = pd.read_csv(b / 'audit/full_validated/canonical_metadata.tsv.gz', sep='\t', index_col=0)
bmap = {f'Donor {i} {label}': f'H{i}D{day}' for i in [1, 2, 3] for label, day in [('acute', 2), ('chronic', 7)]}
checks = dict(
    batch_normalized=np.array_equal(a.obs.batch.astype(str).map(bmap).to_numpy(), o.batch.to_numpy()),
    condition_whitespace_normalized=np.array_equal(a.obs.perturbation.astype(str).str.replace(' ', '', regex=False).to_numpy(), o.condition.to_numpy()),
    barcode_order=np.array_equal(a.obs_names.astype(str), o.barcode.astype(str).to_numpy()),
    canonical_celltype=np.array_equal(m.cell_type.astype(str).to_numpy(), o.cell_type.astype(str).to_numpy()),
    canonical_source_rows=np.array_equal(m.source_row.to_numpy(), o.source_row.to_numpy()),
    gene_column_identity=list(a.var_names[np.load(s / 'gene_columns.npy')]) == (s / 'genes.txt').read_text().splitlines())
for col in ['n_genes', 'n_genes_by_counts', 'total_counts', 'total_counts_mt', 'pct_counts_mt']:
    checks[col] = bool(np.allclose(a.obs[col], o[col], equal_nan=True))
assert all(checks.values()), checks
a.file.close()
write_json(ROOT / 'audit/raw_metadata_identity.json', dict(checks=checks, passed=True,
    note='Raw batch labels and perturbation whitespace differ by design; normalized using original full_validated contract. Celltype annotation comes from validated Integrated_.h5ad, not raw.obs.'))
print(checks)

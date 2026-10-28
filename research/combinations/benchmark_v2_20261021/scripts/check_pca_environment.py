"""Run in CellFlow environment to verify cross-version frozen PCA numerics."""
import joblib
import numpy as np
import sklearn
from common import ROOT, write_json

s = ROOT / 'PBMC/shared'
p = joblib.load(s / 'pca.joblib')
x = np.load(s / 'expression.npy', mmap_mode='r')
z = np.load(s / 'pca.npy', mmap_mode='r')
ids = np.random.default_rng(142).choice(len(x), 1000, False)
y, cached = x[ids], z[ids]
assert not p.whiten
proj = p.transform(y)
manual = (y - p.mean_) @ p.components_.T
back = p.inverse_transform(cached)
errors = dict(projection_vs_saved_max_abs=float(abs(proj - cached).max()),
              projection_vs_linear_formula_max_abs=float(abs(proj - manual).max()),
              inverse_vs_linear_formula_max_abs=float(abs(back - (cached @ p.components_ + p.mean_)).max()))
assert errors['projection_vs_saved_max_abs'] < 5e-4
assert errors['projection_vs_linear_formula_max_abs'] < 5e-4
assert errors['inverse_vs_linear_formula_max_abs'] < 5e-5
value = dict(environment='cellflow', sklearn_version=sklearn.__version__, source_fit_version='1.9.1',
             n_test_rows=len(ids), passed=True, whiten=bool(p.whiten), errors=errors,
             scope='numerical verification of this frozen PCA transform/inverse; not a general pickle-compatibility guarantee')
write_json(ROOT / 'audit/pca_cross_environment_check.json', value)
np.savez_compressed(ROOT / 'audit/pca_portable_arrays.npz', components=p.components_, mean=p.mean_,
                    explained_variance=p.explained_variance_, explained_variance_ratio=p.explained_variance_ratio_)
print(value)

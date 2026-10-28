"""Load frozen scANVI checkpoints without deriving classifier size from a tiny subset."""
import anndata as ad
import numpy as np
import scvi


def load_frozen_reference(ref, accelerator='gpu'):
    mini = ad.read_h5ad(ref / 'loading_reference.h5ad')
    # scvi-tools infers class count from observed labels at construction time.
    # An Unknown label in this loader-only copy preserves the trained 18-class head.
    # No source observations, model weights, or actual encoding labels are changed.
    mini.obs['scanvi_label'] = mini.obs['scanvi_label'].astype(str)
    mini.obs.iloc[0, mini.obs.columns.get_loc('scanvi_label')] = 'Unknown'
    model = scvi.model.SCANVI.load(ref / 'scanvi/model', adata=mini,
                                   accelerator=accelerator)
    model.module.eval()
    assert model.n_labels == 18, model.n_labels
    z = model.get_latent_representation(mini)
    assert z.shape == (len(mini), 128) and np.isfinite(z).all()
    return model

import numpy as np
import pandas as pd
import pytest
from scipy.sparse import csr_matrix

class FakeAdata:
    """Minimal anndata-like structure; tests need no download or anndata package."""
    def __init__(self, raw=True):
        self.obs = pd.DataFrame({
            "donor_id": ["d1", "d1", "d2", "d2"],
            "sample_id": ["s1", "s1", "s2", "s2"],
            "cell_type": ["microglia", "microglia", "microglia", "astrocyte"],
        }, index=["c1", "c2", "c3", "c4"])
        self.var_names = pd.Index(["APOE", "TREM2"])
        self.obs_names = self.obs.index
        self.X = csr_matrix(np.array([[1., 0.], [0., 3.], [4., 1.], [1., 1.]]))
        self.layers = {"counts": csr_matrix(np.array([[1,0],[0,3],[4,1],[1,1]]))} if raw else {}
        self.n_obs, self.n_vars = self.X.shape

@pytest.fixture
def adata():
    return FakeAdata()

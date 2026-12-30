"""Regression checks on the small in-memory fixture only."""
import numpy as np
import pandas as pd
import pytest

from neurocell_ai.analysis import gene_expression_table, pseudobulk_counts
from neurocell_ai.data import validate_adata


def test_totals_come_from_counts_even_when_x_differs(adata):
    adata.X = adata.X * 0.0
    expected = np.asarray(adata.layers["counts"].sum(axis=0)).ravel()
    result = pseudobulk_counts(adata)
    np.testing.assert_array_equal(result[list(adata.var_names)].sum().to_numpy(), expected)
    assert result["n_nuclei"].sum() == adata.n_obs


def test_samples_from_one_donor_stay_separate(adata):
    adata.obs.loc["c2", "sample_id"] = "s3"
    result = pseudobulk_counts(adata)
    donor = result.loc[result.donor_id == "d1"].set_index("sample_id")
    assert set(donor.index) == {"s1", "s3"}
    assert donor.loc["s1", "APOE"] == 1
    assert donor.loc["s3", "TREM2"] == 3


def test_dense_and_sparse_expression_match(adata):
    sparse_result = gene_expression_table(adata, "APOE")
    adata.X = adata.X.toarray()
    pd.testing.assert_frame_equal(gene_expression_table(adata, "APOE"), sparse_result)


@pytest.mark.parametrize("field", ["donor_id", "sample_id", "cell_type"])
def test_blank_group_labels_are_rejected(adata, field):
    adata.obs.loc["c1", field] = "  "
    with pytest.raises(ValueError, match=field):
        validate_adata(adata)

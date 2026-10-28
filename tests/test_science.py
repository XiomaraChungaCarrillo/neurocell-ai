import numpy as np
import pytest
from neurocell_ai.data import validate_adata
from neurocell_ai.analysis import cell_type_counts, gene_expression_table, pseudobulk_counts


def test_required_metadata(adata):
    validate_adata(adata)
    del adata.obs["donor_id"]
    with pytest.raises(ValueError, match="Missing essential"):
        validate_adata(adata)


def test_duplicate_identifiers_rejected(adata):
    adata.var_names = adata.var_names[:1].append(adata.var_names[:1])
    with pytest.raises(ValueError, match="Duplicated"):
        validate_adata(adata)


def test_counts_and_donors_are_different_units(adata):
    s = cell_type_counts(adata)
    micro = s.loc[s.cell_type == "microglia"].iloc[0]
    assert micro.n_nuclei == 3
    assert micro.n_donors == 2


def test_missing_gene_is_explained(adata):
    with pytest.raises(KeyError, match="not in this dataset"):
        gene_expression_table(adata, "NOT_A_GENE")


def test_expression_extraction(adata):
    t = gene_expression_table(adata, "TREM2", max_nuclei=10)
    np.testing.assert_array_equal(t.expression.to_numpy(), [0., 3., 1., 1.])


def test_pseudobulk_has_donor_sample_type_units(adata):
    t = pseudobulk_counts(adata)
    assert len(t) == 3
    sample = t[(t.donor_id == "d1") & (t.cell_type == "microglia")].iloc[0]
    assert sample.n_nuclei == 2
    assert sample.APOE == 1
    assert sample.TREM2 == 3


def test_no_counts_refuses_pseudobulk(adata):
    adata.layers.clear()
    with pytest.raises(ValueError, match="raw counts"):
        pseudobulk_counts(adata)


def test_fractional_counts_refused(adata):
    adata.layers["counts"] = adata.layers["counts"].astype(float)
    adata.layers["counts"][0,0] = 0.5
    with pytest.raises(ValueError, match="integer counts"):
        pseudobulk_counts(adata)



def test_no_cells_rejected(adata):
    adata.n_obs = 0
    with pytest.raises(ValueError, match="at least one"):
        validate_adata(adata)


def test_invalid_sample_id_rejected(adata):
    adata.obs.loc["c1", "sample_id"] = None
    with pytest.raises(ValueError, match="sample_id"):
        validate_adata(adata)


def test_expression_sampling_is_reproducible(adata):
    first = gene_expression_table(adata, "APOE", max_nuclei=2, seed=3)
    second = gene_expression_table(adata, "APOE", max_nuclei=2, seed=3)
    assert first.equals(second)
    assert len(first) == 2


def test_negative_counts_rejected(adata):
    adata.layers["counts"][0, 0] = -1
    with pytest.raises(ValueError, match="nonnegative"):
        pseudobulk_counts(adata)


def test_invalid_max_nuclei_rejected(adata):
    with pytest.raises(ValueError, match="max_nuclei"):
        gene_expression_table(adata, "APOE", max_nuclei=0)

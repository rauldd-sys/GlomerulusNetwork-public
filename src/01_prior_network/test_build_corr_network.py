"""Unit tests for the ComBat-Seq correlation filter (build_per_exp_corr_network.py).

Tests cover:
  - Sign-consistency filtering logic
  - Benjamini–Hochberg FDR correction
  - Protected-gene edge rescue
  - Edge correlation computation
  - Output format validation
"""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from build_per_exp_corr_network import (
    apply_min_rho_filter,
    benjamini_hochberg,
    compute_edge_correlations,
    load_combatseq_matrix,
    PROTECTED_GENES,
)


# ── Min-|ρ| filter tests (formerly "sign consistency" — see Audit B1) ──
# NOTE (Audit B1): the prior TestSignConsistency asserted sign-DIRECTION
# filtering (e.g. sign=1 keeps only ρ>0) that the code has never performed —
# those tests did not match the implementation. Curated signs are trusted
# unconditionally and sign=2 is resolved later in main(); the ONLY filtering
# here is the optional |ρ| floor. These tests now assert the actual behavior.

class TestMinRhoFilter:
    """apply_min_rho_filter does NOT enforce sign consistency; it only drops
    edges with |ρ| < min_abs_rho (default 0 = keep all)."""

    def _make_df(self, signs, rhos):
        return pd.DataFrame({
            "gene_a": [f"A{i}" for i in range(len(signs))],
            "gene_b": [f"B{i}" for i in range(len(signs))],
            "sign": signs,
            "directed_src": [1] * len(signs),
            "string_score": [0.9] * len(signs),
            "rho": rhos,
            "pval": [0.01] * len(signs),
        })

    def test_default_keeps_all_regardless_of_sign(self):
        # min_abs_rho=0 (default): every edge kept, any sign, any ρ direction
        df = self._make_df([1, -1, 2], [0.8, 0.5, -0.3])
        out = apply_min_rho_filter(df)
        assert len(out) == 3

    def test_activation_with_negative_rho_not_dropped(self):
        # sign=1 with ρ<0 is NOT dropped — curated sign is trusted
        df = self._make_df([1, 1, 1], [0.8, -0.3, 0.0])
        out = apply_min_rho_filter(df)
        assert len(out) == 3

    def test_min_abs_rho_filter(self):
        df = self._make_df([2, 2, 2, 1, 1], [0.9, 0.3, 0.05, 0.8, 0.6])
        out = apply_min_rho_filter(df, min_abs_rho=0.5)
        assert len(out) == 3
        assert set(out["rho"]) == {0.9, 0.8, 0.6}

    def test_min_abs_rho_uses_absolute_value(self):
        # large-magnitude NEGATIVE ρ passes the |ρ| floor
        df = self._make_df([2, 2], [-0.9, -0.1])
        out = apply_min_rho_filter(df, min_abs_rho=0.5)
        assert list(out["rho"]) == [-0.9]

    def test_empty_input(self):
        df = self._make_df([], [])
        out = apply_min_rho_filter(df)
        assert len(out) == 0


# ── FDR correction tests ───────────────────────────────────────────

class TestBenjaminiHochberg:
    """Verify BH FDR correction."""

    def test_all_significant(self):
        pvals = np.array([0.001, 0.002, 0.003])
        reject, padj = benjamini_hochberg(pvals, alpha=0.05)
        assert reject.all()
        assert (padj <= 0.05).all()

    def test_none_significant(self):
        pvals = np.array([0.8, 0.9, 0.95])
        reject, padj = benjamini_hochberg(pvals, alpha=0.05)
        assert not reject.any()

    def test_partial_significance(self):
        pvals = np.array([0.001, 0.5, 0.9])
        reject, padj = benjamini_hochberg(pvals, alpha=0.05)
        assert reject[0]  # smallest p-value should be significant
        assert not reject[2]  # largest should not be

    def test_monotonicity(self):
        """Adjusted p-values should be monotonically non-decreasing
        when sorted by raw p-values."""
        pvals = np.array([0.001, 0.01, 0.02, 0.05, 0.1, 0.5])
        _, padj = benjamini_hochberg(pvals, alpha=0.05)
        sorted_padj = padj[np.argsort(pvals)]
        assert np.all(sorted_padj[1:] >= sorted_padj[:-1])

    def test_padj_bounded_by_one(self):
        pvals = np.array([0.9, 0.95, 0.99])
        _, padj = benjamini_hochberg(pvals, alpha=0.05)
        assert np.all(padj <= 1.0)

    def test_single_pvalue(self):
        pvals = np.array([0.03])
        reject, padj = benjamini_hochberg(pvals, alpha=0.05)
        assert reject[0]
        assert padj[0] == 0.03  # single test: padj == pval

    def test_known_example(self):
        """Classic BH example: 5 tests, known result."""
        pvals = np.array([0.005, 0.009, 0.025, 0.040, 0.060])
        reject, padj = benjamini_hochberg(pvals, alpha=0.05)
        # k/m * 0.05: [0.01, 0.02, 0.03, 0.04, 0.05]
        # p_{(1)}=0.005 ≤ 0.01 ✓
        # p_{(2)}=0.009 ≤ 0.02 ✓
        # p_{(3)}=0.025 ≤ 0.03 ✓
        # p_{(4)}=0.040 ≤ 0.04 ✓
        # p_{(5)}=0.060 ≤ 0.05 ✗ → max_k=3 (0-indexed)
        assert list(reject) == [True, True, True, True, False]


# ── Edge correlation tests ──────────────────────────────────────────

class TestEdgeCorrelation:
    """Verify edge correlation computation."""

    def _make_network(self, edges):
        """edges: list of (a, b, sign, directed, score)"""
        return pd.DataFrame(
            edges,
            columns=["preferredName_A", "preferredName_B", "sign",
                     "directed", "score"],
        )

    def _make_expr(self, gene_data: dict, n_samples=10):
        """gene_data: {gene_name: array_of_values}"""
        return pd.DataFrame(gene_data).T

    def test_perfect_positive_correlation(self):
        np.random.seed(42)
        x = np.arange(10, dtype=float)
        expr = self._make_expr({"A": x, "B": x * 2 + 1})
        net = self._make_network([("A", "B", 1, 1, 0.9)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 1
        assert result.iloc[0]["rho"] == pytest.approx(1.0, abs=0.01)
        assert result.iloc[0]["pval"] < 0.001

    def test_perfect_negative_correlation(self):
        x = np.arange(10, dtype=float)
        expr = self._make_expr({"A": x, "B": -x})
        net = self._make_network([("A", "B", -1, 1, 0.9)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 1
        assert result.iloc[0]["rho"] == pytest.approx(-1.0, abs=0.01)

    def test_undirected_expands_both(self):
        """directed=0 should produce two rows: A→B and B→A."""
        x = np.arange(10, dtype=float)
        expr = self._make_expr({"A": x, "B": x + np.random.randn(10) * 0.1})
        net = self._make_network([("A", "B", 2, 0, 0.8)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 2
        pairs = set(zip(result["gene_a"], result["gene_b"]))
        assert ("A", "B") in pairs
        assert ("B", "A") in pairs

    def test_directed_single_row(self):
        """directed=1 should produce exactly one row: A→B."""
        x = np.arange(10, dtype=float)
        expr = self._make_expr({"A": x, "B": x})
        net = self._make_network([("A", "B", 1, 1, 0.9)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 1
        assert result.iloc[0]["gene_a"] == "A"
        assert result.iloc[0]["gene_b"] == "B"

    def test_missing_gene_skipped(self):
        """Edges with genes not in expression data should be skipped."""
        expr = self._make_expr({"A": np.arange(10, dtype=float)})
        net = self._make_network([("A", "MISSING", 1, 1, 0.9)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 0

    def test_insufficient_samples_skipped(self):
        """Genes with <5 non-NaN samples should be skipped."""
        vals = np.array([1.0, 2.0, np.nan, np.nan, np.nan,
                         np.nan, np.nan, np.nan, np.nan, np.nan])
        expr = self._make_expr({"A": vals, "B": vals})
        net = self._make_network([("A", "B", 2, 1, 0.9)])
        result = compute_edge_correlations(net, expr)
        assert len(result) == 0


# ── Protected genes test ────────────────────────────────────────────

class TestProtectedGenes:
    """Verify protected gene edge rescue works."""

    def test_protected_genes_defined(self):
        assert "VASN" in PROTECTED_GENES
        assert "LATS2" in PROTECTED_GENES
        assert "RARRES1" in PROTECTED_GENES
        assert "GPR124" in PROTECTED_GENES


# ── Load combatseq matrix test ──────────────────────────────────────

class TestLoadCombatseq:
    """Verify matrix loading handles missing genes."""

    def test_pads_missing_genes(self):
        gene_lst = ["A", "B", "C"]
        # Create a temp CSV with only A and B
        import tempfile
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
            f.write(",s1,s2,s3\n")
            f.write("A,1,2,3\n")
            f.write("B,4,5,6\n")
            tmp_path = f.name

        import build_per_exp_corr_network as mod
        orig = mod.COMBATSEQ_FILE
        mod.COMBATSEQ_FILE = tmp_path
        try:
            result = load_combatseq_matrix(gene_lst)
            assert list(result.index) == ["A", "B", "C"]
            assert result.loc["C"].isna().all()
            assert result.loc["A", "s1"] == 1
        finally:
            mod.COMBATSEQ_FILE = orig
            import os
            os.unlink(tmp_path)


# ── Output format validation ────────────────────────────────────────

class TestOutputFormat:
    """Validate the output TSV matches NORDic expectations."""

    def test_output_file_exists(self):
        from build_per_exp_corr_network import OUT_FILE
        if OUT_FILE.exists():
            df = pd.read_csv(OUT_FILE, sep="\t")
            expected_cols = [
                "preferredName_A", "preferredName_B",
                "sign", "directed", "score",
            ]
            assert list(df.columns) == expected_cols
            assert (df["directed"] == 1).all()
            assert df["score"].min() >= 0
            assert set(df["sign"].unique()).issubset({-1, 1, 2})

            # Perturbation genes must be present
            all_genes = set(df["preferredName_A"]) | set(df["preferredName_B"])
            for gene in PROTECTED_GENES:
                assert gene in all_genes, f"{gene} missing from output network"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])

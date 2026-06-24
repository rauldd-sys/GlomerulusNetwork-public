"""Unit tests for constant_fold.py.

Run:  cd src/04_validation && pytest test_constant_fold.py -v
   or  .venv/bin/python -m pytest src/04_validation/test_constant_fold.py -v

Covers every function in constant_fold.py:
  - parse_validation_genes : gene extraction from a validation TSV
  - fold_constants         : constant propagation to fixpoint, with protection
  - main                   : CLI integration (drop, manifest, no-dangling guard),
                             plus an end-to-end DYNAMICS-PRESERVATION check
                             (fixed points of the folded net == those of the full
                             net, restricted to the surviving nodes).
"""
import json
import os
import sys

import pytest
import mpbn
from colomoto.minibn import is_constant

sys.path.insert(0, os.path.dirname(__file__))
import constant_fold as cf


# --------------------------------------------------------------------------- #
# helpers
# --------------------------------------------------------------------------- #
def write_bnet(tmp_path, text, name="net.bnet"):
    p = tmp_path / name
    p.write_text(text.strip() + "\n")
    return str(p)


def load(path):
    return mpbn.load(path)


def syms(expr):
    """Set of variable names referenced by a boolean expression."""
    return {str(s) for s in expr.symbols}


def const_val(f):
    """0/1 value of a constant rule."""
    assert is_constant(f)
    return int(bool(f))


def fixedpoints(bn, restrict):
    """Set of fixed points projected onto `restrict` nodes, as frozensets."""
    return {
        frozenset((g, int(bool(fp[g]))) for g in restrict)
        for fp in bn.fixedpoints()
    }


# small networks reused across tests
NET_ABCDE = """
A, 1
B, 0
C, A & D
D, C | B
E, A & !B
"""   # A=1,B=0 structural consts; E -> const 1; C<->D feedback survives

NET_PROTECT = """
P, 0
K, 1
X, P | (K & Y)
Y, X & !P
"""   # K foldable; P is the perturbation target to protect


# --------------------------------------------------------------------------- #
# parse_validation_genes
# --------------------------------------------------------------------------- #
def test_parse_validation_genes_collects_pert_and_readouts(tmp_path):
    tsv = tmp_path / "val.tsv"
    tsv.write_text(
        "Perturbed\tReadouts\n"
        '{"WT1": 0}\t{"NPHS1": 1, "TRPC6": 0}\n'
        '{"CD44": 1}\t{"COL4A1": 1}\n'
    )
    assert cf.parse_validation_genes(str(tsv)) == {
        "WT1", "NPHS1", "TRPC6", "CD44", "COL4A1"}


def test_parse_validation_genes_keeps_nan_readout_names(tmp_path):
    # A readout whose expected value is unknown ("NaN") is still a gene to protect.
    tsv = tmp_path / "val.tsv"
    tsv.write_text(
        "Perturbed\tReadouts\n"
        '{"A": 1}\t{"B": 1, "C": "NaN"}\n'
    )
    assert cf.parse_validation_genes(str(tsv)) == {"A", "B", "C"}


def test_parse_validation_genes_multigene_perturbation(tmp_path):
    tsv = tmp_path / "val.tsv"
    tsv.write_text(
        "Perturbed\tReadouts\n"
        '{"SEC63": 0, "XBP1": 0}\t{"HSPA5": 1}\n'
    )
    assert cf.parse_validation_genes(str(tsv)) == {"SEC63", "XBP1", "HSPA5"}


# --------------------------------------------------------------------------- #
# fold_constants — propagation
# --------------------------------------------------------------------------- #
def test_fold_constants_propagates_and_keeps_feedback(tmp_path):
    bn = load(write_bnet(tmp_path, NET_ABCDE))
    cf.fold_constants(bn)
    assert const_val(bn["A"]) == 1
    assert const_val(bn["B"]) == 0
    assert const_val(bn["E"]) == 1            # A & !B  -> 1 & 1 -> 1 (propagated)
    assert not is_constant(bn["C"]) and syms(bn["C"]) == {"D"}   # A & D -> D
    assert not is_constant(bn["D"]) and syms(bn["D"]) == {"C"}   # C | B -> C


def test_fold_constants_iterates_to_fixpoint(tmp_path):
    # chain: A=1 -> B=A -> C=B ; E=!A ; D=C|E  — everything collapses to a constant
    bn = load(write_bnet(tmp_path, """
A, 1
B, A
C, B
E, !A
D, C | E
"""))
    cf.fold_constants(bn)
    for node, val in [("A", 1), ("B", 1), ("C", 1), ("E", 0), ("D", 1)]:
        assert const_val(bn[node]) == val, node


def test_fold_constants_no_constants_is_noop(tmp_path):
    bn = load(write_bnet(tmp_path, "A, B\nB, A\n"))
    cf.fold_constants(bn)
    assert syms(bn["A"]) == {"B"} and syms(bn["B"]) == {"A"}


def test_fold_constants_idempotent(tmp_path):
    once = load(write_bnet(tmp_path, NET_ABCDE))
    cf.fold_constants(once)
    twice = load(write_bnet(tmp_path, NET_ABCDE))
    cf.fold_constants(twice)
    cf.fold_constants(twice)
    assert {k: str(once[k]) for k in once} == {k: str(twice[k]) for k in twice}


# --------------------------------------------------------------------------- #
# fold_constants — protection
# --------------------------------------------------------------------------- #
def test_protection_preserves_downstream_references(tmp_path):
    bn = load(write_bnet(tmp_path, NET_PROTECT))
    cf.fold_constants(bn, protect=frozenset({"P"}))
    # K (non-protected const) is baked into X; P is kept symbolic so X/Y still read it
    assert syms(bn["X"]) == {"P", "Y"}        # P | (K & Y) -> P | Y
    assert syms(bn["Y"]) == {"X", "P"}        # unchanged (no K)


def test_without_protection_perturbation_ref_is_lost(tmp_path):
    bn = load(write_bnet(tmp_path, NET_PROTECT))
    cf.fold_constants(bn)                       # no protection
    # P=0 substituted out everywhere -> downstream loses the ability to "see" P
    assert "P" not in syms(bn["X"])
    assert "P" not in syms(bn["Y"])


def test_protected_node_frozen_to_constant_is_not_propagated(tmp_path):
    # R = A becomes constant 1, but is protected: stays a node, not folded into others
    bn = load(write_bnet(tmp_path, """
A, 1
R, A
X, R & B
B, B
"""))
    cf.fold_constants(bn, protect=frozenset({"R"}))
    assert const_val(bn["R"]) == 1             # R frozen to 1...
    assert "R" in syms(bn["X"])                # ...but X still references R (not baked)


# --------------------------------------------------------------------------- #
# main — integration
# --------------------------------------------------------------------------- #
def run_main(monkeypatch, bnet, out, protect=None, protect_tsv=None):
    argv = ["constant_fold.py", "--bnet", bnet, "--out", out]
    if protect:
        argv += ["--protect", protect]
    if protect_tsv:
        argv += ["--protect-tsv", protect_tsv]
    monkeypatch.setattr(sys, "argv", argv)
    cf.main()                                   # raises AssertionError on dangling refs


def test_main_drops_constants_and_writes_manifest(tmp_path, monkeypatch):
    net = write_bnet(tmp_path, NET_ABCDE)
    out = str(tmp_path / "folded.bnet")
    run_main(monkeypatch, net, out)
    folded = load(out)
    assert set(folded) == {"C", "D"}            # 3 constants dropped
    man = json.load(open(out + ".manifest.json"))
    assert man["n_before"] == 5
    assert man["n_after"] == 2
    assert man["n_dropped"] == 3
    assert man["dropped_constants"] == {"A": 1, "B": 0, "E": 1}
    assert man["maboss_ok"] is True


def test_main_no_dangling_references(tmp_path, monkeypatch):
    # main() asserts internally that no surviving rule references a dropped node.
    out = str(tmp_path / "f.bnet")
    run_main(monkeypatch, write_bnet(tmp_path, NET_ABCDE), out)
    folded = load(out)
    kept = set(folded)
    for k in folded:
        assert syms(folded[k]) <= kept


def test_main_dynamics_preserved(tmp_path, monkeypatch):
    """Strongest check: fixed points of folded net == full net's, on surviving nodes."""
    net = write_bnet(tmp_path, NET_ABCDE)
    full = load(net)
    out = str(tmp_path / "folded.bnet")
    run_main(monkeypatch, net, out)
    folded = load(out)
    kept = list(folded)
    assert fixedpoints(folded, kept) == fixedpoints(full, kept)


def test_main_protect_tsv_keeps_genes_and_drops_others(tmp_path, monkeypatch):
    net = write_bnet(tmp_path, NET_PROTECT)
    tsv = tmp_path / "val.tsv"
    tsv.write_text('Perturbed\tReadouts\n{"P": 1}\t{"X": 1}\n')
    out = str(tmp_path / "folded.bnet")
    run_main(monkeypatch, net, out, protect_tsv=str(tsv))
    folded = load(out)
    assert "P" in folded and "X" in folded      # protected genes survive
    assert "K" not in folded                     # non-protected constant dropped
    assert "P" in syms(folded["X"])              # perturbation can still propagate
    man = json.load(open(out + ".manifest.json"))
    assert "K" in man["dropped_constants"]
    assert set(man["protected"]) >= {"P", "X"}


def test_main_reports_protected_missing_from_network(tmp_path, monkeypatch):
    net = write_bnet(tmp_path, "A, B\nB, A\n")
    out = str(tmp_path / "f.bnet")
    run_main(monkeypatch, net, out, protect="ZZZ,A")
    man = json.load(open(out + ".manifest.json"))
    assert man["protected_missing_from_network"] == ["ZZZ"]
    assert man["protected"] == ["A"]


def test_main_protected_frozen_recorded(tmp_path, monkeypatch):
    net = write_bnet(tmp_path, """
A, 1
R, A
X, R & B
B, B
""")
    out = str(tmp_path / "f.bnet")
    run_main(monkeypatch, net, out, protect="R")
    man = json.load(open(out + ".manifest.json"))
    assert man["protected_frozen_to_constant"] == {"R": 1}
    folded = load(out)
    assert "R" in folded and const_val(folded["R"]) == 1


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-v"]))

"""Select one solution per signfix (PKN × binmode) combination: highest solved ζ.

Reads the sweep solvability table, and for each (cell, pkn, binmode) combination that
solved at >=1 zeta, picks the solution at the HIGHEST bin threshold (most-determinate
binarization that still admits a model). Resolves the model dir + solution.bnet, and
writes a selection manifest INSIDE the cell's sweep origin folder:
    /projects/mending/Raul/Sweep_{Podocyte,PEC}/signfix_matrix/SELECTED_<cell>.tsv

Run:
    python src/04_validation/select_signfix_solutions.py --cell pec
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

LONG = Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix/report/SOLVABILITY_LONG.tsv")
SWEEP_ROOT = {"pod": Path("/projects/mending/Raul/Sweep_Podocyte"),
              "pec": Path("/projects/mending/Raul/Sweep_PEC")}
COMBO_PREFIX = {"pod": "GPR124_OE+LATS2_OE+RARRES1_OE+VASN_KD",
                "pec": "PEC_EGFR_OE+PEC_TGFB1_OE"}
SOLVED = ("SOLVED", "DEGENERATE")


def model_dir(cell: str, pkn: str, binmode: str, zeta: float) -> Path | None:
    """Resolve the combo output dir for a solved cell (robust to ζ float formatting)."""
    base = SWEEP_ROOT[cell] / "signfix_matrix" / f"{cell}_{pkn}_BIN{binmode}"
    for ztxt in (f"{zeta:g}", str(zeta), f"{zeta:.3f}".rstrip("0")):
        d = base / (f"{COMBO_PREFIX[cell]}_STRING0.5_bin{ztxt}"
                    f"_maxcl3_seed123456")
        if (d / "solution.bnet").exists():
            return d
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", choices=["pod", "pec"], required=True)
    args = ap.parse_args()
    cell = args.cell

    d = pd.read_csv(LONG, sep="\t")
    solved = d[(d.cell == cell) & (d.outcome.isin(SOLVED))].copy()
    sel = solved.sort_values("zeta").groupby(["pkn", "binmode"]).tail(1)
    sel = sel.sort_values(["pkn", "binmode"]).reset_index(drop=True)

    rows, missing = [], []
    for _, r in sel.iterrows():
        md = model_dir(cell, r["pkn"], r["binmode"], r["zeta"])
        if md is None:
            missing.append((r["pkn"], r["binmode"], r["zeta"]))
            continue
        rows.append({"cell": cell, "pkn": r["pkn"], "binmode": r["binmode"],
                     "zeta": r["zeta"], "model_dir": str(md)})

    out = pd.DataFrame(rows)
    dest = SWEEP_ROOT[cell] / "signfix_matrix" / f"SELECTED_{cell}.tsv"
    out.to_csv(dest, sep="\t", index=False)
    print(f"Selected {len(out)} solutions (highest-ζ per combination) -> {dest}")
    print(f"  combinations solved: {len(sel)} | resolved dirs: {len(out)} | missing: {len(missing)}")
    if missing:
        print("  MISSING (could not resolve solution.bnet):")
        for m in missing:
            print(f"    {m}")
    # quick ζ distribution
    print("  ζ chosen:", dict(out["zeta"].value_counts().sort_index()))


if __name__ == "__main__":
    main()

"""Tabulate the signfix per-model validation matrix into the cell's origin folder.

Reads the selected model dirs from SELECTED_<cell>.tsv and, for each, the
<model>/validation/<variant>/<fold>/res_<engine>.tsv produced by
validate_model_matrix.py. Labels each row by (pkn, binmode, zeta) and writes:
    /projects/mending/Raul/Sweep_{Podocyte,PEC}/signfix_matrix/VALIDATION_SUMMARY_<cell>.tsv (+ .md)

Run (after validation jobs finish):
    python src/04_validation/signfix_validation_summary.py --cell pec
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

SWEEP_ROOT = {"pod": Path("/projects/mending/Raul/Sweep_Podocyte"),
              "pec": Path("/projects/mending/Raul/Sweep_PEC")}
CELLS = [("connected", "folded"), ("connected", "unfolded"),
         ("full", "folded"), ("full", "unfolded")]
ENGINES = ["maboss", "mpbn"]


def metrics(res: str) -> dict:
    """Same metric definition as summarize_matrix.metrics."""
    t = pd.read_csv(res, sep="\t")
    scor = t[t.Status.isin(["PASS", "FAIL"])]
    sp = scor[scor.Strict_Status == "PASS"]
    isnil = sp.Expected_Phenotype.astype(str).str.strip().isin(["<nil>", "nan", ""])
    gc = pd.to_numeric(scor.Genes_Correct, errors="coerce").sum()
    gt = pd.to_numeric(scor.Genes_Total, errors="coerce").sum()
    return {"Scorable": len(scor), "Lenient": int((scor.Status == "PASS").sum()),
            "Strict": len(sp), "Specific": int((~isnil).sum()), "Nil": int(isnil.sum()),
            "Gene%": round(100 * gc / gt) if gt else None}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", choices=["pod", "pec"], required=True)
    args = ap.parse_args()
    origin = SWEEP_ROOT[args.cell] / "signfix_matrix"
    sel = pd.read_csv(origin / f"SELECTED_{args.cell}.tsv", sep="\t")

    rows = []
    for _, s in sel.iterrows():
        V = Path(s["model_dir"]) / "validation"
        for variant, fold in CELLS:
            for eng in ENGINES:
                res = V / variant / fold / f"res_{eng}.tsv"
                base = {"pkn": s["pkn"], "binmode": s["binmode"], "zeta": s["zeta"],
                        "variant": variant, "fold": fold, "engine": eng}
                if res.exists():
                    base.update(metrics(str(res)))
                else:
                    base.update({k: None for k in
                                 ("Scorable", "Lenient", "Strict", "Specific", "Nil", "Gene%")})
                rows.append(base)
    df = pd.DataFrame(rows)
    df.to_csv(origin / f"VALIDATION_SUMMARY_{args.cell}.tsv", sep="\t", index=False)

    # Headline view: connected/folded/mpbn (the canonical cell) ranked by Strict then Gene%
    head = df[(df.variant == "connected") & (df.fold == "folded") & (df.engine == "mpbn")]
    head = head.sort_values(["Strict", "Gene%"], ascending=False)
    done = int(head["Scorable"].notna().sum())  # models with the headline cell computed
    cols = ["pkn", "binmode", "zeta", "Scorable", "Lenient", "Strict", "Specific", "Nil", "Gene%"]
    with open(origin / f"VALIDATION_SUMMARY_{args.cell}.md", "w") as fh:
        fh.write(f"# signfix {args.cell} validation — per (PKN, binmode) selected model\n\n")
        fh.write(f"{done}/{len(sel)} models validated (headline cell). "
                 f"Headline = connected/folded/MPBN, ranked by Strict passes then Gene%.\n\n")
        fh.write("```\n" + head[cols].to_string(index=False) + "\n```\n")
    print(head[["pkn", "binmode", "zeta", "Scorable", "Strict", "Specific", "Gene%"]]
          .head(20).to_string(index=False))
    print(f"\nsaved -> {origin}/VALIDATION_SUMMARY_{args.cell}.tsv / .md")


if __name__ == "__main__":
    main()

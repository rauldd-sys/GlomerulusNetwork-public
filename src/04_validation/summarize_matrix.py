#!/usr/bin/env python
"""summarize_matrix.py — tabulate the per-model validation matrix.

Reads every <model>/validation/<variant>/<fold>/res_<engine>.tsv produced by
validate_model_matrix.py and emits, per model, one row per (variant, fold, engine)
cell with Scorable / Lenient / Strict / Specific / Nil / Gene%. Also reports two
consistency checks:
  * folding-invariance: unfolded vs folded (same engine) should match (folding is
    semantics-preserving for the protected readouts);
  * engine-agreement: MPBN vs MaBoSS on the same network.

Writes results/MATRIX_SUMMARY.tsv (+ .md). Missing cells (e.g. MaBoSS skipped for
>1024 nodes, or jobs still running) are shown as '-'.
"""
import os, glob
import pandas as pd

ROOT = "/projects/mending/Raul/GlomerulusNetwork"
PR = f"{ROOT}/models/promising_runs"
OUT = f"{ROOT}/src/04_validation/results/MATRIX_SUMMARY"
CELLS = [("connected", "folded"), ("connected", "unfolded"),
         ("full", "folded"), ("full", "unfolded")]
ENGINES = ["maboss", "mpbn"]


def metrics(res):
    t = pd.read_csv(res, sep="\t")
    scor = t[t.Status.isin(["PASS", "FAIL"])]
    sp = scor[scor.Strict_Status == "PASS"]
    isnil = sp.Expected_Phenotype.astype(str).str.strip().isin(["<nil>", "nan", ""])
    gc = pd.to_numeric(scor.Genes_Correct, errors="coerce").sum()
    gt = pd.to_numeric(scor.Genes_Total, errors="coerce").sum()
    return {"Scorable": len(scor), "Lenient": int((scor.Status == "PASS").sum()),
            "Strict": len(sp), "Specific": int((~isnil).sum()), "Nil": int(isnil.sum()),
            "Gene%": f"{100*gc/gt:.0f}" if gt else "-"}


def main():
    rows = []
    for d in sorted(glob.glob(f"{PR}/*/")):
        model = os.path.basename(d.rstrip("/"))
        V = os.path.join(d, "validation")
        if not os.path.isdir(V):
            continue
        for variant, fold in CELLS:
            for eng in ENGINES:
                res = f"{V}/{variant}/{fold}/res_{eng}.tsv"
                base = {"Model": model, "Variant": variant, "Fold": fold, "Engine": eng}
                if os.path.exists(res):
                    base.update(metrics(res))
                else:
                    base.update({k: "-" for k in
                                 ("Scorable", "Lenient", "Strict", "Specific", "Nil", "Gene%")})
                rows.append(base)
    df = pd.DataFrame(rows)
    cols = ["Model", "Variant", "Fold", "Engine", "Scorable", "Lenient",
            "Strict", "Specific", "Nil", "Gene%"]
    df = df[cols]
    df.to_csv(OUT + ".tsv", sep="\t", index=False)

    # consistency checks (numeric cells only)
    def cell(model, variant, fold, eng, metric):
        m = df[(df.Model == model) & (df.Variant == variant) &
               (df.Fold == fold) & (df.Engine == eng)]
        return m[metric].iloc[0] if len(m) else "-"

    checks = []
    for model in df.Model.unique():
        for variant in ("connected", "full"):
            for eng in ENGINES:
                uf = cell(model, variant, "unfolded", eng, "Strict")
                fo = cell(model, variant, "folded", eng, "Strict")
                if uf != "-" and fo != "-":
                    checks.append((model, f"{variant}/{eng}", "fold-invariance",
                                   uf, fo, "OK" if uf == fo else "MISMATCH"))
        for variant in ("connected", "full"):
            for fold in ("folded", "unfolded"):
                mb = cell(model, variant, fold, "maboss", "Strict")
                mp = cell(model, variant, fold, "mpbn", "Strict")
                if mb != "-" and mp != "-":
                    checks.append((model, f"{variant}/{fold}", "engine-agree",
                                   mb, mp, "OK" if mb == mp else "DIFFER"))
    chk = pd.DataFrame(checks, columns=["Model", "Where", "Check", "A", "B", "Verdict"])

    with open(OUT + ".md", "w") as fh:
        fh.write("# Per-model validation matrix (MaBoSS 10000 / MPBN)\n\n")
        fh.write(df.to_markdown(index=False))
        fh.write("\n\n## Consistency checks (Strict count)\n\n")
        fh.write("fold-invariance: unfolded vs folded should match (folding is "
                 "semantics-preserving). engine-agree: MaBoSS vs MPBN.\n\n")
        fh.write(chk.to_markdown(index=False) if len(chk) else "_(no comparable cells yet)_")
        fh.write("\n")
    print(df.to_string(index=False))
    print(f"\nsaved {OUT}.tsv / .md  ({len(df)} cells, {len(chk)} consistency checks)")


if __name__ == "__main__":
    main()

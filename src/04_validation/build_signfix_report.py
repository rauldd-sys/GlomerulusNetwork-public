"""Assemble the full signfix-sweep report (data + figure paths) for one cell into its
origin folder: /projects/mending/Raul/Sweep_{Podocyte,PEC}/signfix_matrix/REPORT_<cell>.md

Pulls PKN catalog, inference solvability, selection, and validation results, and lists
every figure path (solvability heatmap + per-model connected-network PNGs).

Run:
    python src/04_validation/build_signfix_report.py --cell pec
    python src/04_validation/build_signfix_report.py --cell pod
"""

from __future__ import annotations

import argparse
from datetime import datetime
from pathlib import Path

import pandas as pd

PKN_MANIFEST = Path("/projects/mending/Raul/GlomerulusNetwork/data/PKN_MANIFEST.tsv")
REPORT_DIR = Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix/report")
SOLV = REPORT_DIR / "SOLVABILITY_LONG.tsv"
REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
SOLVED = ("SOLVED", "DEGENERATE")

CELLS = {
    "pec": {"root": Path("/projects/mending/Raul/Sweep_PEC"),
            "combo": "2-exp combo: PEC_EGFR_OE + PEC_TGFB1_OE",
            "val": "data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"},
    "pod": {"root": Path("/projects/mending/Raul/Sweep_Podocyte"),
            "combo": "4-exp combo: GPR124_OE + LATS2_OE + RARRES1_OE + VASN_KD",
            "val": "data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"},
}


def md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    head = "| " + " | ".join(map(str, cols)) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    rows = ["| " + " | ".join("" if pd.isna(v) else str(v) for v in r) + " |"
            for r in df.itertuples(index=False)]
    return "\n".join([head, sep] + rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", choices=["pod", "pec"], required=True)
    args = ap.parse_args()
    cell = args.cell
    info = CELLS[cell]
    origin = info["root"] / "signfix_matrix"
    heatmap = REPORT_DIR / f"solvability_{cell}.png"
    out = origin / f"REPORT_{cell}.md"

    pkn = pd.read_csv(PKN_MANIFEST, sep="\t")
    pkn = pkn[pkn.cell == cell].copy()
    solv = pd.read_csv(SOLV, sep="\t")
    solv = solv[solv.cell == cell].copy()
    solv["solved"] = solv.outcome.isin(SOLVED)
    solv["done"] = solv.outcome != "PENDING"
    sel = pd.read_csv(origin / f"SELECTED_{cell}.tsv", sep="\t")
    val = pd.read_csv(origin / f"VALIDATION_SUMMARY_{cell}.tsv", sep="\t")
    def headline(engine):
        return val[(val.variant == "connected") & (val.fold == "folded") &
                   (val.engine == engine)].copy()
    head = headline("mpbn")        # cross-check (most-permissive)
    head_mab = headline("maboss")  # PRIMARY (asynchronous CTMC, closer to biology)

    s = []
    s.append(f"# {cell.upper()} signfix sweep — full report\n")
    s.append(f"_Generated {datetime.now():%Y-%m-%d %H:%M}. Cell {cell.upper()} only "
             f"({info['combo']})._\n")
    s.append("Pipeline: 18 signfix PKNs × 5 binarization modes × 19 ζ (0.01–0.10 step 0.005) "
             "→ BONESIS inference → select highest-ζ solution per combination → polish "
             "(connected network) → MaBoSS/MPBN validation vs literature perturbations.\n")

    # 1. PKN catalog
    s.append("\n## 1. PKN catalog (18 priors)\n")
    pk = pkn[["name", "fdr", "method", "corr_mode", "log", "edges", "nodes",
              "pos", "neg", "selfloops"]].sort_values("name")
    s.append(md_table(pk))

    # 2. Inference solvability
    s.append("\n\n## 2. Inference solvability\n")
    done = int(solv.done.sum()); solved = int(solv.solved.sum())
    s.append(f"- Cells: {len(solv)} (18 PKN × 5 binmode × 19 ζ). Done: {done}. "
             f"Solved: {solved} ({100*solved/max(done,1):.0f}% of done).\n")
    s.append(f"- Outcome tally: { {k: int(v) for k, v in solv.outcome.value_counts().items()} }\n")
    s.append("\n**Solve count by binarization:**\n")
    bb = solv.groupby("binmode").agg(solved=("solved", "sum"), done=("done", "sum"))
    bb["rate%"] = (100*bb.solved/bb.done).round(0)
    s.append(md_table(bb.reset_index().sort_values("solved", ascending=False)))
    s.append("\n\n**Solve count by PKN:**\n")
    pp = solv.groupby("pkn").agg(solved=("solved", "sum"), done=("done", "sum"))
    pp["rate%"] = (100*pp.solved/pp.done).round(0)
    s.append(md_table(pp.reset_index().sort_values("solved", ascending=False)))
    s.append("\n\n**Solvable ζ-band per (PKN, binmode)** — min/max ζ that solved:\n")
    band = (solv[solv.solved].groupby(["pkn", "binmode"])
            .agg(n_solved=("zeta", "size"), zeta_min=("zeta", "min"),
                 zeta_max=("zeta", "max")).reset_index())
    s.append(md_table(band))
    s.append(f"\n\n**Figure — solvability heatmap ({cell.upper()}):**\n\n"
             f"![{cell} solvability]({heatmap})\n\n`{heatmap}`\n")

    # 3. Selection
    s.append(f"\n## 3. Selected solutions (highest-ζ solved per combination, {len(sel)})\n")
    s.append(md_table(sel[["pkn", "binmode", "zeta"]]))

    # 4. Validation
    s.append("\n\n## 4. Validation (async MaBoSS = PRIMARY; MPBN = cross-check)\n")
    s.append("Headline cell = **connected / constant-folded**, ranked by **Lenient** (most-probable "
             "terminal phenotype matches the literature) then **Gene%**. Scorable = testable experiments; "
             "Lenient = lenient passes; Strict = strict-phenotype passes; Specific = non-nil strict; "
             "Gene% = readout genes correct. **MaBoSS (asynchronous continuous-time — closer to biology) "
             "is primary**; MPBN (most-permissive) is the cross-check. MaBoSS runs on every folded model "
             "(all ≤1024 nodes after folding).\n")

    def val_block(h, label):
        hv = h.dropna(subset=["Scorable"]).copy()
        if hv.empty:
            s.append(f"\n### {label}: no validated cells.\n"); return
        hv["family"] = hv.pkn.str.replace("_FDR00[15]", "", regex=True)
        hv["fdr"] = hv.pkn.str.extract(r"(FDR00[15])")
        s.append(f"\n### {label} — connected/folded, ranked by Lenient → Gene%\n")
        s.append(f"\n- Models scored: {len(hv)}/{len(sel)}.\n")
        s.append("\n**Mean by binarization:**\n")
        bm = hv.groupby("binmode").agg(n=("Lenient", "size"), Lenient=("Lenient", "mean"),
                                       Strict=("Strict", "mean"), GenePct=("Gene%", "mean")).round(1)
        s.append(md_table(bm.reset_index().sort_values("Lenient", ascending=False)))
        s.append("\n\n**Mean by PKN family:**\n")
        fm = hv.groupby("family").agg(n=("Lenient", "size"), Lenient=("Lenient", "mean"),
                                      Strict=("Strict", "mean"), GenePct=("Gene%", "mean")).round(1)
        s.append(md_table(fm.reset_index().sort_values("Lenient", ascending=False)))
        s.append("\n\n**FDR005 vs FDR001:**\n")
        fd = hv.groupby("fdr").agg(Lenient=("Lenient", "mean"), Strict=("Strict", "mean"),
                                   GenePct=("Gene%", "mean")).round(1)
        s.append(md_table(fd.reset_index()))
        s.append("\n\n**Full per-model (ranked by Lenient, then Gene%):**\n")
        full = hv.sort_values(["Lenient", "Gene%"], ascending=False)[
            ["pkn", "binmode", "zeta", "Scorable", "Lenient", "Strict", "Specific", "Nil", "Gene%"]]
        s.append(md_table(full))

    val_block(head_mab, "MaBoSS (PRIMARY)")
    val_block(head, "MPBN (cross-check)")

    # 4b. Robustness
    s.append("\n\n### 4b. Robustness cross-check (engine / fold / variant)\n")
    s.append("Folding is semantics-preserving for protected readouts, and MPBN vs MaBoSS should "
             "agree — Strict should match across cells. (MaBoSS skipped for >1024-node nets → blanks.)\n")
    piv = val.pivot_table(index=["pkn", "binmode", "zeta"],
                          columns=["variant", "fold", "engine"], values="Strict", aggfunc="first")

    def col(v, f, e):
        return piv[(v, f, e)] if (v, f, e) in piv.columns else pd.Series(index=piv.index, dtype=float)

    cf_mpbn, cf_mab = col("connected", "folded", "mpbn"), col("connected", "folded", "maboss")
    cu_mpbn, ff_mpbn = col("connected", "unfolded", "mpbn"), col("full", "folded", "mpbn")

    def agree(a, b):
        m = a.notna() & b.notna(); d = (a[m] - b[m]).abs()
        return (f"{int((d == 0).sum())}/{int(m.sum())} identical "
                f"(mean|Δ|={d.mean():.2f}, max|Δ|={int(d.max()) if len(d) else 0})")

    s.append(f"\n- **Engine agreement** (connected/folded MPBN vs MaBoSS Strict): {agree(cf_mpbn, cf_mab)}.\n")
    s.append(f"- **Fold invariance** (connected MPBN folded vs unfolded Strict): {agree(cf_mpbn, cu_mpbn)}.\n")
    s.append(f"- **Variant consistency** (folded MPBN connected vs full Strict): {agree(cf_mpbn, ff_mpbn)}.\n")
    rob = pd.DataFrame({"pkn": [i[0] for i in piv.index], "binmode": [i[1] for i in piv.index],
                        "zeta": [i[2] for i in piv.index], "cf_mpbn": cf_mpbn.values,
                        "cf_maboss": cf_mab.values, "cu_mpbn": cu_mpbn.values, "ff_mpbn": ff_mpbn.values})
    s.append("\n**Strict per cell (cf=connected/folded, cu=connected/unfolded, ff=full/folded):**\n")
    s.append(md_table(rob))

    # 5. Figures index
    s.append("\n\n## 5. Figure index — per-model connected networks\n")
    s.append("Each selected model has `<model_dir>/network_connected.png` "
             "(+ `solution_connected.bnet`, `solution_cytoscape.sif/.xml`).\n\n")
    fig = sel.copy()
    fig["network_connected.png"] = fig.model_dir.apply(lambda d: str(Path(d) / "network_connected.png"))
    s.append(md_table(fig[["pkn", "binmode", "zeta", "network_connected.png"]]))

    # 6. Provenance
    s.append("\n\n## 6. Provenance\n")
    s.append("- PKNs: `src/01_prior_network/build_all_pkns.py` (+ `data/PKN_MANIFEST.tsv`)\n")
    s.append("- Inference: `condor_sweep/signfix_matrix/*.json`; outcomes `report/SOLVABILITY_LONG.tsv`\n")
    s.append("- Select/polish/validate/report: `src/04_validation/{select_signfix_solutions,"
             "batch_polish_signfix,signfix_validate_launcher,signfix_validation_summary,build_signfix_report}.py`\n")
    s.append(f"- Validation truth: `{info['val']}`\n")

    out.write_text("\n".join(s) + "\n")
    print(f"Wrote {out}  ({out.stat().st_size/1024:.0f} KB)")


if __name__ == "__main__":
    main()

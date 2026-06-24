#!/usr/bin/env python
"""nil_specific_table.py -- citable table of validation pass rates split by
EXPECTED-phenotype type (nil / all-off vs specific / non-nil), pooled across the
canonical selected models of each cell type.

This is the metric that tests "are nil (all-off) phenotypes preferentially /
trivially passed?". It is NOT the same as the composition split in
contrast_table.py (which reports what fraction of *passes* are nil). Here the
denominator is the number of *scorable tests of that expected type*.

Definitions (mirroring validate_bnet.py):
  scorable     : Status does not start with "SKIP"
  nil-expected : Expected_Phenotype in {<nil>, {}, ""}  (all readouts expected OFF)
  lenient pass : Status == PASS              (expected == dominant terminal phenotype)
  strict  pass : Strict_Status == PASS       (lenient AND P(dominant) >= 0.48)
  all-off dom. : Dominant_Phenotype is nil   (network settles to all-off)

Source: connected / constant-folded networks, MaBoSS engine (sample_count=20000,
seed=123456). One row per (model, experiment). Reproducible from SELECTED_*.tsv.
"""
import os
import pandas as pd

CELLS = {
    "PEC": "/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv",
    "POD": "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv",
}
OUTDIR = "/projects/mending/Raul/GlomerulusNetwork/src/04_validation/results"


def is_nil(x):
    return str(x).strip() in ("<nil>", "nan", "", "{}", "NaN")


def load_cell(sel_path):
    sel = pd.read_csv(sel_path, sep="\t")
    frames, n_found = [], 0
    for md in sel["model_dir"]:
        res = os.path.join(md, "validation", "connected", "folded", "res_maboss.tsv")
        if os.path.exists(res):
            n_found += 1
            frames.append(pd.read_csv(res, sep="\t"))
    df = pd.concat(frames, ignore_index=True)
    return df, len(sel), n_found


def stats(df):
    scor = df[~df["Status"].astype(str).str.startswith("SKIP")].copy()
    scor["nil"] = scor["Expected_Phenotype"].map(is_nil)
    scor["lenient"] = scor["Status"].astype(str) == "PASS"
    scor["strict"] = scor["Strict_Status"].astype(str) == "PASS"
    scor["dom_nil"] = scor["Dominant_Phenotype"].map(is_nil)
    nil_g, spec_g = scor[scor["nil"]], scor[~scor["nil"]]
    sp = scor[scor["strict"]]
    return {
        "n_tests": len(scor),
        "nil_n": len(nil_g), "spec_n": len(spec_g),
        "nil_share": len(nil_g) / len(scor),
        "nil_len_k": int(nil_g["lenient"].sum()), "nil_len": nil_g["lenient"].mean(),
        "nil_str_k": int(nil_g["strict"].sum()), "nil_str": nil_g["strict"].mean(),
        "spec_len_k": int(spec_g["lenient"].sum()), "spec_len": spec_g["lenient"].mean(),
        "spec_str_k": int(spec_g["strict"].sum()), "spec_str": spec_g["strict"].mean(),
        "alloff_dom_k": int(scor["dom_nil"].sum()), "alloff_dom": scor["dom_nil"].mean(),
        "nil_share_of_passes": (sp["nil"].mean() if len(sp) else float("nan")),
        "n_strict_pass": len(sp),
    }


rows = {}
meta = {}
for cell, sel in CELLS.items():
    df, n_sel, n_found = load_cell(sel)
    rows[cell] = stats(df)
    meta[cell] = (n_sel, n_found)

# ---------------------------------------------------------------- markdown
md = []
md.append("## Validation pass rate by expected-phenotype type "
          "(nil / all-off vs specific)\n")
md.append("Canonical selected models per cell; connected constant-folded networks; "
          "MaBoSS (sample_count=20000, seed=123456). One test = one (model, experiment). "
          "Rate = passes / scorable tests of that expected type.\n")
md.append("| Cell | Models | Scorable tests | Expected type | n | Lenient pass | Strict pass |")
md.append("|---|---|---|---|---|---|---|")
for cell in CELLS:
    r = rows[cell]
    nmod = f"{meta[cell][1]}/{meta[cell][0]}"
    md.append(f"| {cell} | {nmod} | {r['n_tests']} | nil (all-off) | {r['nil_n']} | "
              f"{r['nil_len']:.3f} ({r['nil_len_k']}/{r['nil_n']}) | "
              f"{r['nil_str']:.3f} ({r['nil_str_k']}/{r['nil_n']}) |")
    md.append(f"| {cell} |  |  | specific | {r['spec_n']} | "
              f"{r['spec_len']:.3f} ({r['spec_len_k']}/{r['spec_n']}) | "
              f"{r['spec_str']:.3f} ({r['spec_str_k']}/{r['spec_n']}) |")
md.append("")
md.append("### Diagnostics\n")
md.append("| Cell | nil share of expected | all-off dominant | nil share of strict passes |")
md.append("|---|---|---|---|")
for cell in CELLS:
    r = rows[cell]
    md.append(f"| {cell} | {r['nil_share']:.3f} | "
              f"{r['alloff_dom']:.3f} ({r['alloff_dom_k']}/{r['n_tests']}) | "
              f"{r['nil_share_of_passes']:.3f} ({int(r['nil_share_of_passes']*r['n_strict_pass'])}/{r['n_strict_pass']}) |")
md_text = "\n".join(md) + "\n"

# ---------------------------------------------------------------- LaTeX
def pct(x):
    return f"{100*x:.1f}"

tex = []
tex.append(r"\begin{table}[ht]")
tex.append(r"  \centering")
tex.append(r"  \caption[Validation pass rate by expected-phenotype type]{%")
tex.append(r"    Validation pass rate split by \emph{expected}-phenotype type, pooled over the")
tex.append(r"    canonical selected models of each cell type (connected, constant-folded")
tex.append(r"    networks; MaBoSS, $\text{sample\_count}=20{,}000$). One test is one")
tex.append(r"    (model, experiment) pair; the rate is passes divided by the number of")
tex.append(r"    scorable tests whose \emph{expected} phenotype is of that type. A \emph{nil}")
tex.append(r"    phenotype expects all readouts \textsc{off} ($\langle\text{nil}\rangle$);")
tex.append(r"    \emph{specific} expects at least one \textsc{on}. Lenient: the expected")
tex.append(r"    phenotype is the dominant terminal state. Strict: additionally")
tex.append(r"    $P(\text{dominant})\ge 0.48$. The two cell types behave oppositely: in PEC")
tex.append(r"    nil phenotypes pass \emph{less} than specific ones, whereas in podocytes the")
tex.append(r"    all-off attractor dominates and nil phenotypes pass far \emph{more}.}")
tex.append(r"  \label{tab:nil-specific-passrate}")
tex.append(r"  \begin{tabular}{llcccc}")
tex.append(r"    \toprule")
tex.append(r"    & & & & \multicolumn{2}{c}{Pass rate (\%)} \\")
tex.append(r"    \cmidrule(lr){5-6}")
tex.append(r"    Cell & Expected type & Models & Tests & Lenient & Strict \\")
tex.append(r"    \midrule")
cell_label = {"PEC": "PEC", "POD": "Podocyte"}
for i, cell in enumerate(CELLS):
    r = rows[cell]
    nmod = f"{meta[cell][1]}/{meta[cell][0]}"
    tex.append(f"    \\multirow{{2}}{{*}}{{{cell_label[cell]}}} & nil (all-off) & "
               f"\\multirow{{2}}{{*}}{{{nmod}}} & {r['nil_n']} & "
               f"{pct(r['nil_len'])} & {pct(r['nil_str'])} \\\\")
    tex.append(f"    & specific & & {r['spec_n']} & "
               f"{pct(r['spec_len'])} & {pct(r['spec_str'])} \\\\")
    if i == 0:
        tex.append(r"    \midrule")
tex.append(r"    \bottomrule")
tex.append(r"  \end{tabular}")
tex.append("")
tex.append(r"  \vspace{0.5em}")
tex.append(r"  % Diagnostics (cell-level): nil share of expected phenotypes,")
tex.append(r"  % fraction of trajectories with an all-off dominant terminal state,")
tex.append(r"  % and fraction of strict passes that are nil.")
for cell in CELLS:
    r = rows[cell]
    tex.append(f"  % {cell}: nil-share={r['nil_share']:.3f}, "
               f"all-off-dominant={r['alloff_dom']:.3f} ({r['alloff_dom_k']}/{r['n_tests']}), "
               f"nil-share-of-strict-passes={r['nil_share_of_passes']:.3f}")
tex.append(r"\end{table}")
tex_text = "\n".join(tex) + "\n"

os.makedirs(OUTDIR, exist_ok=True)
with open(os.path.join(OUTDIR, "nil_specific_passrate.md"), "w") as f:
    f.write(md_text)
with open(os.path.join(OUTDIR, "nil_specific_passrate.tex"), "w") as f:
    f.write(tex_text)
# raw numbers as CSV for reproducibility
pd.DataFrame(rows).T.to_csv(os.path.join(OUTDIR, "nil_specific_passrate.csv"))

print(md_text)
print("\n--- LaTeX written; CSV written ---")
print(f"  {OUTDIR}/nil_specific_passrate.md")
print(f"  {OUTDIR}/nil_specific_passrate.tex")
print(f"  {OUTDIR}/nil_specific_passrate.csv")

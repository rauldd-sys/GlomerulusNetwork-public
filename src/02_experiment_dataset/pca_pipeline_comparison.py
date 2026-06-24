#!/usr/bin/env python3
"""
PCA comparison of the canonical pipelines, made as comparable as possible.

Two spaces, per cell type:
  (A) CONTINUOUS count space — the normalization/transformation each pipeline applies to counts:
        P1 = raw (uncorrected), P2 = ComBat-seq, P3 & V = UQ+ComBat
      (P3 and V share the same sample-level matrix; they differ only in the PKN correlation step.)
  (B) BINARIZATION space at zeta=0.5 (full binarization, no NaN) — the only zeta that makes the
      pipelines' binarized matrices completely comparable (different inference-zeta give different
      NaN fractions). Raw/ComBat-seq use quantile-normalization (qnorm) then per-gene min-max;
      UQ+ComBat is the no-qnorm path. zeta=0.5 => call=1 if scaled value > 0.5 else 0.
      NB this is a GLOBAL binarization (all samples together) for visualization; the inference
      pipeline binarizes per-experiment. Reported: binary PCA + a pipeline-agreement heatmap.

Comparability controls: identical sample set, identical gene set (intersection, non-constant),
per-gene z-scoring (count PCA) before SVD. PCA via numpy SVD (no sklearn dependency).
"""
import os, numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = "/projects/mending/Raul/GlomerulusNetwork/models/promising_cross_exp/pca_comparison"
os.makedirs(OUT, exist_ok=True)
DATA = "/projects/mending/Raul/GlomerulusNetwork/data"

CELLS = {
 "POD": dict(
    base=f"{DATA}/podocyte_data",
    transforms={"P1: raw":"experiments_normalized_counts.csv",
                "P2: ComBat-seq":"combatseq_counts/combined_counts_matrix.csv",
                "P3 & V: UQ+ComBat":"uq_combat_counts/combined_counts_matrix.csv"},
    already_log={"P3 & V: UQ+ComBat"},   # UQ+ComBat is log2-scale already
    qnorm={"P1: raw","P2: ComBat-seq"}), # qnorm path for binarization
 "PEC": dict(
    base=f"{DATA}/pec_data",
    transforms={"P1: raw":"raw_counts/combined_raw_counts_matrix.csv",
                "P2: ComBat-seq":"combatseq_counts/combined_counts_matrix.csv",
                "P3 & V: UQ+ComBat":"uq_combat_counts/combined_counts_matrix.csv"},
    already_log={"P3 & V: UQ+ComBat"},
    qnorm={"P1: raw","P2: ComBat-seq"},
    cpm={"P1: raw"}),
}
CELLS["POD"]["cpm"] = {"P1: raw"}   # CPM-normalize the uncorrected raw panel (library-size) before log2

# Optional variant: replace the UQ+ComBat (P3/V) panel with UQ-only (pre-ComBat) to see clustering.
# UQ-only had the highest DESeq2 recall. uq_counts is COUNT-scale (log2 here) and stays no-qnorm.
UQ_MODE = os.environ.get("UQ_MODE", "combat")
SUFFIX = ""
if UQ_MODE == "only":
    SUFFIX = "_UQonly"
    for cell in CELLS:
        t = CELLS[cell]["transforms"]
        t.pop("P3 & V: UQ+ComBat", None)
        t["P3 & V: UQ-only"] = "uq_counts/combined_counts_matrix.csv"  # not already_log, not qnorm, not cpm

STUDY_COL = {"PARCC (VASN-KD)":"#1b9e77","GSE114987 (LATS2)":"#d95f02","GSE151484 (RARRES1)":"#7570b3",
             "GSE280773 (GPR124)":"#e7298a","EGFR_OE (human)":"#1b9e77","TGFB1_OE (rat)":"#d95f02"}

POD_CTRL = {"Scramble_1","Scramble_3","Scramble_4","GSM3161972","GSM3161973","GSM3161974","GSM3161975",
            "GSM4579271","GSM4579272","GSM4579273","NC-C1","NC-C2","NC-C3"}

def meta(cell, s):
    if cell == "POD":
        if s.startswith(("Scramble","SH.Vasn")): st="PARCC (VASN-KD)"
        elif s.startswith("GSM31619"): st="GSE114987 (LATS2)"
        elif s.startswith("GSM45792"): st="GSE151484 (RARRES1)"
        elif s.startswith(("NC-C","OE-C")): st="GSE280773 (GPR124)"
        else: st="?"
        cond = "control" if s in POD_CTRL else "treated"
    else:
        if s.startswith(("DMSO","EGFR")): st="EGFR_OE (human)"
        else: st="TGFB1_OE (rat)"
        cond = "control" if (s.startswith("DMSO") or "BL_48" in s) else "treated"
    return st, cond

def load_num(path):
    df = pd.read_csv(path, index_col=0, low_memory=False)
    df = df.apply(pd.to_numeric, errors="coerce").dropna(how="any")
    return df  # genes x samples

def quantile_normalize(df):           # normalize columns (samples) to a common distribution
    arr = df.values.astype(float)
    ref = np.sort(arr, axis=0).mean(axis=1)
    out = np.empty_like(arr)
    for j in range(arr.shape[1]):
        out[np.argsort(np.argsort(arr[:, j])), j] = ref
    return pd.DataFrame(out, index=df.index, columns=df.columns)

def quantile_normalize_perexp(df, groups):   # qnorm WITHIN each experiment (pipeline-faithful)
    out = df.copy()
    for cols in groups:
        cols = [c for c in cols if c in df.columns]
        if len(cols) >= 2:
            out[cols] = quantile_normalize(df[cols])
    return out

# experiment -> samples (for per-experiment qnorm, matching the per_exp binarization mode)
EXP_GROUPS = {
 "POD": {"PARCC":["Scramble_1","Scramble_3","Scramble_4","SH.Vasn_1","SH.Vasn_2","SH.Vasn_3"],
   "LATS2":["GSM3161972","GSM3161973","GSM3161974","GSM3161975","GSM3161976","GSM3161977","GSM3161978","GSM3161979"],
   "RARRES1":["GSM4579271","GSM4579272","GSM4579273","GSM4579274","GSM4579275","GSM4579276"],
   "GPR124":["NC-C1","NC-C2","NC-C3","OE-C1","OE-C2","OE-C3"]},
 "PEC": {"EGFR":["DMSO_1","DMSO_2","DMSO_3","EGFR_1","EGFR_2","EGFR_3"],
   "TGFB1":["BL_48_1_count","BL_48_3_count","BL_48_4_count","BL_48_5_count","BL_48_6_count",
            "TGFb_48_1_count","TGFb_48_3_count","TGFb_48_4_count","TGFb_48_5_count","TGFb_48_6_count"]}}
# qnorm mode for the binarization-input row: "pooled" (global) or "perexp" (pipeline-faithful)
QNORM_MODE = os.environ.get("QNORM_MODE", "pooled")
if QNORM_MODE == "perexp": SUFFIX += "_perexp"

def pca_svd(X):                       # X samples x features (already centered/scaled as desired)
    U, S, Vt = np.linalg.svd(X, full_matrices=False)
    scores = U * S
    var = (S**2) / np.sum(S**2)
    return scores, var

def scatter(ax, scores, var, samples, cell, title):
    for i, s in enumerate(samples):
        st, cond = meta(cell, s)
        ax.scatter(scores[i,0], scores[i,1], c=STUDY_COL.get(st,"#999"),
                   marker=("o" if cond=="control" else "^"), s=70,
                   edgecolor="k", linewidth=0.4, alpha=0.9)
    ax.set_xlabel(f"PC1 ({100*var[0]:.0f}%)"); ax.set_ylabel(f"PC2 ({100*var[1]:.0f}%)")
    ax.set_title(title, fontsize=11)

def legend_handles(cell):
    studies = sorted({meta(cell,s)[0] for s in CELLS[cell]["_samples"]})
    h = [plt.Line2D([],[],marker="o",ls="",mfc=STUDY_COL[st],mec="k",ms=8,label=st) for st in studies]
    h += [plt.Line2D([],[],marker="o",ls="",mfc="#bbb",mec="k",ms=8,label="control"),
          plt.Line2D([],[],marker="^",ls="",mfc="#bbb",mec="k",ms=8,label="treated")]
    return h

# ---- load + align per cell ----
for cell, cfg in CELLS.items():
    mats = {}
    for name, rel in cfg["transforms"].items():
        p = os.path.join(cfg["base"], rel)
        if not os.path.exists(p): print(f"[{cell}] MISSING {p}"); continue
        mats[name] = load_num(p)
    samples = sorted(set.intersection(*[set(m.columns) for m in mats.values()]))
    genes   = sorted(set.intersection(*[set(m.index)   for m in mats.values()]))
    cfg["_samples"] = samples
    print(f"\n[{cell}] aligned: {len(samples)} samples, {len(genes)} genes, transforms={list(mats)}")

    # ----- (A) continuous PCA: two spaces (correlation-input vs binarization-input w/ qnorm) -----
    def make_X(name, do_qnorm):
        M = mats[name].loc[genes, samples].astype(float)
        if name in cfg.get("cpm", set()): M = M.div(M.sum(0), axis=1) * 1e6   # CPM (library size)
        if name not in cfg["already_log"]: M = np.log2(M + 1)
        if do_qnorm and name in cfg["qnorm"]:                                  # qnorm = P1/P2 bin step
            M = quantile_normalize_perexp(M, EXP_GROUPS[cell].values()) if QNORM_MODE == "perexp" \
                else quantile_normalize(M)
        X = M.T.values.astype(float)
        keep = np.isfinite(X).all(0) & (X.std(0) > 0)
        X = X[:, keep]
        return (X - X.mean(0)) / X.std(0)                                      # z-score genes
    qmode_lbl = "per-exp qnorm" if QNORM_MODE == "perexp" else "pooled qnorm"
    rows = [("PKN-correlation input\n(no qnorm)", False),
            (f"Binarization input\n({qmode_lbl}, P1/P2)", True)]
    fig, axes = plt.subplots(2, len(mats), figsize=(5*len(mats), 9.2))
    for r, (rlab, doqn) in enumerate(rows):
        for c, name in enumerate(mats):
            sc, var = pca_svd(make_X(name, doqn))
            qtag = " + qnorm" if (doqn and name in cfg["qnorm"]) else (" (no qnorm)" if doqn else "")
            scatter(axes[r, c], sc, var, samples, cell, name + qtag)
    fig.text(0.012, 0.71, rows[0][0], rotation=90, va="center", ha="center", fontsize=10, fontweight="bold")
    fig.text(0.012, 0.30, rows[1][0], rotation=90, va="center", ha="center", fontsize=10, fontweight="bold")
    fig.legend(handles=legend_handles(cell), loc="lower center", ncol=6, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5,-0.01))
    fig.suptitle(f"{cell} — sample PCA across pipeline transformations\n"
                 f"({qmode_lbl} for P1/P2 = the binarization step; PC1 = batch dominance)", fontsize=12)
    fig.tight_layout(rect=[0.055,0.05,1,0.94])
    fig.savefig(f"{OUT}/fig_count_pca_{cell}{SUFFIX}.png", dpi=200); plt.close(fig)
    # report PC1 both spaces
    for name in mats:
        v0 = pca_svd(make_X(name, False))[1][0]*100; v1 = pca_svd(make_X(name, True))[1][0]*100
        print(f"   [{cell}] {name:18} PC1 corr-input={v0:4.0f}%  PC1 bin-input={v1:4.0f}%")

    # ----- (B) binarization at zeta=0.5 -----
    binmats = {}
    for name, m in mats.items():
        M = m.loc[genes, samples].astype(float)
        if name in cfg.get("cpm", set()): M = M.div(M.sum(0), axis=1) * 1e6
        if name not in cfg["already_log"]: M = np.log2(M + 1)
        if name in cfg["qnorm"]: M = quantile_normalize(M)
        rng = M.max(1) - M.min(1)
        mm = (M.sub(M.min(1), axis=0)).div(rng.replace(0, np.nan), axis=0)   # per-gene min-max
        b = (mm > 0.5).astype(float)
        b[rng.values == 0] = 0                                               # constant genes -> 0
        binmats[name] = b
    # keep genes non-constant in ALL pipelines (informative for binary PCA / agreement)
    info = None
    for b in binmats.values():
        nz = (b.nunique(axis=1) > 1)
        info = nz if info is None else (info & nz)
    info_genes = info[info].index
    names = list(binmats.keys())

    fig, axes = plt.subplots(2, 2, figsize=(11, 9))
    for ax, name in zip(axes.flat[:3], names):
        B = binmats[name].loc[info_genes, samples].T.values
        Bc = B - B.mean(0)
        sc, var = pca_svd(Bc)
        scatter(ax, sc, var, samples, cell, name + " (binary)")
    # agreement heatmap (mean cell-agreement over info genes)
    axh = axes.flat[3]
    K = len(names); A = np.ones((K,K))
    for i in range(K):
        for j in range(K):
            Bi = binmats[names[i]].loc[info_genes, samples].values
            Bj = binmats[names[j]].loc[info_genes, samples].values
            A[i,j] = (Bi == Bj).mean()
    im = axh.imshow(A, vmin=0.5, vmax=1.0, cmap="viridis")
    axh.set_xticks(range(K)); axh.set_yticks(range(K))
    axh.set_xticklabels([n.split(":")[0] for n in names], rotation=30, ha="right", fontsize=8)
    axh.set_yticklabels([n.split(":")[0] for n in names], fontsize=8)
    for i in range(K):
        for j in range(K):
            axh.text(j,i,f"{A[i,j]:.2f}",ha="center",va="center",
                     color="w" if A[i,j]<0.85 else "k", fontsize=9)
    axh.set_title("Pipeline binarization agreement\n(fraction of matching calls)", fontsize=10)
    fig.colorbar(im, ax=axh, fraction=0.046, pad=0.04)
    fig.legend(handles=legend_handles(cell), loc="lower center", ncol=6, frameon=False, fontsize=8.5,
               bbox_to_anchor=(0.5,-0.01))
    fig.suptitle(f"{cell} — binarization space at ζ=0.5 ({len(info_genes)} informative genes)", fontsize=13)
    fig.tight_layout(rect=[0,0.05,1,0.96])
    fig.savefig(f"{OUT}/fig_binary_pca_{cell}{SUFFIX}.png", dpi=200); plt.close(fig)
    print(f"[{cell}] agreement matrix ({names}):\n{np.round(A,3)}")
    print(f"[{cell}] wrote fig_count_pca_{cell}{SUFFIX}.png, fig_binary_pca_{cell}{SUFFIX}.png  (info genes={len(info_genes)})")
print("\nDONE")

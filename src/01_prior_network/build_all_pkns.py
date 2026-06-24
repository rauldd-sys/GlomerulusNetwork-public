"""Build the full PKN matrix for the signfix PKN x binarization sweep.

Enumerates the 18 non-redundant prior-knowledge networks per cell type and calls
build_per_exp_corr_network.py once per variant (isolated subprocess), then writes a
PKN_MANIFEST.tsv summarising every output.

Grid per cell (see plan i-want-a-full-piped-penguin.md):
  Spearman, Fisher per-exp, log inert:
    {raw, combatseq} x FDR{005,001}                                  -> 4
  Pearson, Fisher per-exp:
    {raw, raw+log2, combatseq, combatseq+log2} x FDR{005,001}        -> 8
  Pearson, UQ families:
    uqcombat pooled, uqcombat per-exp, uqlog pooled(no ComBat)        -> 6
                                                            total per cell = 18

Spearman+log2 variants are intentionally omitted (rank-invariant => identical to
Spearman+raw / Spearman+combatseq). UQ count bases are already log-scaled in R, so the
builder runs with --log-transform none on them (Pearson on the pre-logged matrix).

Run:
    python src/01_prior_network/build_all_pkns.py            # both cells
    python src/01_prior_network/build_all_pkns.py --cells pec
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve()
PROJECT_ROOT = HERE.parents[2]
BUILDER = HERE.parent / "build_per_exp_corr_network.py"
PY = sys.executable

# Per-cell static inputs
CELLS = {
    "pod": {
        "config": "podocyte",
        "data": PROJECT_ROOT / "data" / "podocyte_data",
        "source_pkn": "network_pkn_w_podocyte_genesets.tsv",
    },
    "pec": {
        "config": "pec",
        "data": PROJECT_ROOT / "data" / "pec_data",
        "source_pkn": "network_pkn_w_pec_genesets.tsv",
    },
}

FDRS = {"005": 0.05, "001": 0.01}


def variants(data: Path):
    """Yield (name_stem, builder_kwargs) for the 18 PKNs of one cell.

    builder_kwargs keys: method, corr_mode, log, counts_dir, counts_file.
    """
    # base -> (counts_dir relative, counts_file relative)
    perexp_dir = {
        "raw": "raw_counts_split",
        "combatseq": "combatseq_counts",
        "uqcombat": "uq_combat_counts_split",
    }
    pooled_file = {
        "uqcombat": "uq_combat_counts/combined_counts_matrix.csv",
        "uqlog": "uq_log_counts/combined_counts_matrix.csv",
    }

    specs = []
    # A) Spearman, Fisher per-exp (log inert -> omit log2 duplicates)
    for base in ("raw", "combatseq"):
        specs.append((f"{base}_spearman_perexp", dict(
            method="spearman", corr_mode="perexp", log="none",
            counts_dir=data / perexp_dir[base])))
    # B) Pearson, Fisher per-exp, with/without log2
    for base in ("raw", "combatseq"):
        specs.append((f"{base}_pearson_perexp", dict(
            method="pearson", corr_mode="perexp", log="none",
            counts_dir=data / perexp_dir[base])))
        specs.append((f"{base}log2_pearson_perexp", dict(
            method="pearson", corr_mode="perexp", log="log2-1pct",
            counts_dir=data / perexp_dir[base])))
    # C) UQ families, Pearson (count bases already log-scaled => log none)
    specs.append(("uqcombat_pearson_pooled", dict(
        method="pearson", corr_mode="pooled", log="none",
        counts_file=data / pooled_file["uqcombat"])))
    specs.append(("uqcombat_pearson_perexp", dict(
        method="pearson", corr_mode="perexp", log="none",
        counts_dir=data / perexp_dir["uqcombat"])))
    specs.append(("uqlog_pearson_pooled", dict(
        method="pearson", corr_mode="pooled", log="none",
        counts_file=data / pooled_file["uqlog"])))
    # D) UQ+log+ComBat with SPEARMAN (pooled) — Spearman analog of the
    # Johnson & Krishnan UQ+ComBat+Pearson prior; pooled is where ComBat's batch
    # removal changes a rank-based correlation (per-exp Spearman would be rank-
    # invariant to log/ComBat, hence ~redundant with raw_spearman_perexp).
    specs.append(("uqcombat_spearman_pooled", dict(
        method="spearman", corr_mode="pooled", log="none",
        counts_file=data / pooled_file["uqcombat"])))
    # per-exp Spearman variant (report's P3). NB: within one experiment log2 & ComBat
    # are monotonic per gene -> rank-invariant, so this is expected to be ~redundant
    # with raw_spearman_perexp (only UQ's per-sample scaling differs). Verified empirically.
    specs.append(("uqcombat_spearman_perexp", dict(
        method="spearman", corr_mode="perexp", log="none",
        counts_dir=data / perexp_dir["uqcombat"])))

    for stem, kw in specs:
        for fdr_tag in FDRS:
            yield f"{stem}_FDR{fdr_tag}", fdr_tag, kw


def build_one(cell: str, name: str, fdr_tag: str, kw: dict,
              out_dir: Path, log_dir: Path) -> dict:
    info = CELLS[cell]
    out_path = out_dir / f"pkn_{cell}_{name}.tsv"
    argv = [
        PY, str(BUILDER),
        "--config", info["config"],
        "--network", str(info["data"] / info["source_pkn"]),
        "--out", str(out_path),
        "--method", kw["method"],
        "--corr-mode", kw["corr_mode"],
        "--log-transform", kw["log"],
        "--fdr-alpha", str(FDRS[fdr_tag]),
    ]
    if "counts_dir" in kw:
        argv += ["--counts-dir", str(kw["counts_dir"])]
    if "counts_file" in kw:
        argv += ["--counts-file", str(kw["counts_file"])]

    t0 = time.time()
    log_path = log_dir / f"pkn_{cell}_{name}.log"
    with open(log_path, "w") as lf:
        proc = subprocess.run(argv, stdout=lf, stderr=subprocess.STDOUT)
    dt = time.time() - t0

    row = dict(cell=cell, name=name, fdr=fdr_tag, method=kw["method"],
               corr_mode=kw["corr_mode"], log=kw["log"],
               out=out_path.name, seconds=round(dt, 1),
               status="OK" if proc.returncode == 0 else f"FAIL({proc.returncode})")
    if proc.returncode == 0 and out_path.exists():
        d = pd.read_csv(out_path, sep="\t")
        nodes = set(d["preferredName_A"]) | set(d["preferredName_B"])
        selfloops = (d["preferredName_A"] == d["preferredName_B"]).sum()
        row.update(
            edges=len(d), nodes=len(nodes),
            pos=int((d["sign"] == 1).sum()), neg=int((d["sign"] == -1).sum()),
            sign2=int((d["sign"] == 2).sum()), selfloops=int(selfloops),
        )
    else:
        row.update(edges=-1, nodes=-1, pos=-1, neg=-1, sign2=-1, selfloops=-1)
    print(f"  [{row['status']:>8}] {out_path.name:<46} "
          f"edges={row['edges']:>6} nodes={row['nodes']:>5} "
          f"sign2={row['sign2']} ({row['seconds']}s)")
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cells", nargs="+", default=["pod", "pec"], choices=["pod", "pec"])
    ap.add_argument("--out-root", type=Path, default=None,
                    help="Output root (default: <data>/<cell>_data/pkn_sweep).")
    ap.add_argument("--jobs", type=int, default=12,
                    help="Parallel builds (each is an independent subprocess). Default 12.")
    args = ap.parse_args()

    # Enumerate every (cell, variant) build task up front, then run a thread pool
    # (each task is a subprocess, so threads give real parallelism).
    tasks = []
    for cell in args.cells:
        data = CELLS[cell]["data"]
        out_dir = (args.out_root / cell) if args.out_root else (data / "pkn_sweep")
        log_dir = out_dir / "logs"
        out_dir.mkdir(parents=True, exist_ok=True)
        log_dir.mkdir(parents=True, exist_ok=True)
        for name, fdr_tag, kw in variants(data):
            tasks.append((cell, name, fdr_tag, kw, out_dir, log_dir))

    print(f"Building {len(tasks)} PKNs with {args.jobs} parallel workers...")
    manifest = []
    with ThreadPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(build_one, *t) for t in tasks]
        for fut in as_completed(futs):
            manifest.append(fut.result())

    mdf = pd.DataFrame(manifest).sort_values(["cell", "name"]).reset_index(drop=True)
    man_path = (args.out_root or PROJECT_ROOT / "data") / "PKN_MANIFEST.tsv"
    mdf.to_csv(man_path, sep="\t", index=False)
    print(f"\nManifest ({len(mdf)} PKNs) -> {man_path}")
    n_fail = (mdf["status"] != "OK").sum()
    n_badsign = (mdf["sign2"] > 0).sum()
    print(f"  failures: {n_fail}   PKNs with unresolved sign2: {n_badsign}")
    if n_fail or n_badsign:
        sys.exit(1)


if __name__ == "__main__":
    main()

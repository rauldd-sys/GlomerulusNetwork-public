#!/usr/bin/env python
"""contrast_table.py — reproducible head-to-head contrast across a group of networks.

Given a group of networks (e.g. a per-cell "trio"), this:
  1. validates each network with the canonical pipeline  -- constant-fold the
     connected solution (protecting the validation genes), then run
     validate_bnet.py (MaBoSS) -> per-network res.tsv (cached/reused with --reuse);
  2. SELECTS the contrast set = experiments SCORABLE in *every* network of the
     group (Status not starting with "SKIP_"); optional --dedup drops exact
     (perturbation, readouts) duplicates;
  3. OUTPUTS the comparison on that common set, per network:
        Lenient  = dominant terminal phenotype == expected   (Status == PASS)
        Strict   = lenient AND P(dominant) >= ~0.5            (Strict_Status == PASS)
        Specific = strict passes whose expected phenotype is a named (non-<nil>) state
        Nil      = strict passes whose expected phenotype is <nil> (all readouts OFF)

Writes <out-prefix>.tsv, <out-prefix>.md, and <out-prefix>_experiments.txt
(the actual contrast experiments). Fully reproducible: one command regenerates
the table from the solutions.

Example (POD trio):
  contrast_table.py --cell POD --dedup --reuse \
    --validation data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv \
    --results-dir src/04_validation/results/contrast \
    --out-prefix src/04_validation/results/TRIO_CONTRAST_HEADTOHEAD \
    --net Podocyte_combatseq_FDR005_bin0.02=models/promising_runs/Podocyte_combatseq_FDR005_bin0.02/solution_connected.bnet \
    --net POD_raw_uqpooledpearson_FDR005_bin0.02=models/promising_runs/POD_raw_uqpooledpearson_FDR005_bin0.02/solution_connected.bnet \
    --net Podocyte_raw_FDR005=models/promising_runs/Podocyte_raw_FDR005/solution_connected.bnet
"""
import argparse, os, subprocess, sys
import pandas as pd

THIS = os.path.dirname(os.path.abspath(__file__))


def ensure_res(name, bnet, val, outdir, engine, sc, mt, threads, reuse):
    """Validate one network (fold -> validate_bnet) -> res.tsv path. Reused if present."""
    res = os.path.join(outdir, f"{name}_res.tsv")
    if reuse and os.path.exists(res):
        print(f"  [reuse] {name}: {res}", flush=True)
        return res
    folded = os.path.join(outdir, f"{name}_folded.bnet")
    print(f"  [fold ] {name}", flush=True)
    subprocess.run([sys.executable, os.path.join(THIS, "constant_fold.py"),
                    "--bnet", bnet, "--out", folded, "--protect-tsv", val],
                   check=True)
    print(f"  [valid] {name} ({engine}, sample_count={sc})", flush=True)
    subprocess.run([sys.executable, os.path.join(THIS, "validate_bnet.py"),
                    "--engine", engine, "--bnet", folded, "--validation", val,
                    "--output", res, "--sample-count", str(sc),
                    "--max-time", str(mt), "--threads", str(threads)], check=True)
    return res


def scorable(df):
    """Exp indices that were actually scored (perturbation + >=1 readout present)."""
    return set(df.loc[~df["Status"].astype(str).str.startswith("SKIP"), "Exp"])


def is_nil(x):
    return str(x).strip() in ("<nil>", "nan", "", "{}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cell", required=True)
    ap.add_argument("--validation", required=True)
    ap.add_argument("--net", action="append", required=True,
                    help="NAME=path/to/connected.bnet  (repeatable)")
    ap.add_argument("--results-dir", required=True,
                    help="where per-network res.tsv are written/cached")
    ap.add_argument("--engine", default="maboss")
    ap.add_argument("--sample-count", type=int, default=10000)
    ap.add_argument("--max-time", type=int, default=50)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--dedup", action="store_true",
                    help="drop exact (perturbation, readouts) duplicate experiments")
    ap.add_argument("--reuse", action="store_true",
                    help="reuse an existing per-network res.tsv instead of re-validating")
    ap.add_argument("--out-prefix", required=True)
    args = ap.parse_args()
    os.makedirs(args.results_dir, exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_prefix)), exist_ok=True)

    # 1. validate each network -> res.tsv
    nets = {}
    order = []
    for spec in args.net:
        name, bnet = spec.split("=", 1)
        order.append(name)
        res = ensure_res(name, bnet, args.validation, args.results_dir,
                         args.engine, args.sample_count, args.max_time,
                         args.threads, args.reuse)
        nets[name] = pd.read_csv(res, sep="\t")

    # 2. SELECT contrast set = scorable in EVERY network
    common = None
    for name in order:
        s = scorable(nets[name])
        common = s if common is None else (common & s)
    common = sorted(common)

    ref = nets[order[0]].set_index("Exp")
    if args.dedup:
        seen, kept = set(), []
        for e in common:
            key = (str(ref.loc[e, "Perturbation"]), str(ref.loc[e, "Readouts"]))
            if key in seen:
                continue
            seen.add(key)
            kept.append(e)
        common = kept

    # 3. OUTPUT comparison on the common set
    rows = []
    for name in order:
        sub = nets[name].set_index("Exp").loc[common]
        strict_mask = sub["Strict_Status"].astype(str) == "PASS"
        nil_mask = sub["Expected_Phenotype"].map(is_nil)
        rows.append({
            "Cell": args.cell, "Network": name, "Contrast_N": len(common),
            "Lenient": int((sub["Status"].astype(str) == "PASS").sum()),
            "Strict": int(strict_mask.sum()),
            "Specific": int((strict_mask & ~nil_mask).sum()),
            "Nil": int((strict_mask & nil_mask).sum()),
        })
    out = pd.DataFrame(rows)
    out.to_csv(args.out_prefix + ".tsv", sep="\t", index=False)

    with open(args.out_prefix + ".md", "w") as fh:
        fh.write(f"# {args.cell} contrast head-to-head "
                 f"(engine={args.engine}, sample_count={args.sample_count}, "
                 f"dedup={args.dedup})\n\n")
        fh.write(f"Contrast set = {len(common)} experiments scorable in all "
                 f"{len(order)} networks. Strict split into specific vs `<nil>`.\n\n")
        fh.write("| Network | Lenient | Strict | Specific | `<nil>` |\n|---|---|---|---|---|\n")
        for r in rows:
            fh.write(f"| {r['Network']} | {r['Lenient']}/{r['Contrast_N']} | "
                     f"{r['Strict']}/{r['Contrast_N']} | {r['Specific']} | {r['Nil']} |\n")

    with open(args.out_prefix + "_experiments.txt", "w") as fh:
        fh.write(f"# {args.cell} contrast set ({len(common)} experiments, "
                 f"scorable in all {len(order)} networks; dedup={args.dedup})\n")
        for e in common:
            fh.write(f"Exp {e:>2} | {ref.loc[e, 'Perturbation']} -> "
                     f"{ref.loc[e, 'Readouts']}\n")

    print(f"\nContrast set: {len(common)} experiments scorable in all {len(order)} networks")
    print(out.to_string(index=False))
    print(f"\nwrote {args.out_prefix}.tsv / .md / _experiments.txt")


if __name__ == "__main__":
    main()

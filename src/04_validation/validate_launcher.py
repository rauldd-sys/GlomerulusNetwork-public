#!/usr/bin/env python
"""validate_launcher.py — HTCondor harness to validate the promising networks.

Enumerates jobs over (promising_run x engine) for ALL three cell lines:

    Podocyte_*      -> data/podocyte_data/validation_data/Pert_genes_val.tsv
    PEC_*           -> data/pec_data/validation_data/Pert_genes_val_PEC.tsv
    Glomerulus_*    -> data/glomerulus_data/validation_data/Pert_genes_val_Glom_<SET>.tsv

For each network it queues two jobs, one per engine:
    mpbn    most-permissive on the full connected network (no node limit)
    maboss  constant-fold (protecting validation genes) then in-process cmaboss

10 promising runs x 2 engines = 20 jobs by default. Each job runs in its own
output dir (isolated CWD). Mirrors the sweep launcher's concurrency-limit and
submit conventions.

Usage:
    python validate_launcher.py --dry-run
    python validate_launcher.py --generate
    python validate_launcher.py --generate --submit
    python validate_launcher.py --collect
"""

import argparse
import json
import os
import subprocess
import sys
from datetime import datetime
from pathlib import Path

# --- fixed paths (project tree on NFS, visible to execute nodes) --------------
REPO = Path("/projects/mending/Raul/GlomerulusNetwork")
PROMISING = REPO / "models" / "promising_runs"
# Force the /projects mount (the one execute nodes mount). __file__ may resolve to
# the submit-node-only /import/pr_mending alias, which execute nodes do NOT mount,
# so deriving paths from it sends every job's working dir / scripts to a path that
# doesn't exist on the worker. All sweep paths use /projects too.
THIS_DIR = REPO / "src" / "04_validation"
FOLD_SCRIPT = THIS_DIR / "constant_fold.py"
VALIDATE_SCRIPT = THIS_DIR / "validate_bnet.py"
RESULTS_BASE = THIS_DIR / "results" / "condor"

PYTHON_BIN = "/workspaces/biocomp/duran/venvs/nordic/bin/python"

# Bioclust global concurrency limits (see launcher.py).
CONCURRENCY_LIMIT_NAME = "duran_limit"
BIOCLUST_MEM_LIMIT_GB = 1536
BIOCLUST_CPU_LIMIT = 500

VAL_PODOCYTE = REPO / "data/podocyte_data/validation_data/Pert_genes_val.tsv"
VAL_PEC = REPO / "data/pec_data/validation_data/Pert_genes_val_PEC.tsv"
# Expanded + deduped sets (original + PubMed-verified new experiments).
VAL_PODOCYTE_EXP = REPO / "data/podocyte_data/validation_data/Pert_genes_val_expanded.tsv"
VAL_PEC_EXP = REPO / "data/pec_data/validation_data/Pert_genes_val_PEC_expanded.tsv"
GLOM_SETS = {
    "ALL": REPO / "data/glomerulus_data/validation_data/Pert_genes_val_Glom_ALL.tsv",
    "whole": REPO / "data/glomerulus_data/validation_data/Pert_genes_val_Glom_whole.tsv",
    "cell": REPO / "data/glomerulus_data/validation_data/Pert_genes_val_Glom.tsv",
}


def validation_tsv_for(run_name, glom_set, expanded=False):
    if run_name.startswith("Podocyte"):
        return VAL_PODOCYTE_EXP if expanded else VAL_PODOCYTE
    if run_name.startswith("PEC"):
        return VAL_PEC_EXP if expanded else VAL_PEC
    if run_name.startswith("Glomerulus"):
        return GLOM_SETS[glom_set]   # no expanded glom set
    raise ValueError(f"cannot map validation set for run '{run_name}'")


def enumerate_runs(bnet_name, runs_filter):
    runs = []
    for d in sorted(PROMISING.iterdir()):
        if not d.is_dir():
            continue
        if not (d / bnet_name).exists():
            continue
        if runs_filter and not any(f in d.name for f in runs_filter):
            continue
        runs.append(d)
    return runs


def build_jobs(args):
    runs = enumerate_runs(args.bnet_name, args.runs)
    jobs = []
    for d in runs:
        vtsv = validation_tsv_for(d.name, args.glom_set, args.expanded)
        for engine in args.engines:
            jobs.append({
                "run_name": d.name,
                "run_dir": str(d),
                "bnet": args.bnet_name,
                "engine": engine,
                "validation_tsv": str(vtsv),
                "results_dir": str(RESULTS_BASE),
                "fold_script": str(FOLD_SCRIPT),
                "validate_script": str(VALIDATE_SCRIPT),
                "sample_count": args.sample_count,
                "max_time": args.max_time,
                "seed": args.seed,
                "null": args.null,
                "threads": args.request_cpus,
            })
    return jobs


def generate(args):
    jobs = build_jobs(args)
    jobs_dir = RESULTS_BASE / "_jobs"
    logs_dir = RESULTS_BASE / "_logs"
    for dd in (RESULTS_BASE, jobs_dir, logs_dir):
        dd.mkdir(parents=True, exist_ok=True)

    manifest_lines = []
    for i, job in enumerate(jobs, 1):
        jf = jobs_dir / f"job_{i:03d}.json"
        with open(jf, "w") as f:
            json.dump(job, f, indent=2)
        out_dir = RESULTS_BASE / f"{job['run_name']}__{job['engine']}"
        out_dir.mkdir(parents=True, exist_ok=True)   # worker chdir's here
        manifest_lines.append(str(jf))

    manifest = RESULTS_BASE / "manifest.txt"
    manifest.write_text("\n".join(manifest_lines) + "\n")

    cpus, mem_gb = args.request_cpus, args.request_memory_gb
    mem_w = int(round((10000 / BIOCLUST_MEM_LIMIT_GB) * mem_gb))
    cpu_w = int(round((10000 / BIOCLUST_CPU_LIMIT) * cpus))
    cl = f"{CONCURRENCY_LIMIT_NAME}_mem:{mem_w}, {CONCURRENCY_LIMIT_NAME}_cpu:{cpu_w}"

    submit = RESULTS_BASE / "validate.sub"
    submit.write_text(
        f"# Generated by validate_launcher.py {datetime.now().isoformat()}\n"
        f"# {len(jobs)} validation jobs ({len(jobs)//max(1,len(args.engines))} runs "
        f"x {len(args.engines)} engines), max {args.max_concurrent} concurrent\n"
        f"\n"
        f"InitialDir = {RESULTS_BASE}\n"
        f"executable = {PYTHON_BIN}\n"
        f"arguments  = {THIS_DIR / 'validate_worker.py'} $(params_file)\n"
        f"\n"
        f"request_cpus   = {cpus}\n"
        f"request_memory = {mem_gb}GB\n"
        f"accounting_group = {args.accounting_group}\n"
        f"concurrency_limits = {cl}\n"
        f"\n"
        f"max_materialize = {args.max_concurrent}\n"
        f"\n"
        f"output = {logs_dir}/job_$(Process).out\n"
        f"error  = {logs_dir}/job_$(Process).err\n"
        f"log    = {logs_dir}/condor.log\n"
        f"\n"
        f"queue params_file from {manifest}\n"
    )
    print(f"Generated {len(jobs)} jobs")
    print(f"  jobs:     {jobs_dir}/")
    print(f"  submit:   {submit}")
    print(f"  results:  {RESULTS_BASE}/")
    print(f"\nTo submit:  condor_submit {submit}")
    return submit


def submit(submit_path):
    if not submit_path.exists():
        print(f"No submit file at {submit_path}. Run --generate first.")
        return
    print(f"Submitting: condor_submit {submit_path}")
    r = subprocess.run(["condor_submit", str(submit_path)],
                       capture_output=True, text=True)
    print(r.stdout)
    if r.returncode != 0:
        print(f"Error: {r.stderr}", file=sys.stderr)


def collect():
    results = sorted(RESULTS_BASE.glob("result_*.json"))
    if not results:
        print("No result_*.json found yet.")
        return
    rows = []
    for f in results:
        try:
            rows.append(json.load(open(f)))
        except (json.JSONDecodeError, OSError):
            continue
    rows.sort(key=lambda r: (r.get("run_name", ""), r.get("engine", "")))

    lines = [
        "# Promising-network validation — report",
        f"Generated: {datetime.now().isoformat()}",
        f"Results: {len(rows)}",
        "",
        "| Run | Engine | Nodes | Exp lenient | Exp strict (P>=.5) | Gene acc | Skip | Outcome | Time |",
        "|-----|--------|-------|-------------|--------------------|----------|------|---------|------|",
    ]
    for r in rows:
        s = r.get("summary", {})
        nodes = s.get("n_genes", "-")
        if r.get("engine") == "maboss" and r.get("fold"):
            nodes = f"{r['fold'].get('n_before','?')}->{r['fold'].get('n_after','?')}"
        ep = (f"{s.get('exp_pass','?')}/{s.get('exp_total','?')}" if s else "-")
        es = (f"{s.get('exp_pass_strict','?')}/{s.get('exp_total','?')}" if s else "-")
        ga = (f"{100*s['gene_accuracy']:.0f}%"
              if s.get("gene_accuracy") is not None else "-")
        lines.append(
            f"| {r.get('run_name','?')} | {r.get('engine','?')} | {nodes} | "
            f"{ep} | {es} | {ga} | {s.get('n_skipped','-')} | {r.get('outcome','?')} | "
            f"{r.get('wall_seconds','-')}s |")
    report = RESULTS_BASE / "VALIDATION_REPORT.md"
    report.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))
    print(f"\nReport: {report}")


def main():
    p = argparse.ArgumentParser(description="Condor validation harness for promising networks")
    p.add_argument("--dry-run", action="store_true")
    p.add_argument("--generate", action="store_true")
    p.add_argument("--submit", action="store_true")
    p.add_argument("--collect", action="store_true")
    p.add_argument("--engines", nargs="+", default=["mpbn", "maboss"],
                   choices=["mpbn", "maboss"])
    p.add_argument("--glom-set", default="ALL", choices=list(GLOM_SETS),
                   help="Glomerulus validation set (ALL=56, whole=23, cell=33)")
    p.add_argument("--expanded", action="store_true",
                   help="Use the expanded+deduped PEC/Pod validation sets "
                        "(original + PubMed-verified new experiments)")
    p.add_argument("--bnet-name", default="solution_connected.bnet")
    p.add_argument("--runs", nargs="*", default=None,
                   help="Substring filter on run names (e.g. PEC Podocyte)")
    p.add_argument("--sample-count", type=int, default=1000)
    p.add_argument("--max-time", type=int, default=50)
    p.add_argument("--seed", type=int, default=123456)
    p.add_argument("--null", type=int, default=0,
                   help="Permutation null reps per job (0=off; heavy)")
    p.add_argument("--request-cpus", type=int, default=4)
    p.add_argument("--request-memory-gb", type=int, default=16)
    p.add_argument("--max-concurrent", type=int, default=20)
    p.add_argument("--accounting_group", default="LongJob.Weekly")
    p.add_argument("--results-subdir", default="condor",
                   help="Subdir under results/ (use e.g. 'condor_null' to avoid "
                        "clobbering the main validation outputs)")
    args = p.parse_args()

    # Allow redirecting all outputs to a separate results subdir (e.g. for nulls).
    global RESULTS_BASE
    RESULTS_BASE = THIS_DIR / "results" / args.results_subdir

    if args.dry_run:
        jobs = build_jobs(args)
        print(f"Would generate {len(jobs)} jobs "
              f"(glom-set={args.glom_set}, engines={args.engines}, "
              f"sample_count={args.sample_count}):\n")
        for j in jobs:
            print(f"  {j['run_name']:<42} {j['engine']:<7} "
                  f"<- {os.path.basename(j['validation_tsv'])}")
        return
    if args.generate:
        sp = generate(args)
        if args.submit:
            submit(sp)
        return
    if args.submit:
        submit(RESULTS_BASE / "validate.sub")
        return
    if args.collect:
        collect()
        return
    p.print_help()


if __name__ == "__main__":
    main()

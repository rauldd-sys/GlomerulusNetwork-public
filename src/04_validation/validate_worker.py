#!/usr/bin/env python
"""validate_worker.py — One HTCondor validation job: (fold ->) validate one network.

Reads a job JSON written by validate_launcher.py and runs ONE (network, engine)
validation:

  * engine == "mpbn"   : validate the full network directly (no node limit).
  * engine == "maboss" : constant-fold the network first (protecting all
                         perturbed/readout genes so perturbation propagates and
                         readouts stay observable), then validate the folded
                         (<=1024-node) network with in-process cmaboss.

Everything runs inside the job's own output directory (chdir), so concurrent jobs
never share a CWD — the shared-CWD hazard that produced the inference nan-rule
artifact. Writes res.tsv, per-experiment frequency plots, a folding manifest (for
maboss) and a result_<run>__<engine>.json the launcher's --collect reads.

Usage:
    python validate_worker.py job_0001.json
"""

import json
import os
import subprocess
import sys
import time


def run(cmd, log_path):
    """Run a subprocess, teeing combined output to log_path. Returns returncode."""
    with open(log_path, "a") as log:
        log.write("\n$ " + " ".join(cmd) + "\n")
        log.flush()
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        proc.wait()
        return proc.returncode


def main():
    if len(sys.argv) != 2:
        print("usage: validate_worker.py job.json", file=sys.stderr)
        raise SystemExit(2)

    with open(sys.argv[1]) as f:
        job = json.load(f)

    run_name = job["run_name"]
    engine = job["engine"]
    run_dir = job["run_dir"]
    bnet = os.path.join(run_dir, job["bnet"])
    validation_tsv = job["validation_tsv"]
    results_dir = job["results_dir"]
    fold_script = job["fold_script"]
    validate_script = job["validate_script"]
    sample_count = job.get("sample_count", 1000)
    max_time = job.get("max_time", 50)
    seed = job.get("seed", 123456)
    null = job.get("null", 0)
    threads = job.get("threads", 0)

    py = sys.executable  # the PYTHON_BIN condor launched us with

    tag = f"{run_name}__{engine}"
    out_dir = os.path.join(results_dir, tag)
    os.makedirs(out_dir, exist_ok=True)
    plot_dir = os.path.join(out_dir, "plots")
    log_path = os.path.join(out_dir, "worker.log")
    open(log_path, "w").close()

    # Isolate this job: any stray CWD writes (matplotlib, maboss scratch) land here.
    os.chdir(out_dir)

    t0 = time.time()
    result = {
        "run_name": run_name, "engine": engine, "tag": tag,
        "bnet": bnet, "validation_tsv": validation_tsv,
        "sample_count": sample_count, "max_time": max_time, "seed": seed,
        "outcome": "STARTED",
    }

    # --- Step 1: fold for MaBoSS (protect all validation genes) ----------------
    sim_bnet = bnet
    if engine == "maboss":
        folded = os.path.join(out_dir, "folded.bnet")
        rc = run([py, fold_script, "--bnet", bnet, "--out", folded,
                  "--protect-tsv", validation_tsv, "-v"], log_path)
        if rc != 0 or not os.path.exists(folded):
            result["outcome"] = "FOLD_FAILED"
            result["wall_seconds"] = round(time.time() - t0, 1)
            _write_result(results_dir, tag, result)
            print(f"[{tag}] FOLD_FAILED (rc={rc})")
            raise SystemExit(1)
        sim_bnet = folded
        manifest_path = folded + ".manifest.json"
        if os.path.exists(manifest_path):
            with open(manifest_path) as mf:
                result["fold"] = json.load(mf)

    # --- Step 2: validate ------------------------------------------------------
    summary_json = os.path.join(out_dir, "summary.json")
    cmd = [py, validate_script,
           "--engine", engine,
           "--bnet", sim_bnet,
           "--validation", validation_tsv,
           "--plot-dir", plot_dir,
           "--output", os.path.join(out_dir, "res.tsv"),
           "--summary-json", summary_json,
           "--sample-count", str(sample_count),
           "--max-time", str(max_time),
           "--seed", str(seed),
           "--threads", str(threads)]
    if null and int(null) > 0:
        cmd += ["--null", str(int(null))]
    rc = run(cmd, log_path)

    if rc == 0 and os.path.exists(summary_json):
        with open(summary_json) as sf:
            result["summary"] = json.load(sf)
        result["outcome"] = "SUCCESS"
    else:
        result["outcome"] = "VALIDATE_FAILED"
        result["returncode"] = rc

    result["wall_seconds"] = round(time.time() - t0, 1)
    _write_result(results_dir, tag, result)

    s = result.get("summary", {})
    print(f"[{tag}] {result['outcome']} | "
          f"exp lenient {s.get('exp_pass','?')}/{s.get('exp_total','?')} "
          f"strict {s.get('exp_pass_strict','?')}/{s.get('exp_total','?')} | "
          f"gene {s.get('gene_correct','?')}/{s.get('gene_total','?')} | "
          f"{result['wall_seconds']}s")
    if result["outcome"] != "SUCCESS":
        raise SystemExit(1)


def _write_result(results_dir, tag, result):
    path = os.path.join(results_dir, f"result_{tag}.json")
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        json.dump(result, f, indent=2)
    os.replace(tmp, path)


if __name__ == "__main__":
    main()

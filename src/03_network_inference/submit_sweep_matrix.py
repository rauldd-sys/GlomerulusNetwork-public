"""Drive launcher.py across the signfix sweep-matrix configs (Stage 4).

Generates (and optionally submits) the per-(cell,PKN,binmode) configs produced by
build_sweep_matrix.py. Default is generate-only (safe, no condor_submit); pass
--submit to actually queue jobs. Use --filter to restrict to a subset (substring
match on sweep_name) for a pilot run.

The global duran_limit_mem concurrency limit (constant across submissions) caps the
whole sweep at ~48 concurrent jobs regardless of how many configs are submitted, so
submitting all 180 at once is safe.

Examples:
    # Pilot: generate+submit the known-solvable cells, verify, then go full.
    python submit_sweep_matrix.py --filter uqcombat_pearson_pooled_FDR005_BINuqcombat --submit
    # Full sweep:
    python submit_sweep_matrix.py --all --submit
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from datetime import datetime
from pathlib import Path

CONFIG_DIR = Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix")
LAUNCHER = Path("/users/biocomp/duran/src/condor_sweep/launcher.py")
PY = sys.executable


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--all", action="store_true", help="Process every config.")
    ap.add_argument("--filter", default=None, help="Substring match on sweep_name.")
    ap.add_argument("--exclude", default=None,
                    help="Skip configs whose sweep_name contains this substring "
                         "(e.g. an already-submitted pilot).")
    ap.add_argument("--submit", action="store_true",
                    help="Actually condor_submit (default: --generate only).")
    args = ap.parse_args()
    if not args.all and not args.filter:
        ap.error("specify --all or --filter SUBSTR")

    configs = sorted(c for c in CONFIG_DIR.glob("*.json"))
    if args.filter:
        configs = [c for c in configs if args.filter in c.stem]
    if args.exclude:
        configs = [c for c in configs if args.exclude not in c.stem]
    if not configs:
        print("No matching configs.")
        return

    mode = ["--generate", "--submit"] if args.submit else ["--generate"]
    print(f"{'SUBMIT' if args.submit else 'GENERATE-ONLY'}: {len(configs)} configs\n")

    log = CONFIG_DIR / "SUBMISSION_LOG.txt"
    n_ok = n_pending = 0
    with open(log, "a") as lf:
        lf.write(f"\n# {datetime.now().isoformat()}  mode={'submit' if args.submit else 'gen'}  "
                 f"n={len(configs)}  filter={args.filter}\n")
        for c in configs:
            proc = subprocess.run([PY, str(LAUNCHER), str(c), *mode],
                                  capture_output=True, text=True)
            tail = proc.stdout.strip().splitlines()
            pend = next((l for l in tail if "Jobs to submit" in l), "")
            status = "OK" if proc.returncode == 0 else f"FAIL({proc.returncode})"
            n_ok += proc.returncode == 0
            print(f"  [{status}] {c.stem:<55} {pend.strip()}")
            lf.write(f"{status}\t{c.stem}\t{pend.strip()}\n")
            if proc.returncode != 0:
                lf.write(proc.stderr)
                print(f"      stderr: {proc.stderr.strip()[:200]}")

    print(f"\n{n_ok}/{len(configs)} configs processed OK. Log -> {log}")


if __name__ == "__main__":
    main()

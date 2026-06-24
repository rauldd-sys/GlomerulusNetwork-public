#!/usr/bin/env python
"""validate_model_matrix.py — full per-model validation matrix, written INTO the model.

Produces, under <model>/validation/, the 4-cell x engine matrix:

  full/unfolded/        res_mpbn.tsv                  (solution.bnet, no fold, MPBN)
  full/folded/          res_mpbn.tsv  res_maboss.tsv  (solution.bnet folded)
  connected/unfolded/   res_mpbn.tsv [res_maboss.tsv] (solution_connected.bnet, no fold)
  connected/folded/     res_mpbn.tsv  res_maboss.tsv  (solution_connected.bnet folded)

MaBoSS runs only when the network is <= MABOSS_MAX nodes (cmaboss limit); otherwise
that cell is skipped and logged in validation/matrix.log. MPBN has no node limit.
Folding is constant-folding with the validation genes protected. Reuses
constant_fold.py + validate_bnet.py so numbers match the rest of the pipeline.

Each cell also writes summary_<engine>.json. Folded networks are cached under
validation/_folded/.
"""
import argparse, os, subprocess, sys

THIS = os.path.dirname(os.path.abspath(__file__))
MABOSS_MAX = 1024


def nodes(bnet):
    with open(bnet) as fh:
        return sum(1 for l in fh if "," in l)


def fold(src, dst, vtsv):
    subprocess.run([sys.executable, f"{THIS}/constant_fold.py", "--bnet", src,
                    "--out", dst, "--protect-tsv", vtsv], check=True)


def validate(bnet, vtsv, engine, outdir, sc, mt, threads, log, plots=False):
    os.makedirs(outdir, exist_ok=True)
    n = nodes(bnet)
    if engine == "maboss" and n > MABOSS_MAX:
        msg = f"SKIP maboss {outdir}: {n} nodes > {MABOSS_MAX}"
        print("  " + msg, flush=True); log.write(msg + "\n"); log.flush()
        return
    res = f"{outdir}/res_{engine}.tsv"
    summ = f"{outdir}/summary_{engine}.json"
    print(f"  [{engine:6s}] {outdir.split('/validation/')[-1]} ({n} nodes)"
          f"{' +plots' if plots else ''}", flush=True)
    cmd = [sys.executable, f"{THIS}/validate_bnet.py", "--engine", engine,
           "--bnet", bnet, "--validation", vtsv, "--output", res,
           "--summary-json", summ, "--sample-count", str(sc),
           "--max-time", str(mt), "--threads", str(threads)]
    if plots:
        cmd += ["--plot-dir", f"{outdir}/plots_{engine}"]
    subprocess.run(cmd, check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir", required=True)
    ap.add_argument("--validation", required=True)
    ap.add_argument("--sample-count", type=int, default=10000, help="MaBoSS sample_count")
    ap.add_argument("--mpbn-sample-count", type=int, default=1000)
    ap.add_argument("--max-time", type=int, default=50)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--plots", action="store_true",
                    help="save per-experiment trajectory PNGs for the folded cells")
    ap.add_argument("--headline-only", action="store_true",
                    help="only the connected/folded cell — the ranking basis. "
                         "Skips the full-network cells whose MPBN is intractable on big models.")
    ap.add_argument("--engines", default="maboss,mpbn",
                    help="comma list of engines to run (e.g. 'maboss' to skip MPBN).")
    args = ap.parse_args()

    md = args.model_dir.rstrip("/")
    V = os.path.join(md, "validation")
    full = os.path.join(md, "solution.bnet")
    conn = os.path.join(md, "solution_connected.bnet")
    tmp = os.path.join(V, "_folded")
    os.makedirs(tmp, exist_ok=True)
    log = open(os.path.join(V, "matrix.log"), "w")
    sc, msc, mt, th = args.sample_count, args.mpbn_sample_count, args.max_time, args.threads

    full_f = os.path.join(tmp, "full_folded.bnet"); fold(full, full_f, args.validation)
    conn_f = os.path.join(tmp, "conn_folded.bnet"); fold(conn, conn_f, args.validation)
    log.write(f"nodes: full={nodes(full)} full_folded={nodes(full_f)} "
              f"connected={nodes(conn)} connected_folded={nodes(conn_f)}\n"); log.flush()

    # (bnet, engine, outdir, sample_count, plots, is_headline). connected/folded
    # MaBoSS is the headline basis -> first. Filtered by --engines / --headline-only.
    plan = [
        (conn_f, "maboss", f"{V}/connected/folded",   sc,  args.plots, True),
        (conn_f, "mpbn",   f"{V}/connected/folded",   msc, args.plots, True),
        (full_f, "maboss", f"{V}/full/folded",        sc,  args.plots, False),
        (full_f, "mpbn",   f"{V}/full/folded",        msc, args.plots, False),
        (conn,   "maboss", f"{V}/connected/unfolded", sc,  False,      False),
        (conn,   "mpbn",   f"{V}/connected/unfolded", msc, False,      False),
        (full,   "mpbn",   f"{V}/full/unfolded",      msc, False,      False),
    ]
    engines = {e.strip() for e in args.engines.split(",") if e.strip()}
    for bnet, eng, outdir, scount, plots, is_head in plan:
        if eng not in engines:
            continue
        if args.headline_only and not is_head:
            continue
        validate(bnet, args.validation, eng, outdir, scount, mt, th, log, plots)

    log.close()
    print(f"DONE {md}", flush=True)


if __name__ == "__main__":
    main()

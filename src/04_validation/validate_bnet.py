#!/usr/bin/env python
"""validate_bnet.py — Validate a .bnet solution against perturbation experiments.

Batch version of the validation pattern in podocyte_validation.ipynb. It uses the
SAME verification as the notebook (frequentist, trajectory-based):

  For each experiment, simulate `sample_count` trajectories of the perturbed network
  with NORDic's MPBN_SIM.generate_trajectories, obtain the probability table `probs`
  over reached terminal phenotypes, build the expected joint column
  col = "{G1=1,G2=1,...}" (only readouts expected ON; "<nil>" if all OFF), and:

      LENIENT PASS  iff  the most probable terminal phenotype == col
      STRICT  PASS  iff  LENIENT and that dominant probability >= 0.5 - leeway
                         (leeway = STRICT_PROB_LEEWAY, default 0.02 => >= 0.48)

  i.e. the model's predicted (most likely) outcome must be the joint phenotype where
  ALL readouts hold simultaneously (expected-OFF readouts are enforced implicitly,
  since a column lists every requested readout that is ON). This is a joint,
  all-at-once test — not a per-gene any-attractor one. LENIENT only requires the
  expected column to win; STRICT additionally requires it to be a majority outcome.

Includes two permutation null models (--null N):
  Null 1 (function shuffle): randomly reassign Boolean functions among genes,
    preserving the function pool. Tests "does the specific gene->logic assignment
    matter?"
  Null 2 (readout shuffle): within each experiment, permute expected 0/1 values
    among readout genes. Tests "is the gene-specific prediction meaningful?"
Both are seeded (--seed). NOTE: each null permutation re-runs the full trajectory
simulation, so combine large --null with a small --sample-count.

Usage:
    python validate_bnet.py \
        --bnet solution.bnet \
        --validation Pert_genes_val.tsv \
        --plot-dir results/plots \
        -v

    # With permutation null (use a small sample_count to keep it tractable):
    python validate_bnet.py \
        --bnet solution.bnet \
        --validation Pert_genes_val.tsv \
        --null 1000 --sample-count 200 --seed 42 \
        --output results.tsv
"""

import matplotlib
matplotlib.use("Agg")

import argparse
import ast
import json
import os
import shutil
import tempfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from multiprocessing import cpu_count

import NORDic.UTILS.utils_sim as utils_sim
from mpbn.simulation import (
    constant_unitary_depth, constant_maximum_depth,
    MPBNSim, MPSimMemory, step, uniform_rates,
)
from random import seed as rseed
from numpy.random import seed as npseed, choice


# Strict-PASS leeway: the dominant phenotype must be the expected one (lenient) AND
# its probability must clear 0.5 minus this tolerance. 0.02 => prob_dominant >= 0.48
# counts as a strict PASS, so a near-majority just under 0.5 is not penalised.
STRICT_PROB_LEEWAY = 0.02


# ---------------------------------------------------------------------------
# Fixed MPBN trajectory simulation (local reimplementation; NORDic untouched)
# ---------------------------------------------------------------------------
# NORDic's MPBN_SIM.generate_trajectories (utils_sim.py) builds the intermediate
# DataFrame with `index=range(nsims*max_time)`, assuming every trajectory yields
# exactly max_time rows. But its trajectory loop is variable-length: a *converged*
# trajectory is padded to max_time rows, while a *non-converged* one overshoots by
# 2 (off-by-two in `while k<=max_time`). Any network whose trajectories don't all
# converge within max_time then raises
#   ValueError: Length of values (N) does not match length of index (nsims*max_time)
# which is why the notebook's validation never ran on our (large) networks.
#
# We reimplement it here using the SAME mpbn primitives NORDic imports, producing
# exactly `max_time` states per trajectory (step 0 = initial; convergence pads the
# remainder with the fixed state). Semantics, column naming, the terminal `prob`
# table, and the notebook-style trajectory plot are preserved bit-for-bit; only the
# length bug is fixed. This patches behaviour from OUR code, not NORDic source.
def mpbn_trajectories(nee, params=None, outputs=None, show_plot=True):
    """Drop-in replacement for nee.generate_trajectories(params, outputs, show_plot).

    `nee` is an already-`update_network`-ed utils_sim.MPBN_SIM instance, so we read
    nee.network / nee.initial / nee.all_mutants / nee.gene_list / nee.seednb.
    Returns the terminal-state probability table (index=["prob"], columns "{G=1,...}").
    """
    params = dict(params or {})
    outputs = list(outputs or [])
    rseed(nee.seednb)
    npseed(nee.seednb)

    nsims = int(params.get("sample_count", 1000))
    max_time = int(params.get("max_time", 1000))
    depth_fn = params.get("depth", constant_maximum_depth)
    rates_fn = params.get("W", uniform_rates)

    pool = nee.gene_list if len(outputs) == 0 else outputs
    noutputs = [g for g in pool if g not in nee.all_mutants]

    def name_state(s):
        on = sorted([g for g in noutputs if s.get(g, 0) == 1])
        return " -- ".join(on) if on else "<nil>"

    seeds = choice(range(int(max(1e4, nsims))), size=nsims).tolist()

    def one_trajectory(snb):
        rseed(snb)
        npseed(snb)
        netsim = MPBNSim(nee.network)
        depth = depth_fn(netsim)
        W = rates_fn(netsim)
        n = len(netsim)
        x = nee.initial.copy()
        mem = MPSimMemory(n, n)
        states = [name_state(x)]          # step 0 (initial)
        converged = False
        for _k in range(1, max_time):     # exactly max_time states total (0..max_time-1)
            if converged:
                states.append(states[-1])
                continue
            moved = step(netsim, mem, x, depth, W)
            states.append(name_state(x))
            if not moved:                 # reached a fixed point -> pad remainder
                converged = True
        return states

    rows = []
    for s in seeds:
        for step_i, st in enumerate(one_trajectory(int(s))):
            rows.append((step_i, st))
    traj_df = pd.DataFrame(rows, columns=["step", "state"])
    probs = pd.pivot_table(
        traj_df, index="step", columns="state", aggfunc="size", fill_value=0
    ) / nsims

    if show_plot:
        plt.figure(figsize=(8, 5))
        plt.xlim((-max_time // 20, max_time + max_time // 20))
        plt.ylim((-0.1, 1.1))
        for c in probs.columns:
            plt.plot(range(len(probs.index)), list(probs[c]), label=c)
        plt.xlabel("")
        plt.ylabel("")
        plt.legend(loc="center left", bbox_to_anchor=(1, 0.5))

    # Terminal-state distribution at the last simulated step, named "{G=1,...}".
    last = probs.loc[probs.index.max()]
    table = pd.DataFrame(
        [list(last)], index=["prob"],
        columns=[
            "{" + ",".join([g + "=1" for g in c.split(" -- ")]) + "}"
            if c != "<nil>" else c
            for c in probs.columns
        ],
    )
    table = table[[c for c in table.columns if float(table.loc["prob"][c]) != 0]]
    return table


# ---------------------------------------------------------------------------
# In-process MaBoSS trajectory simulation (cmaboss; NORDic untouched)
# ---------------------------------------------------------------------------
# NORDic's MABOSS_SIM uses maboss.Ensemble, which shells out to the standalone
# `MaBoSS_<N>n` CLI executables — not installed in this uv environment (they ship
# via conda/colomoto). The compiled in-process engine *is* available as the
# `cmaboss`/`cmaboss_512n`/`cmaboss_1024n` Python extensions, which maboss reaches
# via Simulation.run(cmaboss=True). The only CLI dependency left is
# Simulation.check() (called in __init__ to validate against the binary); we no-op
# it at runtime from OUR code (NORDic and maboss sources untouched).
#
# Returns the SAME terminal-state `prob` table format as mpbn_trajectories, so the
# joint-phenotype PASS/FAIL test and plotting downstream are engine-agnostic. Runs
# in a private tempdir because loadBNet writes scratch .bnd/.cfg into the CWD — the
# same shared-CWD hazard we hit (and fixed) for inference.
_MABOSS_PATCHED = False


def _patch_maboss_check():
    global _MABOSS_PATCHED
    if not _MABOSS_PATCHED:
        import maboss.simulation as _msim
        _msim.Simulation.check = lambda self, command=None: []
        _MABOSS_PATCHED = True


def maboss_trajectories(bnet_path, mutation, outputs, params=None, seednb=0,
                        show_plot=True):
    """In-process MaBoSS (cmaboss) trajectory sim on a (folded) <=1024-node .bnet.

    bnet_path : str   path to the network to simulate (must be the folded network)
    mutation  : dict  {gene: 0/1} permanent perturbation (forced ON/OFF)
    outputs   : list  readout genes to observe
    Returns the terminal-state probability table (index=["prob"], "{G=1,...}" cols).
    """
    import maboss
    _patch_maboss_check()
    params = dict(params or {})
    bnet_path = os.path.abspath(bnet_path)
    sample_count = int(params.get("sample_count", 10000))
    max_time = int(params.get("max_time", 50))
    time_tick = params.get("time_tick", 1)
    thread_count = int(params.get("thread_count", 1))

    prev_cwd = os.getcwd()
    scratch = tempfile.mkdtemp(prefix="maboss_")
    try:
        os.chdir(scratch)
        sim = maboss.loadBNet(bnet_path)
        nodes = list(sim.network)
        mut_present = {g: int(v) for g, v in mutation.items() if g in nodes}
        # Free initial state (0.5/0.5) for every node; perturbation enters as a
        # permanent ON/OFF mutation (matches NORDic MABOSS_SIM semantics).
        for n in nodes:
            sim.network.set_istate(n, {0: 0.5, 1: 0.5})
        for g, v in mut_present.items():
            sim.mutate(g, "ON" if v == 1 else "OFF")
        out_nodes = [g for g in outputs if (g in nodes and g not in mut_present)]
        if out_nodes:
            sim.network.set_output(out_nodes)
        sim.update_parameters(
            sample_count=sample_count, max_time=max_time, time_tick=time_tick,
            thread_count=thread_count, use_physrandgen=0,
            seed_pseudorandom=seednb,
        )
        res = sim.run(cmaboss=True)
        if show_plot:
            res.plot_trajectory()
        table = res.get_last_states_probtraj()
        table.columns = [
            "{" + ",".join([cc + "=1" for cc in sorted(c.split(" -- "))]) + "}"
            if c != "<nil>" else c
            for c in table.columns
        ]
        table.index = ["prob"]
        table = table[[c for c in table.columns if float(table.loc["prob"][c]) != 0]]
        return table
    finally:
        os.chdir(prev_cwd)
        shutil.rmtree(scratch, ignore_errors=True)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(
        description="Validate a .bnet Boolean network against perturbation experiments."
    )
    p.add_argument("--bnet", required=True, help="Path to the .bnet solution file")
    p.add_argument("--engine", choices=["mpbn", "maboss"], default="mpbn",
                   help="Simulator: 'mpbn' (most-permissive, no node limit, full "
                        "network) or 'maboss' (stochastic, in-process cmaboss, needs "
                        "a constant-folded <=1024-node .bnet). Default: mpbn.")
    p.add_argument("--validation", required=True, help="Path to Pert_genes_val.tsv")
    p.add_argument("--plot-dir", default=None, help="Directory to save per-experiment PNGs")
    p.add_argument("--output", "-o", default=None, help="Output TSV for results table")
    p.add_argument("--summary-json", default=None,
                   help="Write a structured run summary (counts/accuracy) to this JSON")
    p.add_argument("--sample-count", type=int, default=10000, metavar="N",
                   help="Number of trajectories simulated per experiment (default: 10000)")
    p.add_argument("--max-time", type=int, default=50, metavar="T",
                   help="Trajectory length (default: 50)")
    p.add_argument("--exact-mp", action="store_true",
                   help="Use full most-permissive depth (constant_maximum_depth). "
                        "Exact but may hang on large networks. Default: unitary depth.")
    p.add_argument("--null", type=int, default=0, metavar="N",
                   help="Run N permutations of each null model (0 = skip)")
    p.add_argument("--seed", type=int, default=123456, help="Random seed (default: 123456)")
    p.add_argument("--threads", type=int, default=0,
                   help="Simulation threads (MaBoSS thread_count). 0 = auto "
                        "(cpu_count-2). Set to the condor request_cpus to avoid "
                        "oversubscription.")
    p.add_argument("-v", "--verbose", action="store_true", help="Verbose output")
    return p.parse_args()


# ---------------------------------------------------------------------------
# I/O helpers
# ---------------------------------------------------------------------------

def load_network_genes(bnet_path):
    """Read .bnet file, return dict {gene: rule_string}."""
    with open(bnet_path, "r") as f:
        lines = f.read().strip().split("\n")
    grfs = {}
    for line in lines:
        if not line.strip():
            continue
        gene, rule = line.split(", ", 1)
        grfs[gene] = rule
    return grfs


def parse_validation(tsv_path):
    """Parse the validation TSV into a list of experiment dicts.

    Each dict has keys: index, perturbation, readouts, skipped_nan, model, reference.
    NaN readout values are filtered out.
    """
    df = pd.read_csv(tsv_path, sep="\t")
    experiments = []
    for idx, row in df.iterrows():
        pert = ast.literal_eval(row["Perturbed"])
        raw_readouts = ast.literal_eval(row["Readouts"])

        # Filter out NaN readouts
        readouts = {}
        skipped_nan = []
        for g, v in raw_readouts.items():
            if str(v) == "NaN":
                skipped_nan.append(g)
            else:
                readouts[g] = int(v)

        experiments.append({
            "index": idx,
            "perturbation": {g: int(v) for g, v in pert.items()},
            "readouts": readouts,
            "skipped_nan": skipped_nan,
            "model": row.get("Model", ""),
            "reference": row.get("Reference", ""),
        })
    return experiments


# ---------------------------------------------------------------------------
# Core validation — frequentist trajectory test (mirrors the notebook)
# ---------------------------------------------------------------------------

def test_mutation(network_fname, grfs, initial, mutation, outputs_di,
                  seednb, njobs, params, engine="mpbn", plot_path=None):
    """Validate one perturbation experiment exactly like podocyte_validation.ipynb.

    Simulate the perturbed network. LENIENT PASS iff the most probable terminal
    phenotype is the expected joint readout column; STRICT PASS additionally
    requires that dominant probability >= 0.5 - STRICT_PROB_LEEWAY (default >= 0.48).

    Parameters
    ----------
    network_fname : str    Path to .bnet file
    grfs : dict            {gene: rule} from the .bnet
    initial : DataFrame    All-NaN initial state (free) indexed by gene
    mutation : dict        {gene: 0 or 1} perturbation (permanent)
    outputs_di : dict      {gene: 0 or 1} expected readouts (NaN already filtered)
    seednb : int           Random seed
    njobs : int            Number of parallel jobs
    params : dict          generate_trajectories params (sample_count, max_time, depth)

    Returns
    -------
    dict with keys: passed, status, expected_col, reached_col, probs,
                    per_gene_results, n_correct, n_total, missing_pert, missing_out
    """
    # Batch-friendly skip handling (the notebook asserts; here we skip instead).
    missing_pert = [g for g in mutation if g not in grfs]
    missing_out = [g for g in outputs_di if g not in grfs]
    valid_outputs = {g: v for g, v in outputs_di.items() if g in grfs}

    base = {
        "missing_pert": missing_pert, "missing_out": missing_out,
        "per_gene_results": [], "probs": None,
        "expected_col": None, "reached_col": None,
        "n_correct": 0, "n_total": 0,
    }
    if missing_pert:
        return {**base, "passed": None, "status": "SKIP_MISSING_PERT"}
    if not valid_outputs:
        return {**base, "passed": None, "status": "SKIP_NO_OUTPUTS"}

    # --- Frequentist trajectory simulation -------------------------------------
    # Both engines return the same terminal-state `prob` table and, when
    # show_plot=True, draw the notebook-style trajectory graph (phenotype-state
    # probability over simulation steps) as the current figure, captured & saved
    # below.
    if engine == "maboss":
        # MaBoSS requires a folded (<=1024-node) network; perturbation/readout
        # genes must have been protected during folding (see constant_fold.py).
        probs = maboss_trajectories(
            network_fname, mutation=mutation,
            outputs=[g for g in valid_outputs], params=params, seednb=seednb,
            show_plot=(plot_path is not None))
    else:
        # MPBN most-permissive on the full network (no node limit). Setup is
        # identical to the notebook (perturbation as permanent mutation).
        nee = utils_sim.MPBN_SIM(seednb, njobs)
        initial_mut = initial.copy()
        if len(mutation) > 0:
            initial_mut = initial_mut.T
            for g in mutation:
                if g in initial_mut.columns:
                    initial_mut[g] = mutation[g]
            initial_mut = initial_mut.T
        nee.update_network(network_fname, initial_mut,
                           mutation_permanent=mutation, verbose=False)
        probs = mpbn_trajectories(
            nee, params=params, outputs=[g for g in valid_outputs],
            show_plot=(plot_path is not None))

    # Underscore readout names to match generate_trajectories column naming.
    valid_u = {"_".join(g.split("-")): v for g, v in valid_outputs.items()}

    # Expected joint-phenotype column (only readouts expected ON; <nil> if all OFF).
    on_genes = sorted([g for g in valid_u if valid_u[g] > 0])
    expected_col = "{" + ",".join([g + "=1" for g in on_genes]) + "}"
    if all(valid_u[g] == 0 for g in valid_u):
        expected_col = "<nil>"

    cols = list(probs.columns)
    # `reached` = expected phenotype appears at any frequency > 0. Kept only for the
    # per-gene diagnostic and P(expected) report below — it is NOT the pass criterion.
    reached = expected_col in cols
    prob_expected = float(probs.loc["prob", expected_col]) if reached else 0.0

    # Dominant (most probable) terminal phenotype — the model's predicted outcome.
    if cols:
        dominant_col = max(cols, key=lambda c: float(probs.loc["prob", c]))
        prob_dominant = float(probs.loc["prob", dominant_col])
    else:
        dominant_col, prob_dominant = "<nil>", 0.0

    # LENIENT: the most probable terminal phenotype matches the expected readout,
    # regardless of how large that probability is (it just has to win).
    passed = (dominant_col == expected_col)
    # STRICT: same match, but the dominant probability must clear 0.5 (a majority,
    # not merely the largest minority among many split outcomes) — with a small
    # leeway so a near-majority just under 0.5 still passes (>= 0.48 by default).
    passed_strict = passed and prob_dominant >= 0.5 - STRICT_PROB_LEEWAY

    # Representative reached phenotype (most ON genes) — used for the failure diagnostic.
    reached_col = cols[int(np.argmax([len(c) for c in cols]))] if cols else "<nil>"

    # Per-gene info: frequentist P(ON) across trajectories + notebook-style correctness.
    per_gene_results = []
    n_correct = 0
    for g, v in valid_u.items():
        prob_on = float(sum(probs.loc["prob", c] for c in cols if (g + "=1") in c))
        if reached:
            match = True  # joint phenotype reached => every readout is satisfied
        else:
            on_in_reached = (g + "=1") in reached_col
            match = not (((not on_in_reached) and v == 1) or (on_in_reached and v == 0))
        n_correct += int(match)
        per_gene_results.append({
            "gene": g, "expected": v, "prob_on": round(prob_on, 4),
            "match": match, "status": "PASS" if match else "FAIL",
        })

    # Save the notebook-style trajectory graph drawn by generate_trajectories.
    if plot_path is not None:
        fig = plt.gcf()
        if fig.axes:
            ax = fig.axes[0]
            pert_str = ", ".join(
                f"{g} {'OE' if mv == 1 else 'KD'}" for g, mv in mutation.items())
            ax.set_title(
                f"{pert_str}   [lenient {'PASS' if passed else 'FAIL'} | "
                f"strict {'PASS' if passed_strict else 'FAIL'}]   "
                f"expected {expected_col}  P(exp)={prob_expected:.2f} "
                f"(dominant {dominant_col} P={prob_dominant:.2f})")
            ax.set_xlabel("Simulation step")
            ax.set_ylabel("Reached-phenotype probability")
        fig.savefig(plot_path, dpi=150, bbox_inches="tight")
        plt.close(fig)

    return {
        "passed": passed,
        "passed_strict": passed_strict,
        "status": "PASS" if passed else "FAIL",
        "status_strict": "PASS" if passed_strict else "FAIL",
        "expected_col": expected_col,
        "reached_col": reached_col,
        "prob_expected": prob_expected,
        "dominant_col": dominant_col,
        "prob_dominant": prob_dominant,
        "probs": probs,
        "per_gene_results": per_gene_results,
        "n_correct": n_correct,
        "n_total": len(valid_u),
        "missing_pert": missing_pert,
        "missing_out": missing_out,
    }


# ---------------------------------------------------------------------------
# Batch scoring (used by null models)
# ---------------------------------------------------------------------------

def score_network(bnet_path, grfs, experiments, seed, njobs, params,
                  engine="mpbn"):
    """Score a network against all experiments. Returns experiment-level (joint)
    and gene-level accuracy over the scorable experiments."""
    initial = pd.DataFrame([], index=list(grfs.keys()), columns=["initial"])
    exp_correct = exp_strict = exp_total = gene_correct = gene_total = 0
    per_exp = []

    for exp in experiments:
        result = test_mutation(
            network_fname=bnet_path, grfs=grfs, initial=initial,
            mutation=exp["perturbation"], outputs_di=exp["readouts"],
            seednb=seed, njobs=njobs, params=params, engine=engine,
        )
        per_exp.append(result)
        if result["passed"] is not None:
            exp_total += 1
            exp_correct += int(result["passed"])
            exp_strict += int(result["passed_strict"])
            gene_correct += result["n_correct"]
            gene_total += result["n_total"]

    return {
        "exp_correct": exp_correct,
        "exp_strict": exp_strict,
        "exp_total": exp_total,
        "gene_correct": gene_correct,
        "gene_total": gene_total,
        "exp_accuracy": exp_correct / exp_total if exp_total > 0 else 0.0,
        "exp_accuracy_strict": exp_strict / exp_total if exp_total > 0 else 0.0,
        "gene_accuracy": gene_correct / gene_total if gene_total > 0 else 0.0,
        "per_exp_results": per_exp,
    }


def write_bnet(grfs, path):
    """Write a {gene: rule} dict to a .bnet file."""
    with open(path, "w") as f:
        for gene, rule in grfs.items():
            f.write(f"{gene}, {rule}\n")


def make_shuffled_functions(grfs, rng):
    """Shuffle gene->rule mapping: randomly reassign Boolean functions among
    genes, preserving the set of functions. Returns new {gene: rule} dict."""
    genes = list(grfs.keys())
    rules = list(grfs.values())
    rng.shuffle(rules)
    return dict(zip(genes, rules))


def make_shuffled_readouts(experiments, rng):
    """Within each experiment, permute expected 0/1 values among readout
    genes. Preserves the number of 0s and 1s per experiment."""
    shuffled = []
    for exp in experiments:
        new_exp = {k: v for k, v in exp.items() if k != "readouts"}
        genes = list(exp["readouts"].keys())
        values = list(exp["readouts"].values())
        rng.shuffle(values)
        new_exp["readouts"] = dict(zip(genes, values))
        shuffled.append(new_exp)
    return shuffled


def run_null_analysis(bnet_path, grfs, experiments, n_perms, seed, njobs, params,
                      engine="mpbn", verbose=False):
    """Run both null models. Returns dict with observed + null distributions."""
    observed = score_network(bnet_path, grfs, experiments, seed, njobs, params,
                             engine=engine)

    null_func_exp = []
    null_func_gene = []
    null_read_exp = []
    null_read_gene = []

    for i in range(n_perms):
        if verbose and (i + 1) % 50 == 0:
            print(f"  Permutation {i + 1}/{n_perms} ...")

        # Null 1: function shuffle
        rng1 = np.random.default_rng(seed + i + 1)
        shuffled_grfs = make_shuffled_functions(grfs, rng1)
        with tempfile.NamedTemporaryFile(
            mode="w", suffix=".bnet", delete=False
        ) as tmp:
            tmp_path = tmp.name
            for gene, rule in shuffled_grfs.items():
                tmp.write(f"{gene}, {rule}\n")
        try:
            res1 = score_network(
                tmp_path, shuffled_grfs, experiments, seed, njobs, params,
                engine=engine,
            )
            # Calibrate the STRICT metric (the defensible headline). exp = strict.
            null_func_exp.append(res1["exp_accuracy_strict"])
            null_func_gene.append(res1["gene_accuracy"])
        finally:
            os.unlink(tmp_path)

        # Null 2: readout shuffle
        rng2 = np.random.default_rng(seed + n_perms + i + 1)
        shuffled_exps = make_shuffled_readouts(experiments, rng2)
        res2 = score_network(bnet_path, grfs, shuffled_exps, seed, njobs, params,
                             engine=engine)
        null_read_exp.append(res2["exp_accuracy_strict"])
        null_read_gene.append(res2["gene_accuracy"])

    null_func_exp = np.array(null_func_exp)
    null_func_gene = np.array(null_func_gene)
    null_read_exp = np.array(null_read_exp)
    null_read_gene = np.array(null_read_gene)

    def _stats(observed_val, null_dist):
        mu = null_dist.mean()
        sd = null_dist.std(ddof=1) if len(null_dist) > 1 else 0.0
        z = (observed_val - mu) / sd if sd > 0 else float("inf")
        p = (np.sum(null_dist >= observed_val) + 1) / (len(null_dist) + 1)
        return {"mean": mu, "std": sd, "z": z, "p_empirical": p}

    return {
        "observed": observed,
        "n_perms": n_perms,
        "seed": seed,
        "function_shuffle": {
            "exp": _stats(observed["exp_accuracy_strict"], null_func_exp),
            "gene": _stats(observed["gene_accuracy"], null_func_gene),
            "exp_dist": null_func_exp,
            "gene_dist": null_func_gene,
        },
        "readout_shuffle": {
            "exp": _stats(observed["exp_accuracy_strict"], null_read_exp),
            "gene": _stats(observed["gene_accuracy"], null_read_gene),
            "exp_dist": null_read_exp,
            "gene_dist": null_read_gene,
        },
    }


def plot_null_distributions(null_results, plot_dir):
    """Plot histograms of null distributions with observed value marked."""
    obs = null_results["observed"]

    panels = [
        ("function_shuffle", "exp", "Function Shuffle — Strict Experiment Accuracy",
         obs["exp_accuracy_strict"]),
        ("function_shuffle", "gene", "Function Shuffle — Gene Accuracy",
         obs["gene_accuracy"]),
        ("readout_shuffle", "exp", "Readout Shuffle — Strict Experiment Accuracy",
         obs["exp_accuracy_strict"]),
        ("readout_shuffle", "gene", "Readout Shuffle — Gene Accuracy",
         obs["gene_accuracy"]),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12, 8))
    for ax, (null_type, level, title, obs_val) in zip(axes.flat, panels):
        dist = null_results[null_type][f"{level}_dist"]
        stats = null_results[null_type][level]

        ax.hist(dist, bins=30, color="steelblue", alpha=0.7, edgecolor="white",
                density=True)
        ax.axvline(obs_val, color="red", linewidth=2, linestyle="--",
                   label=f"Observed = {obs_val:.3f}")
        ax.set_title(title, fontsize=11)
        ax.set_xlabel("Accuracy")
        ax.set_ylabel("Density")
        ax.legend(loc="upper right", fontsize=9)
        ax.text(0.02, 0.95,
                f"z = {stats['z']:.2f}\np = {stats['p_empirical']:.4f}",
                transform=ax.transAxes, fontsize=10, verticalalignment="top",
                bbox=dict(boxstyle="round", facecolor="wheat", alpha=0.5))

    fig.suptitle(
        f"Permutation Null Models (n={null_results['n_perms']}, "
        f"seed={null_results['seed']})",
        fontsize=13, fontweight="bold",
    )
    plt.tight_layout()
    path = os.path.join(plot_dir, "null_model_distributions.png")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    args = parse_args()
    njobs = args.threads if args.threads and args.threads > 0 else max(1, cpu_count() - 2)

    # Simulation parameters (same frequentist test as the notebook).
    if args.engine == "maboss":
        params = {
            "sample_count": args.sample_count,
            "max_time": args.max_time,
            "time_tick": 1,
            "thread_count": njobs,
        }
    else:
        depth = constant_maximum_depth if args.exact_mp else constant_unitary_depth
        params = {
            "sample_count": args.sample_count,
            "max_time": args.max_time,
            "depth": depth,
        }

    # Load network
    print(f"Loading network from {args.bnet} ...")
    grfs = load_network_genes(args.bnet)
    print(f"  Network has {len(grfs)} genes")
    if args.engine == "maboss":
        if len(grfs) > 1024:
            print(f"  ERROR: MaBoSS supports <=1024 nodes but network has {len(grfs)}. "
                  f"Run constant_fold.py first.")
            raise SystemExit(2)
        print(f"  Engine: maboss (in-process cmaboss) | sample_count="
              f"{args.sample_count}, max_time={args.max_time}")
    else:
        print(f"  Engine: mpbn (most-permissive) | sample_count={args.sample_count}, "
              f"max_time={args.max_time}, "
              f"depth={'maximum (exact MP)' if args.exact_mp else 'unitary'}")

    # Build initial state: all NaN (free; perturbation written in per-experiment)
    initial = pd.DataFrame([], index=list(grfs.keys()), columns=["initial"])

    # Parse validation experiments
    print(f"Loading validation experiments from {args.validation} ...")
    experiments = parse_validation(args.validation)
    print(f"  Found {len(experiments)} experiments\n")

    # Create plot directory
    plot_dir = args.plot_dir
    if plot_dir:
        os.makedirs(plot_dir, exist_ok=True)

    # Run experiments
    results = []
    count_correct = 0
    count_strict = 0
    count_total = 0
    gene_correct = 0
    gene_total = 0

    for exp in experiments:
        idx = exp["index"]
        pert = exp["perturbation"]
        readouts = exp["readouts"]
        pert_str = ", ".join(
            [f"{g}={'OE' if v == 1 else 'KD'}" for g, v in pert.items()]
        )

        if args.verbose:
            print(f"{'─'*60}")
            print(f"Exp {idx:2d}: {pert_str}")
            print(f"  Expected readouts: {readouts}")
            if exp["skipped_nan"]:
                print(f"  Skipped (NaN): {exp['skipped_nan']}")

        plot_path = None
        if plot_dir:
            pert_label = "+".join(
                [f"{g}_{'OE' if v == 1 else 'KD'}" for g, v in pert.items()])
            plot_path = os.path.join(plot_dir, f"exp_{idx:02d}_{pert_label}.png")

        result = test_mutation(
            network_fname=args.bnet, grfs=grfs, initial=initial,
            mutation=pert, outputs_di=readouts,
            seednb=args.seed, njobs=njobs, params=params, engine=args.engine,
            plot_path=plot_path,
        )

        result["exp_index"] = idx
        result["perturbation"] = pert_str
        result["readouts_str"] = str(readouts)
        result["skipped_nan"] = exp["skipped_nan"]
        results.append(result)

        # Track counts (only scorable experiments)
        if result["passed"] is not None:
            count_total += 1
            count_correct += int(result["passed"])
            count_strict += int(result["passed_strict"])
            gene_correct += result["n_correct"]
            gene_total += result["n_total"]

        # Print per-experiment result (lenient status + strict flag + P(expected))
        status = result["status"]
        if status in ("PASS", "FAIL"):
            sflag = "strict-PASS" if result["passed_strict"] else "strict-FAIL"
            pinfo = (f"P(exp)={result['prob_expected']:.2f}, "
                     f"dominant {result['dominant_col']}={result['prob_dominant']:.2f}")
        if status == "PASS":
            print(f"  [PASS|{sflag}] Exp {idx:2d}: {pert_str} -> "
                  f"dominant {result['expected_col']} ({pinfo})")
        elif status == "FAIL":
            failed_genes = [r["gene"] for r in result["per_gene_results"]
                            if not r["match"]]
            print(f"  [FAIL|{sflag}] Exp {idx:2d}: {pert_str} -> expected "
                  f"{result['expected_col']}, reached {result['reached_col']} "
                  f"({pinfo}; errors: {', '.join(failed_genes)})")
        elif status == "SKIP_MISSING_PERT":
            print(f"  [SKIP] Exp {idx:2d}: {pert_str} -> perturbed gene(s) "
                  f"not in network: {result['missing_pert']}")
        elif status == "SKIP_NO_OUTPUTS":
            print(f"  [SKIP] Exp {idx:2d}: {pert_str} -> no valid readout genes")

        if result["missing_out"] and args.verbose:
            print(f"    Missing readout gene(s): {result['missing_out']}")

    # Summary
    print(f"\n{'═'*60}")
    print("SUMMARY")
    print(f"{'═'*60}")
    if count_total > 0:
        print(f"Experiment-level ({args.sample_count}-run simulation):")
        print(f"  LENIENT (expected is dominant phenotype): "
              f"{count_correct}/{count_total} "
              f"({100*count_correct/count_total:.1f}%)")
        print(f"  STRICT  (expected dominant & P >= {0.5 - STRICT_PROB_LEEWAY:.2f}) : "
              f"{count_strict}/{count_total} "
              f"({100*count_strict/count_total:.1f}%)")
        print("\nGene-level (individual readout correctness):")
        print(f"  {gene_correct}/{gene_total} readouts correct "
              f"({100*gene_correct/gene_total:.1f}%)")
    else:
        print("No experiments could be scored.")

    n_skipped = sum(1 for r in results if r["passed"] is None)
    if n_skipped:
        print(f"\nSkipped experiments: {n_skipped}")

    # Collect all missing genes
    all_missing = set()
    for r in results:
        all_missing.update(r.get("missing_pert", []))
        all_missing.update(r.get("missing_out", []))
    if all_missing:
        print(f"Genes not in network: {sorted(all_missing)}")

    # Build results DataFrame
    rows = []
    for r in results:
        scorable = r.get("passed") is not None
        rows.append({
            "Exp": r["exp_index"],
            "Perturbation": r["perturbation"],
            "Readouts": r["readouts_str"],
            "Status": r["status"],
            "Strict_Status": (r.get("status_strict", "") if scorable else ""),
            "Expected_Phenotype": r.get("expected_col") or "",
            "P_expected": (round(r.get("prob_expected", 0.0), 4) if scorable else ""),
            "Dominant_Phenotype": (r.get("dominant_col", "") if scorable else ""),
            "P_dominant": (round(r.get("prob_dominant", 0.0), 4) if scorable else ""),
            "Reached_Phenotype": (
                ((r.get("expected_col") if r.get("passed") else r.get("reached_col")) or "")
                if scorable else ""),
            "Genes_Correct": r.get("n_correct", "") if scorable else "",
            "Genes_Total": r.get("n_total", "") if scorable else "",
            "Failed_Genes": ", ".join(
                [g["gene"] for g in r.get("per_gene_results", [])
                 if not g["match"]]
            ),
            "Missing_Pert": ", ".join(r.get("missing_pert", [])),
            "Missing_Out": ", ".join(r.get("missing_out", [])),
            "Skipped_NaN": ", ".join(r.get("skipped_nan", [])),
        })
    results_df = pd.DataFrame(rows)

    if args.output:
        results_df.to_csv(args.output, sep="\t", index=False)
        print(f"\nResults saved to {args.output}")

    if args.summary_json:
        summary = {
            "engine": args.engine,
            "bnet": os.path.abspath(args.bnet),
            "validation": os.path.abspath(args.validation),
            "n_genes": len(grfs),
            "n_experiments": len(experiments),
            "exp_pass": count_correct,
            "exp_pass_strict": count_strict,
            "exp_total": count_total,
            "exp_accuracy": (count_correct / count_total) if count_total else None,
            "exp_accuracy_strict": (count_strict / count_total) if count_total else None,
            "gene_correct": gene_correct,
            "gene_total": gene_total,
            "gene_accuracy": (gene_correct / gene_total) if gene_total else None,
            "n_skipped": int(sum(1 for r in results if r["passed"] is None)),
            "sample_count": args.sample_count,
            "max_time": args.max_time,
            "seed": args.seed,
            "genes_not_in_network": sorted(all_missing),
        }
        with open(args.summary_json, "w") as f:
            json.dump(summary, f, indent=2)
        print(f"Summary JSON saved to {args.summary_json}")

    if plot_dir:
        print(f"Plots saved to {plot_dir}/")

    # -----------------------------------------------------------------------
    # Permutation null models
    # -----------------------------------------------------------------------
    if args.null > 0:
        print(f"\n{'═'*60}")
        print(f"PERMUTATION NULL MODELS (n={args.null}, seed={args.seed})")
        print(f"{'═'*60}")
        print(f"  (each permutation re-runs the full {args.sample_count}-trajectory "
              f"simulation; lower --sample-count if this is slow)")

        null_results = run_null_analysis(
            bnet_path=args.bnet, grfs=grfs, experiments=experiments,
            n_perms=args.null, seed=args.seed, njobs=njobs, params=params,
            engine=args.engine, verbose=args.verbose,
        )

        obs = null_results["observed"]

        print("\nObserved (null calibrates the STRICT exp metric):")
        print(f"  Strict experiment accuracy: {obs['exp_accuracy_strict']:.3f} "
              f"({obs['exp_strict']}/{obs['exp_total']})")
        print(f"  Gene accuracy:             {obs['gene_accuracy']:.3f} "
              f"({obs['gene_correct']}/{obs['gene_total']})")

        for null_name, label in [("function_shuffle", "Null 1 (function shuffle)"),
                                 ("readout_shuffle", "Null 2 (readout shuffle)")]:
            ns = null_results[null_name]
            print(f"\n{label}:")
            for level in ["exp", "gene"]:
                s = ns[level]
                level_label = "Strict exp" if level == "exp" else "Gene      "
                print(f"  {level_label}: null mean={s['mean']:.3f} "
                      f"± {s['std']:.3f}, z={s['z']:.2f}, "
                      f"p={s['p_empirical']:.4f}")

        if plot_dir:
            null_plot = plot_null_distributions(null_results, plot_dir)
            print(f"\nNull distribution plots: {null_plot}")

        # Save null summary alongside main results
        if args.output:
            null_out = args.output.replace(".tsv", "_null_summary.tsv")
            null_rows = []
            for null_name in ["function_shuffle", "readout_shuffle"]:
                ns = null_results[null_name]
                for level in ["exp", "gene"]:
                    s = ns[level]
                    obs_val = (obs["exp_accuracy_strict"] if level == "exp"
                               else obs["gene_accuracy"])
                    null_rows.append({
                        "null_model": null_name,
                        "level": level,
                        "observed": obs_val,
                        "null_mean": s["mean"],
                        "null_std": s["std"],
                        "z_score": s["z"],
                        "p_empirical": s["p_empirical"],
                        "n_perms": null_results["n_perms"],
                        "seed": null_results["seed"],
                    })
            pd.DataFrame(null_rows).to_csv(null_out, sep="\t", index=False)
            print(f"Null summary saved to {null_out}")

            # Save full null distributions for reproducibility
            null_dist_out = args.output.replace(".tsv", "_null_distributions.tsv")
            dist_rows = []
            for null_name in ["function_shuffle", "readout_shuffle"]:
                ns = null_results[null_name]
                for i in range(null_results["n_perms"]):
                    dist_rows.append({
                        "null_model": null_name,
                        "perm_index": i,
                        "seed_used": (args.seed + i + 1 if null_name == "function_shuffle"
                                      else args.seed + null_results["n_perms"] + i + 1),
                        "exp_accuracy": ns["exp_dist"][i],
                        "gene_accuracy": ns["gene_dist"][i],
                    })
            pd.DataFrame(dist_rows).to_csv(null_dist_out, sep="\t", index=False)
            print(f"Null distributions saved to {null_dist_out}")


if __name__ == "__main__":
    main()

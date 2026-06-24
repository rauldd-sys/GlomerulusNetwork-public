#!/usr/bin/env python
"""
NORDic Network Inference for the Podocyte Model.

Converted from NORDic_inference.ipynb for cluster execution.
Runs the full pipeline: binarize experiments → sanitize gene names →
invoke NORDic network_identification().
"""

# ---------------------------------------------------------------------------
# Imports
# ---------------------------------------------------------------------------

# stdlib
import logging
import os
import shutil
import sys
import tempfile
import time
from contextlib import contextmanager
from multiprocessing import cpu_count
from pathlib import Path
from typing import Dict

from NORDic.NORDic_NI.functions import network_identification  # type: ignore

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import argparse  # noqa: E402
import importlib  # noqa: E402

from glomerulus.sanitize import sanitize_gene_names  # noqa: E402
from glomerulus.patches import patch_bonesis_hyphens  # noqa: E402
from glomerulus.logging_tee import setup_logging_tee as _setup_logging_tee  # noqa: E402
from glomerulus.orchestration import build_experiments_csv  # noqa: E402

# Per-cell-type config: maps --cell to (config module, data subdir, network file,
# counts subdir, output-base name). Default is podocyte (preserves prior behavior).
CELL_CONFIGS = {
    "podocyte": {
        "module": "glomerulus.configs.podocyte",
        "data_sub": "podocyte_data",
        "network": "filtered_network_combatseq_total_0.077.tsv",
        "counts_sub": "normalized_counts",
        "output_base": "New_Filtered_PKN_low",
        "binarize_thresholds": {
            "VASN_KD": 0.0, "LATS2_OE": 0.0, "RARRES1_OE": 0, "GPR124_OE": 0,
        },
    },
    "pec": {
        "module": "glomerulus.configs.pec",
        "data_sub": "pec_data",
        "network": "filtered_network_combatseq_FDR005.tsv",
        "counts_sub": "normalized_counts_split",
        "output_base": "PEC_Filtered_PKN",
        "binarize_thresholds": {"PEC_EGFR_OE": 0.2, "PEC_TGFB1_OE": 0.2},
    },
}

# Selected at runtime in main() via --cell; defaults to podocyte so the module
# import below stays valid for existing callers / tooling.
_DEFAULT_CELL = "podocyte"
_cfg = CELL_CONFIGS[_DEFAULT_CELL]
_mod = importlib.import_module(_cfg["module"])
EXPERIMENTS = _mod.EXPERIMENTS
CELL_LINES = _mod.CELL_LINES
DISEASE_CIDS = _mod.DISEASE_CIDS
TAXON_ID = _mod.TAXON_ID

# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------
logger = logging.getLogger("podocyte_ni")
logger.setLevel(logging.INFO)

if not logger.handlers:
    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(logging.Formatter("[%(asctime)s] %(message)s", "%H:%M:%S"))
    logger.addHandler(handler)
logger.propagate = False


def log_checkpoint(message: str) -> None:
    logger.info(message)


@contextmanager
def logged_step(label: str):
    start = time.time()
    log_checkpoint(f"START: {label}")
    try:
        yield
    except Exception:
        log_checkpoint(f"FAILED: {label} after {time.time() - start:.1f}s")
        raise
    else:
        log_checkpoint(f"FINISH: {label} in {time.time() - start:.1f}s")


# ---------------------------------------------------------------------------
# Constants & Configuration
# ---------------------------------------------------------------------------

# True when submitted via HTCondor (slot env var is always set by the scheduler).
# Controls NJOBS strategy and whether to use a local /tmp scratch dir.
ON_CLUSTER = "_CONDOR_SLOT" in os.environ

# Resolve project root relative to this file so the script works from any location:
#   src/03_network_inference/NORDic_inference.py → parents[2] = repo root
# Override with NORDIC_PROJECT_ROOT if needed (e.g. flat copies outside the repo).
PROJECT_ROOT = Path(
    os.environ.get("NORDIC_PROJECT_ROOT", str(Path(__file__).resolve().parents[2]))
)
OUTPUT_BASE = PROJECT_ROOT / "models" / "New_Filtered_PKN_low"

SEED = 123456
# On the cluster: NJOBS is set via the submit file environment so it matches
# request_cpus exactly (avoids over-subscribing the allocated slot).
# Locally: fall back to all available cores minus two.
NJOBS = int(os.environ.get("NJOBS", max(1, cpu_count() - 2)))
# NORDic argument dicts (credentials injected at runtime in main())
DISGENET_ARGS = {"disease_cids": DISEASE_CIDS}
STRING_ARGS = {"score": 0.5}
EDGE_ARGS = {"tau": 0, "filter": True, "connected": False}
LINCS_ARGS = {
    "cell_lines": CELL_LINES,
    "path_to_genes": None,
    "network_fname": None,
    "thres_iscale": None,
}
# NOTE: bin_thres MUST be nonzero. NORDic discards all dynamical constraints
# when bin_thres==0 (line 564 in NORDic/NORDic_NI/functions.py).
# Since we pre-binarize experiments, this value only affects NORDic's internal
SIG_ARGS = {"bin_thres": 0.0}
BONESIS_ARGS = {"limit": 1, "exact": False, "max_maxclause": 3}
DESIRABILITY = {"DS": 3, "CL": 3, "GT": 1}

FORCE_EXPERIMENTS = False
ACCEPT_NON_RNA = False
PRESERVE_NETWORK_SIGN = True

REQUIRED_LINCS_FILES = [

]

# ---------------------------------------------------------------------------
# Binarization thresholds
# ---------------------------------------------------------------------------

# Per-experiment binarization thresholds (from binary search optimal values).
# Increase -> denser signatures -> more constraints -> harder inference, sparser networks.
# Decrease -> sparser signatures -> fewer constraints -> NORDic solver leeway and denser networks.
BINARIZE = True

# If BINARIZE is False, use this file (output of prebinarize_experiments.py with defaults)
EXPERIMENTS_FILE = str(
    PROJECT_ROOT / "data" / "podocyte_data" / "experiments_combat_normalized_counts_bin0.25.csv"
)

BINARIZATION_THRESHOLDS = {
    "VASN_KD": 0.0,
    "LATS2_OE": 0.0,
    "RARRES1_OE": 0,
    "GPR124_OE": 0,
}

# ---------------------------------------------------------------------------
# Utility Functions
# ---------------------------------------------------------------------------


def setup_logging_tee(output_dir: Path) -> None:
    """Wrapper around utils.logging_tee.setup_logging_tee that forwards this
    module's logger so log_checkpoint() messages are also captured on disk."""
    _setup_logging_tee(output_dir, logger=logger)


def build_output_dir_name(
    string_score: float,
    edge_tau: float,
    edge_filter: bool,
    edge_connected: bool,
    thres_iscale,
    bin_thres: float,
    bonesis_limit: int,
    bonesis_exact: bool,
    bonesis_max_maxclause: int,
    desirability: dict,
    seed: int,
) -> str:
    """Build a descriptive directory name encoding all pipeline parameters."""
    return (
        f"podocyte"
        f"_NewNordic_Filtered_PKN_combatseq_bin0.25"
        f"_STRING{string_score}"
        f"_tau{edge_tau}"
        f"_filt{'T' if edge_filter else 'F'}"
        f"_conn{'T' if edge_connected else 'F'}"
        f"_iscale{thres_iscale}"
        f"_bin{bin_thres}"
        f"_lim{bonesis_limit}"
        f"_exact{'T' if bonesis_exact else 'F'}"
        f"_maxcl{bonesis_max_maxclause}"
        f"_DS{desirability['DS']}_CL{desirability['CL']}_GT{desirability['GT']}"
        f"_seed{seed}"
    )


def validate_inputs(lincs_dir: Path, credentials: Dict[str, str]) -> None:
    """Raise FileNotFoundError early if any required input is missing."""
    if not lincs_dir.exists():
        raise FileNotFoundError(f"LINCS directory not found at {lincs_dir}")

    missing = [f for f in REQUIRED_LINCS_FILES if not (lincs_dir / f).exists()]
    if missing:
        raise FileNotFoundError(f"Missing LINCS files: {missing}")

    for label, path in credentials.items():
        cred_file = Path(path)
        if not cred_file.exists():
            raise FileNotFoundError(f"{label} credentials missing at {cred_file}")
        log_checkpoint(f"{label} credentials loaded from {cred_file}")


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------


def main(cell: str = _DEFAULT_CELL) -> None:
    # ------------------------------------------------------------------
    # 0. Resolve cell-type config (keeps podocyte as default)
    # ------------------------------------------------------------------
    global EXPERIMENTS, CELL_LINES, DISEASE_CIDS, TAXON_ID, OUTPUT_BASE
    global BINARIZATION_THRESHOLDS, DISGENET_ARGS, LINCS_ARGS
    cc = CELL_CONFIGS[cell]
    mod = importlib.import_module(cc["module"])
    EXPERIMENTS = mod.EXPERIMENTS
    CELL_LINES = mod.CELL_LINES
    DISEASE_CIDS = mod.DISEASE_CIDS
    TAXON_ID = mod.TAXON_ID
    OUTPUT_BASE = PROJECT_ROOT / "models" / cc["output_base"]
    BINARIZATION_THRESHOLDS = cc["binarize_thresholds"]
    DISGENET_ARGS = {"disease_cids": DISEASE_CIDS}
    LINCS_ARGS = {
        "cell_lines": CELL_LINES,
        "path_to_genes": None,
        "network_fname": None,
        "thres_iscale": None,
    }

    # ------------------------------------------------------------------
    # 1. Resolve paths
    # ------------------------------------------------------------------
    project_root = PROJECT_ROOT
    file_folder = project_root / "data" / cc["data_sub"]
    file_folder.mkdir(parents=True, exist_ok=True)

    credentials_dir = project_root / "credentials"
    disgenet_cred = str(credentials_dir / "credentials_DISGENET.txt")
    string_cred = str(credentials_dir / "credentials_STRING.txt")
    lincs_cred = str(credentials_dir / "credentials_LINCS.txt")
    lincs_dir = project_root / "data" / "lincs"

    network_fname = file_folder / cc["network"]

    # Inject runtime paths into argument dicts (shallow copies avoid mutating constants)
    disgenet_args = {**DISGENET_ARGS, "credentials": disgenet_cred}
    string_args = {**STRING_ARGS, "credentials": string_cred}
    lincs_args = {
        **LINCS_ARGS,
        "path_to_lincs": f"{lincs_dir}/",
        "credentials": lincs_cred,
    }

    # ------------------------------------------------------------------
    # 2. Validate inputs
    # ------------------------------------------------------------------
    validate_inputs(
        lincs_dir=lincs_dir,
        credentials={
            "DisGeNET": disgenet_cred,
            "STRING": string_cred,
            "LINCS": lincs_cred,
        },
    )

    # ------------------------------------------------------------------
    # 3. Build output directory
    # ------------------------------------------------------------------
    dir_name = build_output_dir_name(
        string_score=string_args["score"],
        edge_tau=EDGE_ARGS["tau"],
        edge_filter=EDGE_ARGS["filter"],
        edge_connected=EDGE_ARGS["connected"],
        thres_iscale=lincs_args["thres_iscale"],
        bin_thres=SIG_ARGS["bin_thres"],
        bonesis_limit=BONESIS_ARGS["limit"],
        bonesis_exact=BONESIS_ARGS["exact"],
        bonesis_max_maxclause=BONESIS_ARGS["max_maxclause"],
        desirability=DESIRABILITY,
        seed=SEED,
    )
    output_dir = OUTPUT_BASE / dir_name
    output_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 4. Set up logging tee
    # ------------------------------------------------------------------
    setup_logging_tee(output_dir)
    log_checkpoint(f"Output directory: {output_dir}")
    log_checkpoint(f"Logging to {output_dir / 'out.log'}")

    # ------------------------------------------------------------------
    # 5. Apply monkeypatches
    # ------------------------------------------------------------------
    patch_bonesis_hyphens()

    # ------------------------------------------------------------------
    # 6. Binarize experiments
    # ------------------------------------------------------------------
    if BINARIZE:
        log_checkpoint("--- BINARIZATION ---")
        counts_dir = file_folder / cc["counts_sub"]
        log_checkpoint(f"Binarization thresholds: {BINARIZATION_THRESHOLDS}")
        experiments_fname = output_dir / "experiments_binarized.csv"
        build_experiments_csv(
            EXPERIMENTS,
            experiments_fname,
            counts_dir=counts_dir,
            bin_threshold=BINARIZATION_THRESHOLDS,
            mode="per_exp",
        )
    else:
        shutil.copyfile(EXPERIMENTS_FILE, output_dir / "experiments.csv")
        experiments_fname = output_dir / "experiments.csv"
        log_checkpoint(f"Using pre-binarized experiments: {experiments_fname}")

    # ------------------------------------------------------------------
    # 7. Sanitize gene names and run network identification
    # ------------------------------------------------------------------
    log_checkpoint("--- DATA IMPORT ---")
    san_network, san_experiments = sanitize_gene_names(
        network_fname, experiments_fname, output_dir
    )
    log_checkpoint("Sanitized gene names (replaced '-' with '_') in input files")
    log_checkpoint(f"Experiments ready at {san_experiments}")

    # On the cluster use /tmp (local disk) so the solver's heavy intermediate I/O
    # doesn't saturate the NFS server.  Results are copied back when done.
    # Locally the output_dir is already on fast local storage, so skip the overhead.
    if ON_CLUSTER:
        run_dir = Path(tempfile.mkdtemp(prefix="nordic_", dir="/tmp"))
        log_checkpoint(f"Cluster mode: using local scratch {run_dir}")
        shutil.copy2(san_network, run_dir / Path(san_network).name)
        shutil.copy2(san_experiments, run_dir / Path(san_experiments).name)
        run_network = str(run_dir / Path(san_network).name)
        run_experiments = str(run_dir / Path(san_experiments).name)
    else:
        run_dir = output_dir
        run_network = san_network
        run_experiments = san_experiments

    try:
        with logged_step("NORDic network_identification"):
            network_identification(
                f"{run_dir}/",
                TAXON_ID,
                path_to_genes=None,
                disgenet_args=disgenet_args,
                string_args=string_args,
                lincs_args=lincs_args,
                edge_args=EDGE_ARGS,
                sig_args=SIG_ARGS,
                bonesis_args=BONESIS_ARGS,
                weights=DESIRABILITY,
                seed=SEED,
                network_fname=run_network,
                experiments_fname=run_experiments,
                njobs=NJOBS,
                force_experiments=FORCE_EXPERIMENTS,
                accept_nonRNA=ACCEPT_NON_RNA,
                preserve_network_sign=PRESERVE_NETWORK_SIGN,
            )

        if ON_CLUSTER:
            log_checkpoint(f"Copying results from scratch to {output_dir}")
            for item in run_dir.iterdir():
                dest = output_dir / item.name
                if item.is_file():
                    shutil.copy2(item, dest)
                elif item.is_dir():
                    shutil.copytree(item, dest, dirs_exist_ok=True)
    finally:
        if ON_CLUSTER:
            shutil.rmtree(run_dir, ignore_errors=True)
            log_checkpoint("Scratch directory cleaned up.")

    log_checkpoint("Network identification complete.")


if __name__ == "__main__":
    _parser = argparse.ArgumentParser(description=__doc__)
    _parser.add_argument("--cell", choices=sorted(CELL_CONFIGS),
                         default=_DEFAULT_CELL)
    _args = _parser.parse_args()
    main(cell=_args.cell)

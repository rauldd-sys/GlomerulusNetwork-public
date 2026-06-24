"""Generate the signfix PKN x binarization sweep configs (Stage 3).

Cross-products, per cell, every PKN (18) with every binarization mode (5), each
config sweeping the 19-value zeta grid (0.01..0.10 step 0.005) on the full
experiment combo only. Emits one launcher JSON per (cell, PKN, binmode) plus a
SWEEP_MATRIX_INDEX.tsv, ready for condor_sweep/launcher.py --generate --submit.

  18 PKN x 5 binmode x 2 cells = 180 configs ; x 19 zeta = 3,420 inference jobs.

Run:
    python src/03_network_inference/build_sweep_matrix.py
"""

from __future__ import annotations

import importlib
import json
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "src"))

GN = "/projects/mending/Raul/GlomerulusNetwork"   # absolute (configs run on condor nodes)
CONFIG_OUT = Path("/users/biocomp/duran/src/condor_sweep/signfix_matrix")

ZETA_GRID = [round(0.01 + 0.005 * i, 3) for i in range(19)]   # 0.01 .. 0.10

CELLS = {
    "pod": {"config": "podocyte", "data": "podocyte_data", "sweep_root": "Sweep_Podocyte",
            "combo": 4},
    "pec": {"config": "pec",      "data": "pec_data",      "sweep_root": "Sweep_PEC",
            "combo": 2},
}

# 18 PKN stems per cell (must match build_all_pkns.py output names pkn_<cell>_<stem>.tsv)
PKN_STEMS = []
for _stem in [
    "raw_spearman_perexp", "combatseq_spearman_perexp",            # A: Spearman (log inert)
    "raw_pearson_perexp", "rawlog2_pearson_perexp",                # B: Pearson +/- log2
    "combatseq_pearson_perexp", "combatseqlog2_pearson_perexp",
    "uqcombat_pearson_pooled", "uqcombat_pearson_perexp",          # C: UQ families
    "uqlog_pearson_pooled",
    "uqcombat_spearman_pooled", "uqcombat_spearman_perexp",        # D: UQ+ComBat Spearman (new)
]:
    PKN_STEMS += [f"{_stem}_FDR005", f"{_stem}_FDR001"]

# 5 binarization modes: (binarize_mode, counts_dir, prebin_dir, prebin_template)
BINMODES = {
    "raw":      ("per_exp",      "raw_counts_split",     None,                  None),
    "combatseq":("per_exp",      "combatseq_counts",     None,                  None),
    "uq":       ("prebinarized", "uq_counts_split",      "uq_binarized",        "experiments_uq_bin{bin}.csv"),
    "uqlog":    ("prebinarized", "uq_log_counts_split",  "uqlog_binarized",     "experiments_uqlog_bin{bin}.csv"),
    "uqcombat": ("prebinarized", "uq_combat_counts_split","uq_combat_binarized","experiments_uq_combat_bin{bin}.csv"),
}


def experiments_for(cfg_name: str) -> dict:
    m = importlib.import_module(f"glomerulus.configs.{cfg_name}")
    raw = getattr(m, "RAW_COUNT_FILES", None)
    out = {}
    for k, v in m.EXPERIMENTS.items():
        f = raw[k] if raw and k in raw else v["file"]
        out[k] = {"file": f, "n_control": len(v["controls"]),
                  "perturbed": v["perturbed"], "perturbation": v["perturbation"],
                  "cell_line": v["cell_line"]}
    return out


def make_config(cell: str, pkn_stem: str, binmode: str, experiments: dict) -> dict:
    info = CELLS[cell]
    data = f"{GN}/data/{info['data']}"
    bmode, counts_sub, prebin_sub, template = BINMODES[binmode]
    sweep_name = f"{cell}_{pkn_stem}_BIN{binmode}"

    fixed = {
        "maxclause": 3, "seed": 123456, "timeout_hours": 10, "max_memory_gb": 32,
        "grounding_timeout_min": 30, "binarize_mode": bmode, "connected": True,
        "bonesis_limit": 100, "bonesis_exact": False, "min_mean_count": 0.0,
    }
    if bmode == "prebinarized":
        fixed["prebin_dir"] = f"{data}/{prebin_sub}"
        fixed["prebin_template"] = template

    return {
        "_doc": f"signfix matrix | cell={cell} | PKN={pkn_stem} | binmode={binmode}",
        "sweep_name": sweep_name,
        "experiments": experiments,
        "sweep_parameters": {
            "string_scores": [0.5],
            "bin_thresholds": ZETA_GRID,
            "combo_sizes": [info["combo"]],
        },
        "fixed_parameters": fixed,
        "condor": {
            "request_cpus": 1, "request_memory_gb": 32,
            "accounting_group": "LongJob.Weekly", "max_concurrent_jobs": 50,
        },
        "paths": {
            "network_file": f"{data}/pkn_sweep/pkn_{cell}_{pkn_stem}.tsv",
            "counts_dir": f"{data}/{counts_sub}",
            "credentials_dir": f"{GN}/credentials",
            "lincs_dir": f"{GN}/data/shared/lincs",
            "output_base": f"/projects/mending/Raul/{info['sweep_root']}/signfix_matrix/{sweep_name}",
        },
        "species": {"taxon_id": 9606, "disease_cids": ["C0017668"]},
    }


def main():
    CONFIG_OUT.mkdir(parents=True, exist_ok=True)
    index = []
    n_missing = 0
    for cell, info in CELLS.items():
        experiments = experiments_for(info["config"])
        for pkn_stem in PKN_STEMS:
            pkn_path = Path(f"{GN}/data/{info['data']}/pkn_sweep/pkn_{cell}_{pkn_stem}.tsv")
            exists = pkn_path.exists()
            n_missing += (not exists)
            for binmode in BINMODES:
                cfg = make_config(cell, pkn_stem, binmode, experiments)
                name = cfg["sweep_name"]
                (CONFIG_OUT / f"{name}.json").write_text(json.dumps(cfg, indent=2))
                index.append((cell, pkn_stem, binmode, name,
                              "OK" if exists else "PKN_MISSING"))

    hdr = "cell\tpkn\tbinmode\tsweep_name\tpkn_status\n"
    (CONFIG_OUT / "SWEEP_MATRIX_INDEX.tsv").write_text(
        hdr + "\n".join("\t".join(r) for r in index) + "\n")
    print(f"Wrote {len(index)} configs -> {CONFIG_OUT}")
    print(f"  zeta grid: {len(ZETA_GRID)} values -> {len(index) * len(ZETA_GRID)} inference jobs")
    print(f"  index: {CONFIG_OUT / 'SWEEP_MATRIX_INDEX.tsv'}")
    if n_missing:
        print(f"  WARNING: {n_missing} PKN file(s) not found yet (run build_all_pkns.py first).")


if __name__ == "__main__":
    main()

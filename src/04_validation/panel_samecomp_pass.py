"""Top models by: FIXED >=80% panel  ∩  same-cluster (pert reaches readout in the
connected net)  ∩  pass.

Combines the ranking-independent fixed panel with the structural-validity filter, then
ranks models by how many panel experiments they pass via a genuine pert->readout path
(same connected component of solution_connected.bnet). Lists which experiments those are.

Run: python panel_samecomp_pass.py [pec|pod]
"""
import os, sys
import pandas as pd
sys.path.insert(0, "/projects/mending/Raul/GlomerulusNetwork/src/04_validation")
import denoise_common_component as D

CELL = sys.argv[1] if len(sys.argv) > 1 else "pec"
PANEL_FRAC = 0.80


def exp_labels(sel):
    """Exp index -> 'PERT' label, from any model's res_maboss."""
    for d in sel.model_dir:
        f = f"{d}/validation/connected/folded/res_maboss.tsv"
        if os.path.exists(f):
            t = pd.read_csv(f, sep="\t")
            return {int(r.Exp): str(r.Perturbation) for r in t.itertuples()}
    return {}


def main():
    sel = pd.read_csv(D.SELS[CELL], sep="\t")
    labels = exp_labels(sel)
    tabs = {}
    for r in sel.itertuples():
        mt = D.model_table(r.model_dir)
        if mt:
            tabs[f"{r.pkn}|{r.binmode}|{r.zeta}"] = mt
    M = len(tabs)
    # fixed >=80% panel (scorable in >= frac of models) — ranking-independent
    scor_count = {}
    for mt in tabs.values():
        for e, v in mt.items():
            if v["scorable"]:
                scor_count[e] = scor_count.get(e, 0) + 1
    panel = sorted(e for e, c in scor_count.items() if c >= PANEL_FRAC * M)
    print(f"### {CELL.upper()}  fixed panel = {len(panel)} experiments scorable in >={int(PANEL_FRAC*100)}% of {M} models")
    print("panel experiments:", ", ".join(f"{e}:{labels.get(e,'?')}" for e in panel), "\n")

    rows = []
    for mid, mt in tabs.items():
        scp = [e for e in panel if mt.get(e, {}).get("samecomp") and mt.get(e, {}).get("passed")]
        sc = [e for e in panel if mt.get(e, {}).get("samecomp")]
        pk, bm, z = mid.split("|")
        rows.append((pk, bm, z, len(scp), len(sc),
                     ";".join(str(labels.get(e, e)) for e in scp)))
    df = pd.DataFrame(rows, columns=["pkn", "binmode", "zeta",
                                     "panel_sameComp_PASS", "panel_sameComp", "which"])
    df = df.sort_values(["panel_sameComp_PASS", "panel_sameComp"], ascending=False)
    print("Top 12 models by  (panel ∩ same-cluster ∩ pass):")
    print(df.head(12).to_string(index=False))
    out = f"{D.SELS[CELL].rsplit('/',1)[0]}/PANEL_SAMECOMP_{CELL}.tsv"
    df.to_csv(out, sep="\t", index=False)
    print(f"\nwrote {out}")


if __name__ == "__main__":
    main()

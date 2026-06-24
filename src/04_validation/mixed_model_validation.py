"""Rank validation models WITHOUT the top-N intersection bias.

Two ranking-INDEPENDENT comparisons of the selected models on the binary lenient
outcome (pass = expected phenotype is the dominant terminal phenotype), MaBoSS/folded:

  (i)  FIXED PANEL — experiments scorable in >= PANEL_FRAC of all models, defined
       independent of any ranking. Rank models by pass-rate on that fixed panel.

  (ii) LOGISTIC MIXED MODEL (GLMM):  pass ~ C(model) + (1|experiment).
       Experiment is a RANDOM effect, so the comparison adjusts for how hard each
       experiment is and inference generalizes to the population of literature
       perturbations instead of conditioning on the sampled/intersected ones —
       which is what removes the selection/compounding bias. Fitted with
       BinomialBayesMixedGLM (variational Bayes); the Gaussian prior also
       regularizes quasi-separation (models that pass all/none of their tests).
       Models ranked by their experiment-adjusted fixed-effect pass log-odds.

Run: python mixed_model_validation.py [pec|pod]
"""
import os, sys
import numpy as np, pandas as pd
from statsmodels.genmod.bayes_mixed_glm import BinomialBayesMixedGLM

CELL = sys.argv[1] if len(sys.argv) > 1 else "pec"
PANEL_FRAC = 0.80
SELS = {"pec": "/projects/mending/Raul/Sweep_PEC/signfix_matrix/SELECTED_pec.tsv",
        "pod": "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix/SELECTED_pod.tsv"}
ORIGIN = {"pec": "/projects/mending/Raul/Sweep_PEC/signfix_matrix",
          "pod": "/projects/mending/Raul/Sweep_Podocyte/signfix_matrix"}


def long_table(cell):
    sel = pd.read_csv(SELS[cell], sep="\t")
    rows = []
    for r in sel.itertuples():
        f = f"{r.model_dir}/validation/connected/folded/res_maboss.tsv"
        if not os.path.exists(f):
            continue
        try:
            t = pd.read_csv(f, sep="\t")
        except Exception:
            continue
        s = t[t.Status.isin(["PASS", "FAIL"])]
        mid = f"{r.pkn}|{r.binmode}|{r.zeta}"
        family = r.pkn.replace("_FDR001", "").replace("_FDR005", "")
        fdr = "FDR001" if r.pkn.endswith("FDR001") else "FDR005"
        for e in s.itertuples():
            rows.append(dict(model=mid, pkn=r.pkn, family=family, fdr=fdr,
                             binmode=r.binmode, zeta=float(r.zeta),
                             experiment=int(e.Exp), passed=int(e.Status == "PASS")))
    return pd.DataFrame(rows)


def fixed_panel(df):
    M = df.model.nunique()
    cov = df.groupby("experiment").model.nunique()
    panel = sorted(cov[cov >= PANEL_FRAC * M].index)
    sub = df[df.experiment.isin(panel)]
    g = (sub.groupby("model").agg(n=("passed", "size"), passes=("passed", "sum")).reset_index())
    g["rate%"] = (100 * g.passes / g.n).round(0)
    g = g.sort_values(["rate%", "passes"], ascending=False)
    g[["pkn", "binmode", "zeta"]] = g.model.str.split("|", expand=True)
    print(f"\n=== (i) FIXED PANEL — experiments scorable in >= {int(PANEL_FRAC*100)}% of {M} models "
          f"=> {len(panel)} experiments (ranking-independent) ===")
    print(g.head(12)[["pkn", "binmode", "zeta", "n", "passes", "rate%"]].to_string(index=False))


def glmm(df):
    d = df.copy()
    d["experiment"] = d.experiment.astype("category")
    d["model"] = d.model.astype("category")
    vc = {"experiment": "0 + C(experiment)"}
    m = BinomialBayesMixedGLM.from_formula("passed ~ C(model)", vc, d)
    r = m.fit_vb()
    fe = pd.Series(np.asarray(r.fe_mean), index=m.exog_names)
    intercept = fe.get("Intercept", 0.0)
    cats = list(d.model.cat.categories)
    logit = {cats[0]: float(intercept)}
    for c in m.exog_names:
        if c.startswith("C(model)[T."):
            logit[c[len("C(model)[T."):-1]] = float(intercept + fe[c])
    res = pd.DataFrame({"logit": pd.Series(logit)})
    res["pass_prob"] = 1 / (1 + np.exp(-res.logit))
    res = res.sort_values("logit", ascending=False)
    sd_exp = float(np.exp(np.asarray(r.vcp_mean)[0]))
    icc = sd_exp ** 2 / (sd_exp ** 2 + np.pi ** 2 / 3)
    print("\n=== (ii) GLMM  pass ~ C(model) + (1|experiment)  [experiment random; VB] ===")
    print(f"  obs={len(d)}  models={d.model.nunique()}  experiments={d.experiment.nunique()}")
    print(f"  experiment random-effect SD(logit)={sd_exp:.2f}  =>  experiment-level ICC={icc:.2f} "
          f"(share of outcome variance due to which experiment, not which model)")
    print("  top 12 models by experiment-adjusted pass log-odds:")
    show = res.head(12).copy()
    show.index = [i.replace("|", " | ") for i in show.index]
    print(show.round(3).to_string())


def main():
    df = long_table(CELL)
    csv = f"{ORIGIN[CELL]}/longtable_{CELL}.csv"
    df.to_csv(csv, index=False)
    print(f"### {CELL.upper()} — ranking-independent comparison "
          f"(obs={len(df)}, models={df.model.nunique()}, experiments={df.experiment.nunique()})")
    print(f"long table -> {csv}")
    fixed_panel(df)
    try:
        glmm(df)
    except Exception as ex:
        import traceback
        print("\nGLMM fit failed:", ex); traceback.print_exc()


if __name__ == "__main__":
    main()

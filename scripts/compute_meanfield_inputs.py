"""Degree pmfs, Zipf fit and degree-distribution fits for both models -> meanfield_inputs_<model>.npz.

Inputs for fig02_meanfield_fitted (B2d), figA1_degree_distributions (B2b) and
figA2_zipf_fit (B2c). Builds the bipartite graph from the COBRA model and counts
degrees. **No FBA**: nothing here calls optimize/slim_optimize/single_reaction_deletion.

Run it with the notebook kernel (conda env M3: cobra 0.29.1, numpy 1.23.3, powerlaw 1.4.4;
anaconda base has no powerlaw):

    /home/rseag/anaconda3/envs/M3/bin/python scripts/compute_meanfield_inputs.py [textbook] [iML1515]

Every piece is percfba code (copied from the notebooks) or copied from:
  B2  (cell 10)  -> percfba.meanfield.degree_pmfs
  B2b (cell 12)  degree sets, fit_degrees, model_ccdf (verbatim below)
  B2c (cell 15)  p0_hat, fit_zipf, zipf_prod_pmf, the n-sensitivity refits
Checks every number against the notebook printouts / saved CSVs and exits 1 on a mismatch.
"""
from __future__ import annotations

import sys
import time
import warnings
from pathlib import Path

import numpy as np
import networkx as nx
import scipy
import cobra
import powerlaw

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from percfba import model as pm, meanfield as mf  # noqa: E402

T0 = time.time()


def log(msg):
    print(f"[{time.time() - T0:8.1f}s] {msg}", flush=True)


# ---------------------------------------------------------------- notebook printouts to check against
EXPECTED = {
    # B0 / B2 printouts, B2c printout (iML) and B2c notes (core, 2-3 decimals)
    "textbook": dict(n_internal=73, n_exchanges=20, mean_sub="1.13", mean_prod="2.25",
                     f_supplied="0.300", k=12, k_all=16,
                     p0="0.083", zipf_n=10, alpha="1.36", alpha_se="0.18"),
    "iML1515": dict(n_internal=2372, n_exchanges=331, mean_sub="1.23", mean_prod="2.35",
                    f_supplied="0.176", k=61, k_all=None,
                    p0="0.035", zipf_n=303, alpha="2.156", alpha_se="0.030",
                    # B2c n-sensitivity table: n -> (alpha, se, dropped)
                    n_sens={10: ("2.033", "0.040", 42), 20: ("2.090", "0.035", 14),
                            50: ("2.140", "0.032", 6), 303: ("2.156", "0.030", 0)}),
}
CSV = {m: ROOT / "results" / f"degree_fits_{m}.csv" for m in EXPECTED}   # B2b's own output

# ---------------------------------------------------------------- B2b (verbatim, minus plotting)
DEG_NAMES = ["metabolite degree (all)", "metabolite degree (no currency)",
             "producers per metabolite", "reaction degree"]
FIT_MODES = [("tail (KS xmin)", None), ("whole (xmin=1)", 1)]
FIT_COLS = ["xmin", "n_tail", "n", "k_max", "alpha", "alpha_se", "ln_mu", "ln_sigma",
            "R_PL_vs_LN", "p_PL_vs_LN", "R_PL_vs_exp", "p_PL_vs_exp"]


def fit_degrees(data, xmin=None):
    """powerlaw.Fit + LR tests (PL vs LN, PL vs exp) -> one table row. xmin=None lets powerlaw pick xmin by min KS distance"""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")      # lognormal fit throws warnings on edge cases
        fit = powerlaw.Fit(data, discrete=True, xmin=xmin, verbose=False)
        R_ln, p_ln = fit.distribution_compare("power_law", "lognormal", normalized_ratio=True)    # R > 0 -> PL, R < 0 -> LN
        R_ex, p_ex = fit.distribution_compare("power_law", "exponential", normalized_ratio=True)  # is it heavy tailed at all?
    favoured = ("power law" if R_ln > 0 else "lognormal") if p_ln < 0.05 else "Insignif. diff."
    row = dict(xmin=int(fit.xmin), n_tail=int((data >= fit.xmin).sum()), n=len(data),
               k_max=int(data.max()), alpha=fit.power_law.alpha, alpha_se=fit.power_law.sigma,
               ln_mu=fit.lognormal.mu, ln_sigma=fit.lognormal.sigma,
               R_PL_vs_LN=R_ln, p_PL_vs_LN=p_ln, favoured=favoured,
               R_PL_vs_exp=R_ex, p_PL_vs_exp=p_ex)
    return fit, row


def model_ccdf(dist, xmin, k_max):
    """P(K >= k | K >= xmin) for k = xmin..k_max, summed from the fitted pmf.
    powerlaw's .ccdf() for the discrete lognormal doesn't match its own .pdf(), so sum the pmf ourselves"""
    p = dist.pdf(np.arange(xmin, 100 * k_max))    # go way past k_max so the tail sum is ~complete
    return np.cumsum(p[::-1])[::-1][: k_max - xmin + 1]


# ---------------------------------------------------------------- per model
def compute(model_id):
    ok = True

    def check(name, got, want):
        nonlocal ok
        if want is None:
            log(f"  {name:28s} {got}")
            return
        match = str(got) == str(want)
        ok &= match
        log(f"  {name:28s} {got}  nb {want}  {'OK' if match else 'MISMATCH'}")

    exp = EXPECTED[model_id]
    log(f"{model_id}: loading model (no FBA)")
    ns = pm.load(model_id, timeout=120, retries=3, log=log)
    model, internal, exchanges = ns.model, ns.internal, ns.exchanges
    internal_set = set(internal)

    # B2
    G = pm.model_to_graph(model)
    d = mf.degree_pmfs(G, model, internal, exchanges, ns.objective_ids)
    mean_of = lambda p: np.dot(np.arange(len(p)), p)
    check("internal reactions", len(internal), exp["n_internal"])
    check("exchanges", len(exchanges), exp["n_exchanges"])
    check("mean substrates/reaction", f"{mean_of(d['emp_sub_pmf']):.2f}", exp["mean_sub"])
    check("mean producers/metabolite", f"{mean_of(d['emp_prod_pmf']):.2f}", exp["mean_prod"])
    check("f_supplied", f"{d['f_supplied']:.3f}", exp["f_supplied"])
    check("k (non-currency)", d["k"], exp["k"])
    check("k == K_PRECURSORS", d["k"], mf.K_PRECURSORS[model_id])
    check("k_all", d["k_all"], exp["k_all"])

    # B2c
    prod_all = np.array(list(d["n_producers"].values()))   # includes zeros
    prod_pos = prod_all[prod_all > 0]                       # K >= 1, for the Zipf part
    p0_hat = (prod_all == 0).mean()
    alpha_hat, alpha_se, n_hat = mf.fit_zipf(prod_pos)
    fit_prod_pmf = mf.zipf_prod_pmf(alpha_hat, n_hat, p0_hat)
    nd = len(exp["alpha"].split(".")[1])                    # decimals the nb reported
    check("p0", f"{p0_hat:.3f}", exp["p0"])
    check("Zipf n", n_hat, exp["zipf_n"])
    check("Zipf alpha", f"{alpha_hat:.{nd}f}", exp["alpha"])
    check("Zipf alpha SE", f"{alpha_se:.{nd}f}", exp["alpha_se"])
    n_sens = sorted({10, 20, 50, n_hat} & set(range(1, n_hat + 1)))
    sens = []
    for n_try in n_sens:
        a, se, _ = mf.fit_zipf(prod_pos, n_try)
        dropped = int((prod_pos > n_try).sum())
        sens.append((n_try, a, se, dropped))
        want = exp.get("n_sens", {}).get(n_try)
        check(f"n={n_try} (alpha, se, dropped)", (f"{a:.3f}", f"{se:.3f}", dropped), want)

    # B2b
    met_deg_all = np.array([sum(r.id in internal_set for r in m.reactions)
                            for m in model.metabolites])                        # (a)
    met_deg_nocur = np.array([sum(r.id in internal_set for r in m.reactions)
                              for m in model.metabolites if not mf.is_currency(m.id)])  # (b)
    prod_deg = np.array([v for v in d["n_producers"].values() if v > 0])      # (c)
    rxn_deg = np.array([len(model.reactions.get_by_id(r).metabolites) for r in internal])  # (d)
    degree_sets = dict(zip(DEG_NAMES, [met_deg_all[met_deg_all > 0], met_deg_nocur[met_deg_nocur > 0],
                                       prod_deg, rxn_deg[rxn_deg > 0]]))
    log("  powerlaw fits (B2b)")
    table = np.zeros((len(DEG_NAMES), len(FIT_MODES), len(FIT_COLS)))
    pl_ccdf = {}
    for i, (name, data) in enumerate(degree_sets.items()):
        for j, (mode, xm) in enumerate(FIT_MODES):
            fit, row = fit_degrees(data, xm)
            table[i, j] = [row[c] for c in FIT_COLS]
            if j == 0:   # tail fit: the power-law CCDF curve B2b draws, from xmin to k_max
                pl_ccdf[i] = model_ccdf(fit.power_law, int(fit.xmin), int(data.max()))
    ok &= check_csv(model_id, table)

    out = ROOT / "data" / f"meanfield_inputs_{model_id}.npz"
    np.savez(
        out,
        model_id=model_id, n_internal=len(internal), n_exchanges=len(exchanges),
        n_non_currency=len(d["non_currency"]), n_halves=len(d["halves"]),
        # B2: mean-field inputs
        sub_pmf=d["emp_sub_pmf"], prod_pmf=d["emp_prod_pmf"],
        f_supplied=d["f_supplied"], k=d["k"], k_all=d["k_all"],
        # B2c: Zipf fit of producers per metabolite
        prod_all=prod_all, prod_met_ids=np.array(list(d["n_producers"])),
        zipf_alpha=alpha_hat, zipf_alpha_se=alpha_se, zipf_n=n_hat, zipf_p0=p0_hat,
        zipf_prod_pmf=fit_prod_pmf,
        zipf_sens=np.array(sens, dtype=float),          # rows: n, alpha, se, dropped
        # B2b: degree samples and powerlaw fits
        deg_names=np.array(DEG_NAMES), fit_modes=np.array([m for m, _ in FIT_MODES]),
        fit_cols=np.array(FIT_COLS), deg_fits=table,     # [distribution, mode, column]
        **{f"deg_{i}": v for i, v in enumerate(degree_sets.values())},
        **{f"pl_ccdf_{i}": v for i, v in pl_ccdf.items()},
        cobra_version=cobra.__version__, numpy_version=np.__version__,
        scipy_version=scipy.__version__, networkx_version=nx.__version__,
        powerlaw_version=powerlaw.__version__,
    )
    log(f"wrote {out}")
    return ok


def check_csv(model_id, table):
    """B2b table vs results/degree_fits_<model>.csv (B2b's saved output), rel. tol 1e-6."""
    import csv
    ok = True
    with open(CSV[model_id]) as fh:
        rows = {(r["distribution"], r["fit"]): r for r in csv.DictReader(fh)}
    for i, name in enumerate(DEG_NAMES):
        for j, (mode, _) in enumerate(FIT_MODES):
            want = np.array([float(rows[name, mode][c]) for c in FIT_COLS])
            got = table[i, j]
            bad = [c for c, g, w in zip(FIT_COLS, got, want) if not np.isclose(g, w, rtol=1e-6, atol=1e-12)]
            ok &= not bad
            log(f"  B2b {name:31s} {mode:15s} {'OK' if not bad else 'MISMATCH ' + ', '.join(bad)}")
    return ok


if __name__ == "__main__":
    models = sys.argv[1:] or ["textbook", "iML1515"]
    results = {m: compute(m) for m in models}
    for m, r in results.items():
        log(f"{m}: {'CHECK PASSED' if r else 'CHECK FAILED'}")
    sys.exit(0 if all(results.values()) else 1)

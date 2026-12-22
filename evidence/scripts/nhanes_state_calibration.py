#!/usr/bin/env python3
"""Refit the body terms of model 2 in NHANES, without smoking, alcohol and sleep.

Usage: nhanes_state_calibration.py <nhanes_parquet> <phenoage_parquet> <dnam_file> <skill_dir> <results_dir>

Model 1 fitted the blood clock and the body domains together with smoking and sleep, so its coefficients say what a body
finding adds for somebody whose habits are known. Model 2 keeps the habits out of the age. Its coefficients have to say
what the finding means on its own, including what smoking has already done to the blood, the pulse or the methylation.

  1  coefficients of the blood clock and the body domains, with and without a blood test (rules of nhanes_calibration.py)
  2  what a missing blood test leaves open (clock_residual)
  3  the methylation clocks given those terms: reference, residual, strength per unit, and the correlations of the
     residuals between clocks, which the engine shares its weights by
  4  how much of a habit's effect the blood and the methylation already show (expressed_share): the fall of the habit's
     coefficient when the measurement enters the model
  5  temporal validation: fitted on 1999-2008, tested on 2009-2018

Writes nhanes_state_calibration.json; apply_model2.py copies it into data/params_v2.json.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import coxfast  # noqa: E402
import nhanes_calibration as NC  # noqa: E402
import nhanes_methylation as NM  # noqa: E402

warnings.filterwarnings("ignore")
STATE = ("l_bp", "l_rhr", "l_adiposity", "l_glucose")
GAP = ["g_lo", "g_mid", "g_hi"]
# params_v2 variable -> the clock of the NHANES file that stands for it (DunedinPACE was not released; PoAm is its predecessor)
CLOCKS = {"GrimAge2": "GrimAge2", "GrimAge": "GrimAge", "DunedinPACE": "DunedinPoAm", "DNAm PhenoAge": "DNAm PhenoAge",
          "Hannum": "Hannum", "Horvath": "Horvath"}
BOOT = 200


def load_dnam(path: Path) -> pd.DataFrame:
    d = pd.read_sas(path, format="sas7bdat", encoding="latin-1") if path.suffix == ".sas7bdat" else pd.read_parquet(path)
    if "SEQN" in d.columns:
        d["SEQN"] = d.SEQN.astype(int)
        d = d.set_index("SEQN")
    return d


def gap_offset(d: pd.DataFrame, cal: dict) -> pd.Series:
    """log E[exp(clock term)] among same-age, same-sex peers: the engine's log risk has the peers' average hazard at 1,
    the domain columns already do, and the clock term gets the same treatment here."""
    s = cal["gap"]["slopes"]
    x = s[0] * d.g_lo + s[1] * d.g_mid + s[2] * d.g_hi
    out = pd.Series(np.nan, index=d.index)
    for sex in (1, 2):
        for lo, hi in NC.BANDS:
            k = (d.sex == sex) & d.age.between(lo, hi) & x.notna()
            if k.sum() >= 30:
                out[k] = np.log(np.average(np.exp(x[k]), weights=d.wt_mec[k]))
    return out.fillna(out.mean())


def engine_lp(d: pd.DataFrame, cal: dict, with_clock: bool) -> np.ndarray:
    lp = NC.score(d, cal, with_clock)
    return lp - gap_offset(d, cal).values if with_clock else lp


def expressed(df, base, extra, habit, boot=BOOT, seed=1):
    """1 - (habit's coefficient with `extra` in the model / without it), with a bootstrap 80% interval."""
    X0, X1 = (df[["age", "male"] + base + x + [habit]].values.astype(float) for x in ([], extra))
    t, e = df.years.values, df.died.values

    def share(i):
        risk = coxfast.Risk(t[i], e[i])
        a, b = risk.fit(X0[i])[0][-1], risk.fit(X1[i])[0][-1]
        return a, b, 1 - b / a if a > 0 else np.nan
    a, b, s = share(np.arange(len(df)))
    rng = np.random.default_rng(seed)
    draws = [share(rng.integers(0, len(df), len(df)))[2] for _ in range(boot)]
    lo, hi = np.nanquantile(draws, [0.1, 0.9])
    return {"without": float(a), "with": float(b), "share": float(s), "lo": float(lo), "hi": float(hi), "n": int(len(df)), "deaths": int(df.died.sum()), "boot": boot}


def methylation(d, cal, dnam):
    """NM.part_b on the state coefficients, the residuals of every clock, and their correlations."""
    m = d.join(dnam.rename(columns={"PhenoAge": "DNAmPhenoAge"}), how="inner")
    m = m[(m.WTDN4YR > 0) & m.GrimAge2Mort.notna() & m.years.notna() & (m.age >= 50)].dropna(subset=["gap", *STATE]).copy()
    m["lp"] = engine_lp(m, cal, True)
    w, resid, out = m.WTDN4YR.values, {}, {}
    base = NC.cox(m, ["age", "male", "lp"])
    for var, (label, unit) in NM.CLOCKS.items():
        col = "DNAmPhenoAge" if var == "PhenoAge" else var
        if label not in CLOCKS.values() or m[col].isna().any():
            continue
        ref, acc = {}, np.zeros(len(m))
        for sex, code in (("M", 1), ("F", 2)):
            k = (m.sex == code).values
            b, r, _ = NM.wls(m[col].values[k], np.column_stack([np.ones(k.sum()), m.age.values[k]]), w[k])
            ref[sex], acc[k] = [round(float(b[0]), 4), round(float(b[1]), 5)], r
        X = np.column_stack([np.ones(len(m)), m.lp, m.age, m.male])
        bm, r, sd = NM.wls(acc, X, w)
        m["z"] = r / sd
        fit = NC.cox(m, ["age", "male", "lp", "z"])
        resid[label] = r
        other = (m.race1 == 5).values
        out[label] = {"unit": unit, "ref": ref, "sd_acceleration": round(NM.wsd(acc, w), 4), "sd_resid": round(sd, 4),
                      "on_lp": {"intercept": round(float(bm[0]), 4), "lp": round(float(bm[1]), 4), "age": round(float(bm[2]), 5), "male": round(float(bm[3]), 4)},
                      "r2_explained_by_lp": round(1 - sd ** 2 / NM.wsd(acc, w) ** 2, 4),
                      "beta_per_sd": fit["z"]["coef"], "se_per_sd": fit["z"]["se"], "beta": fit["z"]["coef"] / sd, "beta_se": fit["z"]["se"] / sd,
                      "c_base": base["_c"], "c_with_clock": fit["_c"], "other_race_mean_resid": float(np.average(r[other], weights=w[other])) if other.sum() >= 30 else None}
    names, R = list(resid), np.vstack(list(resid.values()))
    cw = np.cov(R, aweights=w)
    s = np.sqrt(np.diag(cw))
    corr = {f"{a}|{b}": round(float(cw[i, j] / (s[i] * s[j])), 3) for i, a in enumerate(names) for j, b in enumerate(names) if i < j}
    m["grim"] = resid["GrimAge2"] / s[names.index("GrimAge2")]
    smoke = expressed(m.dropna(subset=["l_smoking"]), ["lp"], ["grim"], "l_smoking")
    return {"n": int(len(m)), "deaths": int(m.died.sum()), "lp_mean": float(np.average(m.lp, weights=w)), "lp_sd": NM.wsd(m.lp.values, w),
            "clocks": out, "corr": corr, "smoking_expressed_in_grimage2": smoke}


def main() -> int:
    src, pheno_src, dnam_src, skill_dir, results = map(Path, sys.argv[1:6])
    sys.path.insert(0, str(skill_dir / "scripts"))
    from lp import domains as DM  # noqa: E402
    d = NC.prepare(src, pheno_src)
    d = NC.add_gap_terms(d.join(NC.lhr_columns(d, DM, NC.build_norms(d))))
    fit = {"core": STATE, "habits": False}
    cal, fits = NC.final_coefs(d, **fit)
    old, _ = NC.final_coefs(d)
    res = {"source": "NHANES 1999-2018 with mortality follow-up to 2019 (evidence/scripts/nhanes_state_calibration.py)",
           "n_total": int(len(d)), "deaths_total": int(d.died.sum()), "calibration": cal, "with_habits": old,
           "fits": {k: v for k, v in fits.items() if v}}

    # 2 what a missing blood test leaves open
    g = d.dropna(subset=["gap", *STATE]).copy()
    y, X = engine_lp(g, cal, True), np.column_stack([np.ones(len(g)), engine_lp(g, cal, False), g.age, g.male])
    _, r, sd = NM.wls(y, X, g.wt_mec.values)
    bands = [(lo, hi, (g.age.between(lo, hi)).values) for lo, hi in NM.AGE_BANDS]
    res["clock_residual"] = {"n": int(len(g)), "deaths": int(g.died.sum()), "sd_overall": round(sd, 4), "by_age": [
        {"age_lo": lo, "age_hi": hi, "n": int(k.sum()), "sd": round(NM.wsd(r[k], g.wt_mec.values[k]), 4)} for lo, hi, k in bands]}

    # 3 methylation, 4 what the measurements already show of the habits
    res["methylation"] = methylation(d, cal, load_dnam(dnam_src))
    base = [c for c in STATE]
    res["expressed"] = {
        "smoking_in_blood": expressed(g.dropna(subset=["l_smoking"]), base, GAP, "l_smoking"),
        "sleep_in_blood": expressed(g.dropna(subset=["l_sleep"]), base, GAP, "l_sleep"),
        "smoking_in_methylation": res["methylation"].pop("smoking_expressed_in_grimage2")}

    # 5 temporal validation
    dev, val = d[d.cycle <= 2007], d[d.cycle >= 2009]
    res["validation"] = {"with_clock": NC.validate(dev.dropna(subset=["gap"]), val.dropna(subset=["gap"]), True, "PhenoAge + body domains, no habits", **fit),
                         "without_clock": NC.validate(dev, val, False, "body domains only, no habits", **fit)}
    results.mkdir(parents=True, exist_ok=True)
    (results / "nhanes_state_calibration.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=float), encoding="utf-8")
    print("gap slopes", old["gap"]["slopes"], "->", cal["gap"]["slopes"])
    for k in ("with_clock", "without_clock"):
        print(k, {x: (old[k][x]["value"], v["value"]) for x, v in cal[k].items()})
        v = res["validation"][k]
        print("  validation", {x: round(v[x], 4) for x in ("n", "slope_ratio", "c_age_sex", "c_with_longpi")})
    print("clock residual", [b["sd"] for b in res["clock_residual"]["by_age"]])
    print("expressed", {k: (round(v["share"], 3), v["lo"], v["hi"]) for k, v in res["expressed"].items()})
    print("methylation", {k: (round(v["beta"], 4), v["sd_resid"]) for k, v in res["methylation"]["clocks"].items()})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

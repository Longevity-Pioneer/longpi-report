#!/usr/bin/env python3
"""The people and the requests of the host-model backtest (PROTOCOL.md).

Usage: prepare.py <nhanes_parquet> <phenoage_parquet> <dnam_file> <skill_dir> <out_dir>

Every request is written by the engine's own host_llm.build_input from a person file, as in production, so what is tested
is what customers' records go through. One word of the prompt differs: the peers are Americans, because the outcomes are.

Writes
  people.parquet        one row per person: outcome, the formula's terms, folds. Holds the outcomes, so it stays here
  requests.jsonl        the three tests. First line {"instructions": {...}}, then one line per call {"id", "task", "prompt"}
  requests-disease.jsonl, requests-index.jsonl    the two optional arms
"""
from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import coxfast  # noqa: E402
import nhanes_calibration as NC  # noqa: E402
import nhanes_methylation as NM  # noqa: E402
import nhanes_state_calibration as SC  # noqa: E402

warnings.filterwarnings("ignore")
AS_OF = "2026-06-01"                    # the survey years would tell the model that these people are from an old study
AGES = (50, 84)                         # methylation was measured from 50 on; 85 stands for everybody older
FOLDS, REPEAT_PEOPLE, REPEAT_RUNS, SEED = 5, 100, 5, 20261223       # 100 people in each of the two arms
LABS = {"albumin": ("albumin_gL", "g/L"), "creatinine": ("creat_umol", "umol/L"), "glucose": ("glucose_mmol", "mmol/L"), "crp": ("crp_mgl", "mg/L"),
        "lymph_pct": ("lymph_pct", "%"), "mcv": ("mcv", "fL"), "rdw": ("rdw", "%"), "alp": ("alp", "U/L"), "wbc": ("wbc", "10^9/L"),
        "alt": ("alt", "U/L"), "ast": ("ast", "U/L"), "ggt": ("ggt", "U/L"), "platelets": ("plt", "10^9/L"), "hba1c": ("hba1c", "%"),
        "tc": ("tc", "mg/dL"), "hdl": ("hdl", "mg/dL"), "tg": ("tg", "mg/dL"), "ldl": ("ldl", "mmol/L"), "glucose_fasting": ("fpg_mgdl", "mg/dL")}
CLOCKS = {"GrimAge2": "GrimAge2Mort", "GrimAge": "GrimAgeMort", "DNAm PhenoAge": "DNAmPhenoAge", "Hannum": "HannumAge", "Horvath": "HorvathAge"}
# What the survey asked about ("has a doctor ever told you"), as a person file has it. The first two are ordinary findings the
# formula sees through blood pressure and glucose; the others are the diagnoses it has no term for.
COMMON = {"diq010": ("糖尿病", "E11"), "bpq020": ("高血压", "I10")}
MAJOR = {"chf": ("心力衰竭", "I50"), "chd": ("冠心病", "I25"), "mi": ("心肌梗死病史", "I21"), "stroke": ("脑卒中病史", "I64"), "cancer": ("恶性肿瘤病史", "C80")}
DRUGS = {"bpq050a": ("降压药", "antihypertensive"), "diq050": ("胰岛素", "antidiabetic"), "diq070": ("口服降糖药", "antidiabetic")}


def yes(row, col) -> bool:
    return row.get(col) == 1


def person_file(row: dict, arm: str) -> dict:
    """One participant as references/input_schema.md has it, without race, income and the survey's id. Smoking is in it, as in a
    customer's file: keeping it out of the age request is build_input's work, and main() checks that it did."""
    val = lambda col: float(row[col]) if col in row and row[col] is not None and np.isfinite(row[col]) else None
    items = {k: [round(val(col), 4), unit] for k, (col, unit) in LABS.items() if val(col) is not None}
    vit = {k: round(val(col), 1) for k, col in (("sbp", "sbp"), ("dbp", "dbp"), ("pulse", "rhr_clinic")) if val(col) is not None}
    body = {k: round(val(col), 1) for k, col in (("height_cm", "height"), ("weight_kg", "weight"), ("waist_cm", "waist")) if val(col) is not None}
    dx = dict(COMMON, **(MAJOR if arm == "disease" else {}))
    out = {"schema": "longpi.person/1", "as_of": AS_OF, "person": {"code": "B", "label": "B", "sex": "M" if row["sex"] == 1 else "F", "age": float(row["age"])},
           "labs": [{"date": AS_OF, "source": "体检", "items": items}], "vitals": [dict(vit, date=AS_OF, setting="office")] if vit else [],
           "anthropometrics": [dict(body, date=AS_OF)] if body else [],
           "conditions": [{"name": name, "icd10": icd} for col, (name, icd) in dx.items() if yes(row, col)],
           "medications": [{"name": name, "class": cls} for col, (name, cls) in DRUGS.items() if yes(row, col)],
           "lifestyle": {"smoking": {"status": row["smoke3"]}} if isinstance(row.get("smoke3"), str) else {}}
    if arm == "meth":
        out["methylation"] = [{"date": AS_OF, "vendor": "检测机构", "clock_type": name, "bio_age": round(val(col), 2)} for name, col in CLOCKS.items() if val(col) is not None]
    return out


def cohort(d: pd.DataFrame, dnam: pd.DataFrame) -> pd.DataFrame:
    m = d.join(dnam.rename(columns={"PhenoAge": "DNAmPhenoAge"}), how="inner")
    m = m[(m.WTDN4YR > 0) & m.GrimAge2Mort.notna() & m.years.notna() & m.age.between(*AGES)]
    return m.dropna(subset=["gap", *SC.STATE]).copy()


def centre(d: pd.DataFrame, lp: np.ndarray, ref: pd.DataFrame, ref_lp: np.ndarray) -> np.ndarray:
    """`lp` minus its average among same-age, same-sex peers of the reference sample: the average peer is as old as they are."""
    out = np.asarray(lp, float).copy()
    for sex in (1, 2):
        for lo, hi in NC.BANDS:
            k, r = ((x.sex == sex) & x.age.between(lo, hi) for x in (d, ref))
            if k.any():
                out[k.values] -= np.average(ref_lp[r.values], weights=ref.wt_mec[r])
    return out


def formula_terms(d: pd.DataFrame, m: pd.DataFrame) -> tuple:
    """The formula fitted on the surveys after 2002, applied to the people of the backtest, in years. Nothing here has seen
    their outcomes, except the strength of GrimAge2, which exists for these years only and is taken from the other folds."""
    fit = d[d.cycle >= 2003]
    cal, _ = NC.final_coefs(fit, core=SC.STATE, habits=False)
    ref = fit.dropna(subset=["gap", *SC.STATE])
    old = ref[ref.age.between(*AGES)]
    b = NC.cox(old, ["age", "male"])["age"]["coef"]
    ref_lp = SC.engine_lp(ref, cal, True)
    lp = SC.engine_lp(m, cal, True)
    out = pd.DataFrame({"f_basic": m.age.values + centre(m, lp, ref, ref_lp) / b}, index=m.index)

    # the diagnoses, as a formula with a term for each would count them
    dx = {k: (ref[k] == 1).astype(float).values for k in MAJOR}
    risk = coxfast.Risk(ref.years, ref.died)
    beta = risk.fit(np.column_stack([ref.age, ref.male, *dx.values()]), offset=ref_lp)[0][2:]
    add = lambda x: sum(c * (x[k] == 1).astype(float).values for c, k in zip(beta, MAJOR))
    out["f_disease"] = m.age.values + centre(m, lp + add(m), ref, ref_lp + add(ref)) / b

    # GrimAge2 on top, each fold with the reference curve and the strength of the other four
    rng = np.random.default_rng(SEED)
    fold = rng.permutation(len(m)) % FOLDS
    male, age, w = m.male.values.astype(float), m.age.values, m.WTDN4YR.values
    X, y, extra, strength = np.column_stack([np.ones(len(m)), lp, age, male, age * male]), m.GrimAge2Mort.values, np.zeros(len(m)), []
    for k in range(FOLDS):
        tr, te = fold != k, fold == k
        coef, r, sd = NM.wls(y[tr], X[tr], w[tr])
        z = (y - X @ coef) / sd
        g = coxfast.Risk(m.years.values[tr], m.died.values[tr]).fit(np.column_stack([age, male, z])[tr], offset=lp[tr])[0][2]
        extra[te] = g * z[te]
        strength.append(round(float(g), 4))
    out["f_meth"] = out.f_basic + extra / b

    # the formula of the 120 Index as far as the survey goes: the body and smoking (sleep was not asked before 2005)
    both, _ = NC.final_coefs(fit)
    out["f_index"] = m.age.values + centre(m, SC.engine_lp(m, both, True), ref, SC.engine_lp(ref, both, True)) / b
    out["fold"] = fold
    note = {"b_age": b, "fit_n": int(len(ref)), "fit_deaths": int(ref.died.sum()), "gap_slopes": cal["gap"]["slopes"],
            "coef": {k: v["value"] for k, v in cal["with_clock"].items()}, "diagnosis_log_hr": dict(zip(MAJOR, np.round(beta, 3).tolist())), "grimage2_per_sd_by_fold": strength}
    return out, note


def peers_risk20(d: pd.DataFrame) -> callable:
    """Chance of dying within 20 years by age and sex, from a Gompertz curve through the deaths of the later surveys."""
    fit = d[(d.cycle >= 2003) & d.age.between(40, 84)]
    a, t, e, w = fit.age.values, fit.years.values, fit.died.values, fit.wt_mec.values
    par = {}
    for sex in (1, 2):
        k = (fit.sex == sex).values
        th = np.array([np.log(np.average(e[k], weights=w[k]) / np.average(t[k], weights=w[k])), 0.09])
        for _ in range(30):                        # Newton on the weighted likelihood of h(x) = exp(p + q (x - 65))
            p, q = th
            x0, x1 = a[k] - 65, a[k] + t[k] - 65
            E0, E1 = np.exp(p + q * x0), np.exp(p + q * x1)
            H = (E1 - E0) / q
            dH = (x1 * E1 - x0 * E0) / q - H / q
            d2 = (x1 ** 2 * E1 - x0 ** 2 * E0) / q - 2 * dH / q
            g = np.array([np.sum(w[k] * (e[k] - H)), np.sum(w[k] * (e[k] * x1 - dH))])
            J = np.array([[np.sum(w[k] * H), np.sum(w[k] * dH)], [np.sum(w[k] * dH), np.sum(w[k] * d2)]])
            step = np.linalg.solve(J, g)
            th = th + step
            if np.abs(step).max() < 1e-10:
                break
        par[sex] = th
    return lambda age, sex: float(1 - np.exp(-(np.exp(par[sex][0] + par[sex][1] * (age + 20 - 65)) - np.exp(par[sex][0] + par[sex][1] * (age - 65))) / par[sex][1]))


def main() -> int:
    ap = argparse.ArgumentParser()
    for name in ("nhanes", "phenoage", "dnam", "skill", "out"):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    sys.path.insert(0, str(a.skill / "scripts"))
    from lp import domains as DM, engine as EN, host_llm as HL, state_age as SA, terms as TM  # noqa: E402
    d = NC.prepare(a.nhanes, a.phenoage)
    d = NC.add_gap_terms(d.join(NC.lhr_columns(d, DM, NC.build_norms(d))))
    d["crp_mgl"] = d.crp_mgdl_h * 10
    m = cohort(d, SC.load_dnam(a.dnam))
    terms, note = formula_terms(d, m)
    m = m.join(terms)
    m["major"] = (m[list(MAJOR)] == 1).any(axis=1)

    rng = np.random.default_rng(SEED + 1)
    names = rng.permutation(len(m))                 # an id that says nothing about the survey's own
    again = {arm: set(rng.choice(len(m), min(REPEAT_PEOPLE, len(m)), replace=False)) for arm in ("basic", "meth")}
    par, p20 = SA.params(), peers_risk20(d)
    prompt = (HL.PROMPTS / "age.md").read_text(encoding="utf-8")
    if prompt.count("中国") != 1:
        raise SystemExit("the age prompt no longer names the peers' country exactly once: check the wording for American peers")
    index_prompt = (HL.PROMPTS / "index.md").read_text(encoding="utf-8")
    build = lambda row, arm: HL.build_input(EN.Model(person_file(row, arm), {}, n_draws=2), par)
    people = m.reset_index().to_dict("records")
    whole = [build(row, "meth") for row in people[:2]]
    # Seconds a person for two numbers of the formula that no request contains.
    TM.ExtModel._clamp_offset = lambda self, n=0: 0.0
    EN.Model._set_methylation_residual = lambda self, n=0: None
    if [build(row, "meth") for row in people[:2]] != whole:
        raise SystemExit("a request depends on what is skipped here")
    main_calls, disease_calls, index_calls, rows_n = [], [], [], []
    for i, row in enumerate(people):
        for arm in ("basic", "meth", *(["disease"] if row["major"] else [])):
            pack = build(row, arm)
            runs = range(REPEAT_RUNS) if i in again.get(arm, ()) else range(1)
            asked = [{"id": f"{arm}-{names[i]:04d}-{k + 1}", "task": "age", "prompt": HL.request_text(pack["age"], k)} for k in runs]
            if "吸烟" in asked[0]["prompt"]:
                raise SystemExit("a habit reached the age request")
            (disease_calls if arm == "disease" else main_calls).extend(asked)
            if arm == "basic":
                rows_n.append(len(pack["age"]["rows"]))
            if arm == ("disease" if row["major"] else "basic"):
                part = pack["index"]
                zh = "男" if row["sex"] == 1 else "女"
                part["header"] = f"{part['header'].split('。')[0]}。美国同龄{zh}性今后 20 年的死亡概率是 {100 * p20(row['age'], row['sex']):.1f}%。"
                index_calls.append({"id": f"index-{names[i]:04d}-1", "task": "index", "prompt": HL.request_text(part, 0)})
    m["person"], m["rows"] = names, rows_n
    a.out.mkdir(parents=True, exist_ok=True)
    m["p20_peers"] = [p20(a, s) for a, s in zip(m.age, m.sex)]
    keep = ["person", "age", "male", "years", "died", "WTDN4YR", "major", *MAJOR, "fold", "f_basic", "f_disease", "f_meth", "f_index", "p20_peers", "rows"]
    m[keep].reset_index(drop=True).sort_values("person").to_parquet(a.out / "people.parquet")
    head = {"schema": "longpi.age-backtest/1", "prompt_version": par["host_llm"]["prompt_version"], "formula": note, "n": int(len(m)), "deaths": int(m.died.sum())}
    ages, risks = {"age": prompt.replace("中国", "美国")}, {"index": index_prompt.replace("中国", "美国")}
    for name, lines, instructions in (("requests", main_calls, ages), ("requests-disease", disease_calls, ages), ("requests-index", index_calls, risks)):
        order = np.random.default_rng(SEED + 2).permutation(len(lines))      # so that a run stopped half way is a fair sample
        with open(a.out / f"{name}.jsonl", "w", encoding="utf-8") as f:
            f.write(json.dumps(dict(head, calls=len(lines), instructions=instructions), ensure_ascii=False) + "\n")
            f.writelines(json.dumps(lines[k], ensure_ascii=False) + "\n" for k in order)
    print(json.dumps(dict(head, calls={"three tests": len(main_calls), "diagnoses (optional)": len(disease_calls), "20-year risk (optional)": len(index_calls)},
                          median_rows=float(np.median(rows_n))), ensure_ascii=False, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

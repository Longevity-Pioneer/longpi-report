"""Model 2 put together: body state -> LongPi Age, body state + habits + genes -> 120 Index, joined with the host model.

`compute` returns the blocks of results.json that model 2 replaces, under the same names and with the 1.1.x fields, so a
reader switches models by laying `v2.results` over the top level. The top level stays model 1 while the status is "shadow".

    LongPi Age = F + w (L - F)        F formula age (lp.state_age), L median of the host model's answers (lp.host_llm)

Without usable answers w = 0 and the formula stands alone; the result says so. Joining moves the interval with the number
and does not narrow it: how much two readings together narrow it has to come from the backtest.
"""
from __future__ import annotations

import copy
import statistics
from typing import Dict, List, Optional

from . import host_llm as HL, index_v2 as IX, omics as OM, registry as RG, state_age as SA, systems as SY

HABIT_ASK = "120 Index 需要这一项，不影响 LongPi Age。"
LUNG_TESTS = ("FEV1", "肺功能", "20150-9", "19926-5", "19870-5", "19876-2")       # by name, or by the LOINC codes of FEV1, FEV1/FVC, FVC
UNSEEN_YEARS = 10            # smoked at least this long: what it has done to the body should be measured, not assumed


def _join_age(m, sm: SA.StateModel, answers: dict) -> dict:
    """How far the host model's answer moves the age, and everything a reader needs to check it."""
    from .engine import q
    gap, a, d = sm.gap(), answers["age"], sm.draws("c")
    out = {"used": a is not None, "status": sm.par["host_llm"]["status"], "weight": 0.0, "shift_years": 0.0, "note": answers["note"],
           "model": answers["model"], "prompt_version": answers["prompt_version"], "answered_at": answers["answered_at"]}
    if a is None:
        return out
    w, tier = HL.age_weight(a["unread"], sm.par)
    lo, hi = m.age + q(d, 0.1) / sm.b, m.age + q(d, 0.9) / sm.b
    outside = not lo <= a["value"] <= hi
    out.update(dict(a, weight=w, tier=tier, shift_years=w * (a["value"] - (m.age + gap)), review=outside,
                    review_why=f"host LLM 的预测 {a['value']:.1f} 岁在公式的 80% 可能范围 {lo:.1f}–{hi:.1f} 岁之外，请长寿师核对" if outside else ""))
    return out


def _alternative(m, derived: dict, sm: SA.StateModel, join: dict, seed: int, n: int = 800) -> Optional[dict]:
    """LongPi Age with the flagged blood tests handled as their flags suggest. The host model saw the flags already, so
    only the formula's share moves."""
    from .engine import Model, flagged_handled, summ
    handled = flagged_handled(m)
    if not handled:
        return None
    person, changes = handled
    alt = SA.StateModel(Model(person, derived, n_draws=n, seed=seed), n=n, seed=seed)
    move = (1 - join["weight"]) * (alt.gap() - sm.gap())
    main = m.age + sm.gap() + join["shift_years"]
    d, base = alt.draws("c"), alt.gap()
    return {"changes": changes, "has_clock": alt.m.has_clock, "value": summ([main + move + x / alt.b - base for x in d], 1, main + move),
            "shift_vs_main": round(move, 1)}


def _methylation(m, sm: SA.StateModel, items: List[dict]) -> dict:
    """The methylation block with the 1.1.x fields; the clock named is the one that carries most weight."""
    mine = [x for x in items if x["layer"] == "methylation"]
    out = {"counted": bool(mine), "counted_clocks": [v.name for v in sm.omics.vs.values() if v.layer == "methylation"],
           "unmeasured_sd_years": sm.omics.summary()["unmeasured_sd_years"], "not_counted": {},
           "readings": [{k: x[k] for k in ("id", "name", "value", "date", "source", "years")} for x in mine]}
    if mine:
        top = max(mine, key=lambda x: abs(x["weight_years_per_unit"]) * sm.omics.vs[x["id"]].sd)
        out.update({"clock": top["name"], "value": top["value"], "date": top["date"], "vendor": top["source"], "accel": top["deviation"],
                    "expected_accel": top["expected_deviation"], "resid": top["residual"]})
    used = {(x["name"].lower(), x["date"]) for x in mine} | {(x["id"].lower(), x["date"]) for x in mine}
    others = [r for r in m.person.get("methylation") or [] if (str(r.get("clock_type", "")).lower(), r.get("date")) not in used]
    if others:
        out["provided_not_counted"] = [{"clock_type": r.get("clock_type", ""), "date": r.get("date", ""), "vendor": r.get("vendor", "")} for r in others]
    return out


def _system_ages(sm: SA.StateModel) -> dict:
    out = SY.compute(SA.view(sm), SA.system_draws(sm), centred=True)
    for s in out["systems"]:
        if s["id"] == "brain_sleep":
            s.update({"name": "脑", "missing_zh": "目前没有可以计入的脑部检测；睡眠时长只进 120 Index", "note": None})
    return out


def _extension(m, sm: SA.StateModel, res: dict) -> dict:
    """The registry block of 1.1.x with this model's years, and without calling "unread" or "for reference only" what this
    model counts."""
    from .engine import summ
    out = copy.deepcopy(res["extension"])
    for row in out["terms"]:
        t = sm.terms.get("ext:" + row["id"])
        row.pop("years", None)
        if t is not None:
            row["years"] = summ([x / sm.b for x in t.c], 2, t.point / sm.b)
        else:
            row.pop("years_per_year", None)
    codes = {vid: sp.get("codes", []) + sp.get("gap_codes", []) for vid, sp in sm.par["omics"]["variables"].items()}
    read = {c for row in codes.values() for c in row} | {sp["code"] for sp in sm.par["environment"].values()}
    out["unbuilt_codes"] = [c for c in out["unbuilt_codes"] if c not in read]
    counted, noted = {c for r in sm.omics.rows for c in codes[r["id"]]}, RG.load()["qualitative"]
    out["qualitative"] = [q for q in out["qualitative"] if (noted[q["id"]].get("input") or {}).get("code") not in counted]
    return out


def _unseen(sm, ix) -> List[dict]:
    """Long years of smoking that no measurement of the person shows. The age does not guess at the damage: it says what is
    missing. A methylation clock shows it; so does a lung function test, which only the host model reads."""
    f = next(x for x in ix.factors if x.id == "smoking")
    years = f.extra.get("years_smoked") or 0.0
    lungs = any(k in f"{o.get('code')} {o.get('name')}".upper() for o in sm.m.obs.items for k in LUNG_TESTS)
    if years < UNSEEN_YEARS or lungs or any(r["layer"] == "methylation" for r in sm.omics.rows):
        return []
    return [{"id": "smoking", "name": f.name, "years": years, "tests": ["DNA 甲基化检测", "肺功能检查"],
             "note": f"吸烟约 {years:.0f} 年，但没有能反映吸烟影响的检测，LongPi Age 可能偏低"}]


def _asks(m, par: dict, block: dict, missing: List[str], unseen: List[dict]) -> dict:
    """The default "please add" list with this model's wording; unanswered habits are asked for the 120 Index."""
    from .engine import default_asks
    out, menu = default_asks(m, block), m.pp["data_menu"]["actions"]
    how = {m.pp["asks"]["items"][k]["item"]: v for k, v in par["asks_how"].items()}
    out["items"] = [dict(x, how=how.get(x["item"], x["how"])) for x in out["items"]]
    extra = [{"item": menu["dom:" + d]["label_missing"], "when": "今天", "how": [], "why": HABIT_ASK} for d in missing]
    smoking = (m.person.get("lifestyle") or {}).get("smoking") or {}
    if smoking.get("status") in ("former", "current") and not (smoking.get("start") or smoking.get("start_year")):
        extra.append({"item": "补充吸烟经过：哪一年开始、每天几支、哪一年戒的", "when": "今天", "how": [],
                      "why": "吸烟对未来的影响随烟龄累积。" + HABIT_ASK})
    extra += [{"item": " 或 ".join(x["tests"]), "when": "下次体检", "how": [], "why": x["note"] + "。"} for x in unseen]
    out["items"] = out["items"][:-1] + extra + out["items"][-1:]
    return out


def compute(m, derived: dict, res: dict, ivs: List[dict], core: List[dict], seed: int) -> dict:
    from .engine import excluded_blood_tests, summ
    sm = SA.StateModel(m, n=m.n, seed=seed)
    b, gap, d = sm.b, sm.gap(), sm.draws("c")
    answers = HL.read_answers(m, sm.par)
    join = _join_age(m, sm, answers)
    shift, total = join["shift_years"], gap + join["shift_years"]
    years = lambda t: summ([x / b for x in t.c], 2, t.point / b)
    group = lambda keys: summ([sum(x) / b for x in zip(*(sm.terms[k].c for k in keys))] or [0.0], 2, sum(sm.terms[k].point for k in keys) / b)
    exts = [k for k in sm.terms if k.startswith("ext:")]

    domains = []
    for did in sm.ids:
        v, t = m.I.values.get(did), sm.terms[did]
        domains.append({"id": did, "domain": m.specs[did]["name_zh"], "measured": v is not None,
                        "input": None if v is None else (round(v["x"], 2) if isinstance(v["x"], float) else v["x"]),
                        "source": None if v is None else v["src"], "years": years(t),
                        "hr": summ([_exp(x) for x in t.r], 3, _exp(t.log_risk))})
    omics = sm.omics.summary()
    layers = {}
    for layer in OM.LAYERS:
        on, x = omics["layers"][layer]["measured"], sm.omics.by_layer[layer]
        layers[layer] = {"measured": on, "years": summ([v / b for v in x], 2, statistics.fmean(x) / b) if on else None}
    rest = [x / b for x in sm.omics.by_layer["rest"]]
    path, cr = SA.trajectory(sm), sm.cal["clock_residual"]
    age = {
        "value": summ([m.age + x / b + shift for x in d], 1, m.age + total), "delta": summ([x / b + shift for x in d], 1, total), "chrono": round(m.age, 1),
        "formula": {"value": summ([m.age + x / b for x in d], 1, m.age + gap), "delta": summ([x / b for x in d], 1, gap)},
        "host_llm": dict(join, shift_years=round(shift, 2)),
        "clock_delta": years(sm.terms["clock"]),
        "methylation_delta": layers["methylation"]["years"] or summ(rest, 2, 0.0),
        "function_delta": group(sm.ids), "extension_delta": group(exts),
        "coef_set": m.coef_set, "domains": domains,
        "clock": dict(res["longpi_age"]["clock"], excluded_tests=excluded_blood_tests(m.person, m.at),
                      years_per_gap_year_central=round(sm.cal["gap"]["slopes"][1] / b, 3),
                      unmeasured_sd_years=None if m.has_clock else round(_interp(m.age, cr) / b, 2)),
        "methylation": _methylation(m, sm, omics["items"]),
        "omics": dict(omics, layers=layers), "trajectory": path["points"], "pace": path["pace"],
        "clock_alternative": _alternative(m, derived, sm, join, seed),
    }
    ix = IX.IndexModel(sm, body_shift=b * shift)
    host_index = {"used": False, "note": answers["note"]}
    if answers["index"]:
        host_index = dict(answers["index"], used=True, status=sm.par["host_llm"]["status"], note="", model=answers["model"], **ix.join_host(answers["index"]["value"]))
    index = dict(IX.compute(ix), host_llm=host_index)
    block: Dict[str, object] = {
        "longpi_age": age, "index120": index, "interventions": IX.interventions(ix, ivs, core), "system_ages": _system_ages(sm),
        "missing_domains": [m.specs[k]["name_zh"] for k in sm.ids if k not in m.I.values], "data_value": SA.data_value(sm),
        "extension": _extension(m, sm, res),
    }
    missing = [k for k in m.specs if k not in sm.ids and k not in m.I.values]
    block["missing_habits"] = [m.specs[k]["name_zh"] for k in missing]
    age["unseen"] = _unseen(sm, ix)
    block["asks_default"] = _asks(m, sm.par, block, missing, age["unseen"])
    return {"model": 2, "status": sm.par["status"], "params_version": sm.par["version"], "calibration": sm.cal["status"], "results": block}


def _exp(x: float) -> float:
    import math
    return math.exp(x)


def _interp(age: float, table: dict) -> float:
    from .engine import _interp as f
    return f(age, table["age_mid"], table["sd"])


def promote(results: dict) -> dict:
    """The same results.json with model 2 on the top level and the replaced model 1 blocks under "v1"."""
    new = results["v2"]["results"]
    out = dict(results, **new)
    out["v1"] = {k: results[k] for k in new if k in results}
    out["model"] = 2
    return out

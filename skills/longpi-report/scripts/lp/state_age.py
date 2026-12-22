"""Formula age of model 2: what the body shows today, and nothing else.

    LongPi formula age = age + ( sum_k  E[l_k] ) / b
    R (120 Index)      = prod_k E[exp r_k]

  k     the blood clock, the seven body domains (fitness, grip, resting pulse, blood pressure, LDL, glucose, BMI), the
        counted registry terms of kind "state", and the omics layer (lp.omics)
  l_k   log hazard of k minus its average among same-age, same-sex peers: the average peer is exactly as old as they are
  r_k   the same log hazard with E_peers[exp r_k] = 1: the average peer has exactly the hazard of the life table

Smoking, drinking and sleep are not here: they say what is being done, not what the body shows. They act on the 120 Index
(lp.index_v2). A habit reaches this number only through a measurement it has changed.

Every term has its own random stream, seeded by (seed, term). Adding a measurement therefore changes that term alone, and
changing a habit changes nothing at all. A term nobody has measured is drawn from the peers' distribution and re-centred,
so it widens the interval and does not move the number.
"""
from __future__ import annotations

import json
import math
import random
import statistics
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import clock, domains as DM, omics as OM, registry as RG, terms as TM

DATA_DIR = Path(__file__).resolve().parents[2] / "data"


@lru_cache(maxsize=1)
def params() -> dict:
    """data/params_v2.json. The registry manifest covers this file, so an edited copy is refused on load."""
    RG.load()
    return json.loads((DATA_DIR / "params_v2.json").read_text(encoding="utf-8"))


def calibration(pp: dict) -> dict:
    """Coefficients of the body terms: refitted without habits when available, the 1.1.x values until then."""
    cal = params()["calibration"]
    old = pp["calibration"]
    return {"gap": cal.get("gap") or old["gap"], "with_clock": dict(old["with_clock"], **cal.get("with_clock", {})),
            "without_clock": dict(old["without_clock"], **cal.get("without_clock", {})),
            "clock_residual": cal.get("clock_residual") or pp["clock_residual"], "status": cal["status"]}


def scaled(p: dict, c: float) -> dict:
    """Domain parameters with the overlap coefficient folded in, so that peers average exactly 1 after normalising."""
    if "beta" in p:
        return {"beta": c * p["beta"]}
    if "b_lo" in p:
        return {"b_lo": c * p["b_lo"], "b_hi": c * p["b_hi"]}
    return {"log_rr": {k: c * v for k, v in p["log_rr"].items()}, "log_rr_pop": {k: c * v for k, v in p["log_rr_pop"].items()}}


def peer_moments(sp: dict, p: dict, sex: str, age: float, shift: float = 0.0) -> Tuple[float, float]:
    """(E f, E f^2) of the un-normalised log hazard among same-age, same-sex peers."""
    nb = DM.norm_for(sp, sex, age)
    if sp["shape"] == "categorical":
        rows = [(pr, p["log_rr_pop"][lvl]) for lvl, pr in nb["p"].items()]
    elif sp.get("norm_kind") == "categorical_mid":
        rows = [(pr, DM.f_raw(sp, p, sp["mids"][sex][lvl])) for lvl, pr in nb["p"].items()]
    else:
        f = lambda x: DM.f_raw(sp, p, x)
        return (DM.expect_normal(f, nb["mean"] + shift, nb["sd"]), DM.expect_normal(lambda x: f(x) ** 2, nb["mean"] + shift, nb["sd"]))
    return sum(pr * f for pr, f in rows), sum(pr * f * f for pr, f in rows)


class Term:
    """One term over the draws: `c` centred on the peers' average (age), `r` with the peers' average hazard at 1 (risk)."""

    def __init__(self, tid: str, c: List[float], r: List[float], measured: bool):
        if not measured:       # re-centre: an unmeasured term is exactly neutral, not neutral up to sampling error
            k, h = statistics.fmean(c), math.log(statistics.fmean(math.exp(x) for x in r))
            c, r = [x - k for x in c], [x - h for x in r]
        self.id, self.c, self.r, self.measured = tid, c, r, measured
        self.point = statistics.fmean(c) if measured else 0.0
        self.log_risk = math.log(statistics.fmean(math.exp(x) for x in r)) if measured else 0.0


class StateModel:
    """The body-state model of one person on top of the inputs collected by engine.Model."""

    def __init__(self, m, n: int = 2000, seed: int = 20261024, with_omics: bool = True):
        self.m, self.n, self.seed, self.b = m, n, seed, m.b
        self.par = params()
        self.cal = calibration(m.pp)
        self.ids = [d for d in m.specs if d in self.par["partition"]["state_domains"]]
        self.coef = self.cal["with_clock" if m.has_clock else "without_clock"]
        self.terms: Dict[str, Term] = {"clock": self._clock()}
        self._dom: Dict[str, List[tuple]] = {}
        for did in self.ids:
            self.terms[did] = self._domain(did, m.I.values.get(did))
        for tid, t in self._ext().items():
            self.terms["ext:" + tid] = t
        self.omics: Optional[OM.OmicsLayer] = None
        if with_omics:
            self.omics = OM.OmicsLayer(m, self.par, self.log_risk(), self.b, self.body_sd())
            self.terms["omics"] = self._omics_term(self.omics)

    # ------------------------------------------------------------------------------------------------ terms
    def rng(self, key: str) -> random.Random:
        return random.Random(f"{self.seed}:{key}")

    def _gap_prior_sd(self) -> float:
        """SD of the true PhenoAge gap among peers (observed spread minus the noise of a test)."""
        m = self.m
        r = statistics.fmean(p["r"] for p in m.pheno) if m.pheno else 0.0
        return math.sqrt(max(clock.gap_sd_population(m.age, m.sex) ** 2 - r, 1.0))

    def _clock(self, measured: Optional[bool] = None, gap: Optional[Tuple[float, float]] = None) -> Term:
        from .engine import _interp, gap_loghr
        m, rng = self.m, self.rng("clock")
        measured = m.has_clock if measured is None else measured
        if not measured:
            cr = self.cal["clock_residual"]
            s = _interp(m.age, cr["age_mid"], cr["sd"])
            z = [s * rng.gauss(0.0, 1.0) for _ in range(self.n)]
            return Term("clock", z, [x - 0.5 * s * s for x in z], False)
        mean, sd = gap or (m.gap_mean, m.gap_sd)
        gc, pop = self.cal["gap"], self._gap_prior_sd()
        c, r = [], []
        for _ in range(self.n):
            cal = {"knots": gc["knots"], "slopes": [rng.gauss(a, s) for a, s in zip(gc["slopes"], gc["slopes_sd"])]}
            x = gap_loghr(mean + sd * rng.gauss(0.0, 1.0), cal)
            c.append(x - DM.expect_normal(lambda g: gap_loghr(g, cal), 0.0, pop))
            r.append(x - math.log(DM.expect_normal(lambda g: math.exp(gap_loghr(g, cal)), 0.0, pop)))
        return Term("clock", c, r, True)

    def _domain_draws(self, did: str) -> List[tuple]:
        """Per draw: scaled slopes, shift of the reference mean, peers' mean and log mean exp. Independent of the value."""
        if did not in self._dom:
            m, sp, rng = self.m, self.m.specs[did], self.rng(did + ":effect")
            se = DM.norm_for(sp, m.sex, m.age).get("mean_se", 0.0)
            cf, rows = self.coef[did], []
            for _ in range(self.n):
                p0 = DM.draw_params(sp, rng, m.region)
                p = scaled(p0, cf["value"] + cf["sd"] * rng.gauss(0.0, 1.0))
                shift = se * rng.gauss(0.0, 1.0)
                rows.append((p, shift, peer_moments(sp, p, m.sex, m.age, shift)[0], DM.log_mean_exp_pop(sp, p, m.sex, m.age, shift=shift)))
            self._dom[did] = rows
        return self._dom[did]

    def values(self, did: str, v: Optional[dict]) -> list:
        """The domain's level in every draw: the measurement with its error, or a peer's level when not measured."""
        m, sp, rng = self.m, self.m.specs[did], self.rng(did + ":level")
        out = []
        for _, shift, _, _ in self._domain_draws(did):
            if v is None:
                x = DM.draw_from_population(sp, m.sex, m.age, rng)
                out.append(x + shift if isinstance(x, float) and sp.get("norm_kind") != "categorical_mid" else x)
            elif sp["shape"] == "categorical":
                out.append(v["x"])
            else:
                dev = v.get("device")
                x = v["x"] + (rng.gauss(dev["bias"], dev["bias_sd"]) if dev else 0.0)
                out.append(rng.gauss(x, v["sd"]) if v["sd"] else x)
        return out

    def _domain(self, did: str, v: Optional[dict]) -> Term:
        sp, xs = self.m.specs[did], self.values(did, v)
        f = [DM.f_raw(sp, d[0], x) for d, x in zip(self._domain_draws(did), xs)]
        d = self._domain_draws(did)
        return Term(did, [a - b[2] for a, b in zip(f, d)], [a - b[3] for a, b in zip(f, d)], v is not None)

    def _ext(self) -> Dict[str, Term]:
        """Counted registry terms of kind "state" with an all-cause effect (lp.terms guardrails apply)."""
        ext = self.m.ext if all(T.kind == "state" for T in self.m.ext.life_terms()) else TM.ExtModel(self.m, life_kinds=("state",))
        if not ext.life_terms():
            return {}
        rng = self.rng("ext")
        rows = [ext.life_parts(ext.draw(rng))[0] for _ in range(self.n)]
        out = {}
        for T in ext.life_terms():
            r = [x[T.id] for x in rows]
            half = 0.5 * _peer_variance(T, self.m.sex, self.m.age, ext.cap_single)
            out[T.id] = Term(T.id, [x + half for x in r], r, True)
        return out

    def _omics_term(self, layer: "OM.OmicsLayer") -> Term:
        c, r = layer.draws(self.n, self.rng("omics"))
        t = Term("omics", c, r, bool(layer.ids))
        if layer.ids:      # known without sampling: the strengths are linear, their errors average out
            t.point = layer.point
            t.log_risk = layer.point - 0.5 * layer.mean_var
        return t

    # ------------------------------------------------------------------------------------------------ totals
    def log_risk(self, replace: Optional[Dict[str, Term]] = None) -> float:
        return sum((replace or {}).get(k, t).log_risk for k, t in self.terms.items())

    def gap(self) -> float:
        """Formula age minus chronological age."""
        return sum(t.point for t in self.terms.values()) / self.b

    def draws(self, which: str = "c", replace: Optional[Dict[str, Term]] = None) -> List[float]:
        ts = [getattr((replace or {}).get(k, t), which) for k, t in self.terms.items()]
        return [sum(x) for x in zip(*ts)]

    def body_sd(self) -> float:
        """SD of the blood/body log hazard among same-age, same-sex peers, from the peers' distributions."""
        from .engine import gap_loghr
        m, gc = self.m, self.cal["gap"]
        g = lambda x: gap_loghr(x, gc)
        sd = self._gap_prior_sd()
        var = DM.expect_normal(lambda x: g(x) ** 2, 0.0, sd) - DM.expect_normal(g, 0.0, sd) ** 2
        for did in self.ids:
            p = scaled(DM.draw_params(m.specs[did], None, m.region), self.cal["with_clock"][did]["value"])
            e1, e2 = peer_moments(m.specs[did], p, m.sex, m.age)
            var += e2 - e1 * e1
        return math.sqrt(var)

    # ------------------------------------------------------------------------------------------------ interventions
    def intervention(self, iv: dict) -> dict:
        """Change of the body log hazard per draw for one plan (its body part), and the effects on habits left over.
        Effects on body domains follow engine.intervention_effect; `direct` is a published effect on the hazard."""
        from .engine import intervention_effect
        rng = self.rng("iv:" + iv["id"])
        body = [e for e in iv["effects"] if e.get("type") == "direct" or e["domain"] in self.ids]
        habit = [e for e in iv["effects"] if e.get("type") != "direct" and e["domain"] not in self.ids]
        levels = {did: self.values(did, self.m.I.values.get(did)) for did in {e["domain"] for e in body if e.get("type") != "direct"}}
        out = []
        for i in range(self.n):
            ov, direct = intervention_effect(dict(iv, effects=body), rng)
            d = direct
            for did, fn in ov.items():
                sp, p, x = self.m.specs[did], self._domain_draws(did)[i][0], levels[did][i]
                d += DM.f_raw(sp, p, fn(x)) - DM.f_raw(sp, p, x)
            out.append(d)
        return {"delta": out, "habit_effects": habit, "body": bool(body)}


def _peer_variance(T, sex: str, age: float, cap: float) -> float:
    """Variance of a registry term among peers (log hazard), bounded by its cap; turns r (E exp = 1) into c (E = 0)."""
    sp = T.spec
    if sp["transform"]["shape"] not in ("loglinear", "residualized"):
        return 0.0
    e = TM._eff(sp["effect"]["all_cause"])
    mo = TM.curve_moments(sp, sex, age)
    if not mo or "hr" not in e:
        return 0.0
    beta = math.log(e["hr"]) * float((sp.get("transport") or {}).get("shrink", 1.0)) / e["per"]
    return min(cap, abs(T.coef["all_cause"][0] * beta * mo[1])) ** 2


def view(sm: StateModel):
    """What lp.systems needs from the model, with the habits taken out (sleep, smoking, alcohol have no body system)."""
    m = sm.m
    I = SimpleNamespace(values={k: v for k, v in m.I.values.items() if k in sm.ids})
    pp = dict(m.pp, calibration=dict(m.pp["calibration"], gap=sm.cal["gap"]))
    return SimpleNamespace(specs={k: m.specs[k] for k in sm.ids}, I=I, pp=pp, ext=m.ext, b=m.b, age=m.age, sex=m.sex, at=m.at, as_of=m.as_of,
                           person=m.person, pheno=m.pheno, has_clock=m.has_clock, gap_mean=m.gap_mean, gap_sd=m.gap_sd,
                           year0=m.year0, birth_offset=m.birth_offset)


def system_draws(sm: StateModel) -> List[dict]:
    """The body terms in the shape lp.systems reads (parts per draw and their sum)."""
    parts = {("methylation" if k == "omics" else k): t.c for k, t in sm.terms.items()}
    keys = list(parts)
    out = []
    for row in zip(*(parts[k] for k in keys)):
        p = dict(zip(keys, row))
        out.append({"parts": p, "lr": sum(row)})
    return out


# ------------------------------------------------------------------------------------------------ pace

def trajectory(sm: StateModel, n: int = 400) -> dict:
    """Formula age at each past blood test from that date's checkup data (no omics, no device data) and the pace.

    Every snapshot uses the same random numbers, so the slope reflects the measurements and not the sampling."""
    from .engine import Model, decimal_year, parse_date, pace_summary
    m, pts = sm.m, []
    for p in m.pheno:
        d = parse_date(p["date"])
        s = StateModel(Model(m.person, m.derived, n, sm.seed, at=d, snapshot=True), n=n, seed=sm.seed, with_omics=False)
        g = s.gap()
        pts.append({"date": p["date"], "age": round(s.m.age, 1), "longpi_age": round(s.m.age + g, 1), "delta": round(g, 2),
                    "sd": round(statistics.pstdev(s.draws()) / s.b, 2), "noise_sd": m.pp["pace"]["obs_sd_years"], "t": decimal_year(d)})
    return pace_summary(m, pts)


# ------------------------------------------------------------------------------------------------ value of more data

def data_value(sm: StateModel) -> dict:
    """How much each further test would narrow the 80% interval of the formula age; same menu and fields as 1.1.x,
    body and omics tests only."""
    from .engine import _actions, _typical_blood_r, Model, q
    m, dm = sm.m, sm.m.pp["data_menu"]

    def width(replace: Dict[str, Term]) -> float:
        d = sm.draws(replace=replace)
        return (q(d, 0.9) - q(d, 0.1)) / sm.b

    def replacement(aid: str) -> Dict[str, Term]:
        if aid in ("blood_panel", "hs_crp", "blood_repeat"):
            extra = m.pp["clock"]["crp_impute_extra_var"]
            if aid == "blood_panel":
                pts = [{"t": m.year0, "gap": 0.0, "r": _typical_blood_r(m)}]
            elif aid == "hs_crp":
                pts = [dict(p, r=p["r"] - extra) if i == len(m.pheno) - 1 else p for i, p in enumerate(m.pheno)]
            else:
                r = m.pheno[-1]["r"] - (extra if m.pheno[-1].get("crp_imputed") else 0.0)
                pts = m.pheno + [{"t": m.year0, "gap": m.gap_mean, "r": r}]
            return {"clock": sm._clock(True, m.gap_posterior(pts))}
        if aid == "methylation":
            v = OM.variables(sm.par, sm.body_sd())["GrimAge2"]
            row = {"id": "GrimAge2", "layer": "methylation", "resid": 0.0}
            keep = [dict(r, resid=x) for r, x in zip(sm.omics.rows, sm.omics.resid) if r["layer"] != "methylation"]
            layer = OM.OmicsLayer(m, sm.par, sm.log_risk(), sm.b, sm.body_sd(), measured=keep + [row])
            return {"omics": sm._omics_term(layer)} if v else {}
        did = aid[4:]
        sp, v = m.specs[did], m.I.values.get(did)
        if v is None:
            nb = DM.norm_for(sp, m.sex, m.age)
            if sp["shape"] == "categorical":
                return {did: sm._domain(did, {"x": "pop:" + max(nb["p"], key=nb["p"].get), "sd": 0.0})}
            x = nb["mean"]
        else:
            x = v["x"] + (v["device"]["bias"] if v.get("device") else 0.0)
        sd = dm["after_sd"].get(did, dm["after_cv"].get(did, 0.0) * abs(x))
        return {did: sm._domain(did, {"x": float(x), "sd": sd})}

    acts = [a for a in _actions(m) if not a.id.startswith("dom:") or a.id[4:] in sm.ids]
    if sm.omics is not None and any(r["layer"] == "methylation" for r in sm.omics.rows):
        acts = [a for a in acts if a.id != "methylation"]
    w_now, items, every = width({}), [], {}
    for a in acts:
        rep = replacement(a.id)
        every.update(rep)
        spec = dm["actions"][a.id]
        key = {"未测": "label_missing", "手表估算": "label_device"}.get(a.status, "label_better" if a.id.startswith("dom:") else "label")
        w = width(rep)
        items.append({"id": a.id, "status": a.status, "label": spec.get(key) or spec.get("label") or spec.get("label_missing"),
                      "detail": spec.get("detail", ""), "effort": spec.get("effort", ""), "cost": spec.get("cost", ""),
                      "also": spec.get("also", ""), "width_after": round(w, 2), "narrows_by": round(w_now - w, 2)})
    w_all = width(every) if acts else w_now
    bare = Model({"as_of": m.as_of.isoformat(), "person": {"sex": m.sex, "age": m.age}}, {}, n_draws=sm.n, seed=sm.seed)
    d0 = StateModel(bare, n=sm.n, seed=sm.seed).draws()
    w_none = (q(d0, 0.9) - q(d0, 0.1)) / sm.b
    pct = 100.0 if w_none - w_all <= 1e-9 else min(100.0, max(0.0, 100 * (w_none - w_now) / (w_none - w_all)))
    w = m.person.get("wearables") or {}
    have = {"cgm": bool(w.get("cgm_csv")), "genetics": bool(m.person.get("genetics")),
            "imaging": bool(m.person.get("imaging")), "meals": bool(m.person.get("meals"))}
    return {"width_none": round(w_none, 2), "width_now": round(w_now, 2), "width_all": round(w_all, 2),
            "completeness_pct": round(pct), "n_draws": sm.n,
            "items": sorted([i for i in items if i["narrows_by"] >= dm["show_min_years"]], key=lambda i: -i["narrows_by"]),
            "small_items": [i["id"] for i in items if i["narrows_by"] < dm["show_min_years"]],
            "other_uses": [dict(o, use=sm.par["other_uses"].get(o["key"], o["use"]), have=have.get(o["key"], False)) for o in dm["other_uses"]]}

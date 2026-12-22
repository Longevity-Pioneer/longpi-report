"""Omics layer of the formula age (model 2): methylation clocks, proteomic age and the gut index as one increment.

Each variable j is read as its deviation from same-age, same-sex peers, minus what the blood and body measurements
already explain:

    r_j = value_j - reference_j(age, sex) - E[deviation_j | LP]        LP: log hazard of the blood/body layer

With C the covariance of the true residuals among people, D the extra variance of another laboratory or population and
u_j = beta_j sd_j^2 the strength of each residual on its own, the best linear prediction of the log hazard from the
measured set S is

    l = w' r - w'(C + D) w / 2,     w = argmin_{w >= 0}  w'(C + D) w - 2 u' w       (over S)

so clocks that repeat each other share one weight, a noisy one gets little, a weight is never negative and the average
peer has E[exp l] = 1. What S leaves unexplained of the full set stays as spread: a test nobody has done moves no
number, it only keeps the interval wide.
"""
from __future__ import annotations

import math
import random
from datetime import date, timedelta
from typing import Dict, List, Optional, Sequence, Tuple

LAYERS = ("methylation", "proteomics", "microbiome")
Z95 = 1.959964


def nonneg_weights(A: Sequence[Sequence[float]], u: Sequence[float]) -> List[float]:
    """argmin_{w >= 0} w'Aw - 2u'w by coordinate descent (A positive definite, a handful of variables)."""
    n = len(u)
    w = [max(0.0, u[i] / A[i][i]) for i in range(n)]
    for _ in range(500):
        change = 0.0
        for i in range(n):
            g = u[i] - sum(A[i][j] * w[j] for j in range(n) if j != i)
            new = max(0.0, g / A[i][i])
            change = max(change, abs(new - w[i]) * math.sqrt(A[i][i]))
            w[i] = new
        if change < 1e-12:
            break
    return w


def _quad(A: Sequence[Sequence[float]], w: Sequence[float]) -> float:
    return sum(w[i] * A[i][j] * w[j] for i in range(len(w)) for j in range(len(w)))


# ----------------------------------------------------------------------------- the variables

class Variable:
    """One omics variable with its strength given the blood/body layer (per unit of its residual)."""

    def __init__(self, vid: str, sp: dict, sd_lp: float):
        self.id, self.sp, self.layer = vid, sp, sp["layer"]
        self.name, self.unit, self.sign = sp["name_zh"], sp["unit"], int(sp.get("sign", 1))
        self.sd = float(sp["sd_resid"])
        self.offset_var = float(sp.get("s_lab", 0.0)) ** 2 + float(sp.get("s_pop", 0.0)) ** 2
        if "beta" in sp:                                  # estimated given LP (NHANES)
            self.beta, self.beta_se = float(sp["beta"]), float(sp["beta_se"])
            self.on_lp = dict(sp["on_lp"])
        else:                                             # published strength per SD, on its own
            hr, rho = sp["hr_per_sd"], float(sp["on_lp"]["rho"])
            k = float(sp.get("shrink", 1.0))
            alone, se = math.log(hr["value"]) * k, (math.log(hr["hi"]) - math.log(hr["lo"])) / (2 * Z95)
            overlap = rho * sd_lp * (1 - float(sp.get("adjusted_share", 0.0)))   # what LP says and the study did not adjust for
            given = max(0.0, (alone - overlap) / (1 - rho * rho))          # per SD of the variable, LP held fixed
            self.beta, self.beta_se = self.sign * given / float(sp["sd"]), 1.25 * se / float(sp["sd"])
            slope = self.sign * rho * float(sp["sd"]) / sd_lp
            self.on_lp = {"intercept": slope * sd_lp ** 2 / 2, "lp": slope, "age": 0.0, "male": 0.0}   # E[LP] = -sd^2/2

    @property
    def u(self) -> float:
        return self.beta * self.sd ** 2

    def expected(self, lp: float, sex: str, age: float) -> float:
        o = self.on_lp
        return o["intercept"] + o["lp"] * lp + o.get("age", 0.0) * age + o.get("male", 0.0) * (1.0 if sex == "M" else 0.0)


def variables(params: dict, sd_lp: float) -> Dict[str, Variable]:
    return {vid: Variable(vid, sp, sd_lp) for vid, sp in params["omics"]["variables"].items()}


def _pair(a: str, b: str) -> str:
    return "|".join(sorted((a, b)))


def covariance(ids: Sequence[str], vs: Dict[str, Variable], params: dict, t: float = 0.5) -> List[List[float]]:
    """Covariance of the true residuals. `t` in 0-1 picks a point inside the published or assumed range of the
    correlations between layers; correlations inside a layer are point values."""
    om = params["omics"]
    corr = {_pair(*k.split("|")): v for k, v in om["corr"].items()}
    cross = {_pair(*k.split("|")): v for k, v in om["cross_layer_corr"].items()}

    def rho(i: str, j: str) -> float:
        if i == j:
            return 1.0
        a, b = vs[i], vs[j]
        if a.layer == b.layer:
            r = corr.get(_pair(i, j), 0.3)
        else:
            lo, hi = cross.get(_pair(a.layer, b.layer), [0.0, 0.3])
            r = lo + t * (hi - lo)
        return r * a.sign * b.sign
    return [[rho(i, j) * vs[i].sd * vs[j].sd for j in ids] for i in ids]


# ----------------------------------------------------------------------------- the person's readings

def _acute_dates(m, om: dict) -> List[date]:
    """Dates around which omics samples are not read: hs-CRP above the acute limit or a blood test marked as acute."""
    from .engine import _val, parse_date
    out = []
    for l in m.person.get("labs") or []:
        crp = _val((l.get("items") or {}).get("crp")) if (l.get("items") or {}).get("crp") is not None else None
        if l.get("clock_exclude") is True or "acute_illness" in (l.get("flags") or []) or (
                isinstance(crp, (int, float)) and crp > om["acute_crp_mg_l"]):
            out.append(parse_date(l["date"]))
    return out


def readings(m, params: dict, vs: Dict[str, Variable]) -> Tuple[List[dict], List[dict]]:
    """Usable readings (one row per variable and date) and the ones left out with the reason."""
    from .engine import decimal_year, parse_date
    om = params["omics"]
    acute, window = _acute_dates(m, om), timedelta(days=om["acute_window_days"])
    rows, left = [], []
    by_type = {t.lower(): vid for vid, v in vs.items() for t in v.sp.get("clock_types", [])}
    by_code = {c: (vid, "value") for vid, v in vs.items() for c in v.sp.get("codes", [])}
    by_code.update({c: (vid, "gap") for vid, v in vs.items() for c in v.sp.get("gap_codes", [])})

    def add(vid, d, dev, value, src, flags=(), gap=False):
        if d is None:
            left.append({"id": vid, "name": vs[vid].name, "why": "没有检测日期"})
        elif d > m.at:
            return
        elif (m.at - d).days > om["max_age_years"] * 365.25:
            left.append({"id": vid, "name": vs[vid].name, "date": d.isoformat(), "why": f"检测已超过 {om['max_age_years']} 年"})
        elif "acute_illness" in flags or any(abs(d - a) <= window for a in acute):
            left.append({"id": vid, "name": vs[vid].name, "date": d.isoformat(), "why": "采样在急性炎症期前后，不计入"})
        else:
            rows.append({"id": vid, "layer": vs[vid].layer, "date": d, "dev": dev, "value": value, "source": src, "gap": gap})

    def deviation(v: Variable, x: float, age_at: float) -> float:
        a0, a1 = v.sp["ref"][m.sex]
        return x - (a0 + a1 * age_at)

    for r in m.person.get("methylation") or []:
        vid = by_type.get(str(r.get("clock_type", "")).strip().lower())
        if vid is None or r.get("bio_age") is None or not r.get("date"):
            continue
        d = parse_date(r["date"])
        age_at = float(r["chrono_age"]) if r.get("chrono_age") is not None else decimal_year(d) + m.birth_offset
        add(vid, d, deviation(vs[vid], float(r["bio_age"]), age_at), float(r["bio_age"]), r.get("vendor") or "甲基化报告")
    for code, (vid, kind) in by_code.items():
        for o in m.obs.by_code.get(code, []):
            if not isinstance(o.get("value"), (int, float)) or o.get("method") == "self_report":
                continue
            d = parse_date(o["datetime"]) if o.get("datetime") else None
            x, v = float(o["value"]), vs[vid]
            if kind == "gap":
                dev = x
            elif d is None or not v.sp.get("ref"):
                dev = x
            else:
                dev = deviation(v, x, decimal_year(d) + m.birth_offset)
            add(vid, d, dev, x, o.get("source_file") or o.get("method") or "检测报告", o.get("flags") or (), kind == "gap")
    return rows, left


def pick(rows: List[dict], vs: Dict[str, Variable], params: dict) -> List[dict]:
    """One sample per layer: the date whose set of variables carries the most information, the later one on a tie.
    Several clocks of the same sample are all used; clocks of another sample are not mixed in."""
    chosen = []
    for layer in LAYERS:
        by_date: Dict[date, Dict[str, dict]] = {}
        for r in rows:
            if r["layer"] == layer:
                by_date.setdefault(r["date"], {})[r["id"]] = r
        best = None
        for d in sorted(by_date):
            ids = sorted(by_date[d])
            C = covariance(ids, vs, params)
            A = [[C[i][j] + (vs[ids[i]].offset_var if i == j else 0.0) for j in range(len(ids))] for i in range(len(ids))]
            w = nonneg_weights(A, [vs[i].u for i in ids]) if all(vs[i].sign > 0 for i in ids) else [vs[i].u / A[k][k] for k, i in enumerate(ids)]
            info = round(sum(a * vs[i].u for a, i in zip(w, ids)), 9)
            if best is None or info >= best[0]:
                best = (info, d, ids)
        if best and best[0] > 0:
            chosen += [by_date[best[1]][i] for i in best[2]]
    return chosen


# ----------------------------------------------------------------------------- the layer

class OmicsLayer:
    """Weights and draws for the person's measured set, or for a hypothetical one (`measured` given)."""

    GRID = 5      # points of the between-layer correlation range used for the draws

    def __init__(self, m, params: dict, lp: float, b: float, sd_lp: float, measured: Optional[List[dict]] = None):
        self.params, self.b = params, b
        self.vs = variables(params, sd_lp)
        rows, self.left_out = readings(m, params, self.vs)
        self.rows = pick(rows, self.vs, params) if measured is None else measured
        self.ids = [r["id"] for r in self.rows]
        self.resid = [r.get("resid") if r.get("resid") is not None else r["dev"] - self.vs[r["id"]].expected(lp, m.sex, m.age) for r in self.rows]
        self.expected = [self.vs[i].expected(lp, m.sex, m.age) for i in self.ids]
        self.full = list(self.vs)
        self.grid = [self._weights((g + 0.5) / self.GRID) for g in range(self.GRID)]
        self.point_w = self._weights(0.5)
        self.point = sum(sum(self._capped(g["w"])) for g in self.grid) / self.GRID      # log hazard, peers' average 0
        self.mean_var = sum(g["var"] for g in self.grid) / self.GRID

    def _weights(self, t: float) -> dict:
        """Weights for the measured set, its explained variance, and what the full set would explain."""
        vs = self.vs

        def fit(ids: List[str], offset: bool) -> Tuple[List[float], float]:
            if not ids:
                return [], 0.0
            C = covariance(ids, vs, self.params, t)
            s = [vs[i].sign for i in ids]
            A = [[(C[a][c] + (vs[ids[a]].offset_var if (a == c and offset) else 0.0)) * s[a] * s[c] for c in range(len(ids))] for a in range(len(ids))]
            w = nonneg_weights(A, [vs[i].u * k for i, k in zip(ids, s)])      # signs turned so that higher is always worse
            return [x * k for x, k in zip(w, s)], _quad(A, w)
        w, var = fit(self.ids, True)
        _, var_full = fit(self.full, False)
        return {"w": w, "var": var, "rest": max(0.0, var_full - var)}

    def _capped(self, w: Sequence[float]) -> List[float]:
        """Contribution of each reading (log hazard); a layer with a cap (the gut index) is held inside it."""
        out = []
        for x, r, i in zip(w, self.resid, self.ids):
            cap = self.vs[i].sp.get("cap_years")
            v = x * r
            out.append(v if cap is None else max(-cap * self.b, min(cap * self.b, v)))
        return out

    def draws(self, n: int, rng: random.Random) -> Tuple[List[float], List[float]]:
        """Log hazard of the layer per draw: the measured part with uncertain strengths, plus the unmeasured rest.
        Returned twice: centred on the peers' average, and with the peers' average hazard at 1. The parts of the centred
        value stay in `by_layer` ("rest" = what a test nobody has done could still show)."""
        centred, risk = [], []
        self.by_layer: Dict[str, List[float]] = {k: [] for k in (*LAYERS, "rest")}
        se = [abs(self.vs[i].beta_se / self.vs[i].beta) if self.vs[i].beta else 0.0 for i in self.ids]
        for _ in range(n):
            g = self.grid[rng.randrange(self.GRID)]
            zs = [rng.gauss(0.0, 1.0) for _ in self.ids]
            f = [max(0.0, 1 + s * z) for s, z in zip(se, zs)]
            part = [v * k for v, k in zip(self._capped(g["w"]), f)]
            rest = math.sqrt(g["rest"]) * rng.gauss(0.0, 1.0)
            for layer in LAYERS:
                self.by_layer[layer].append(sum(x for x, r in zip(part, self.rows) if r["layer"] == layer))
            self.by_layer["rest"].append(rest)
            x = sum(part) + rest
            centred.append(x)
            risk.append(x - 0.5 * g["var"] - 0.5 * g["rest"])
        return centred, risk

    def summary(self) -> dict:
        b = self.b
        parts = self._capped(self.point_w["w"])
        items = [{"id": i, "layer": r["layer"], "name": self.vs[i].name, "date": r["date"].isoformat() if r.get("date") else None,
                  "value": r.get("value"), "unit": self.vs[i].unit, "source": r.get("source"), "deviation": round(r["dev"], 3) if r.get("dev") is not None else None,
                  "expected_deviation": round(e, 3), "residual": round(x, 3), "weight_years_per_unit": round(w / b, 4), "years": round(p / b, 2),
                  "basis": self.vs[i].sp["basis"], **({"gap": True} if r.get("gap") else {})}
                 for i, r, e, x, w, p in zip(self.ids, self.rows, self.expected, self.resid, self.point_w["w"], parts)]
        layers = {}
        for layer in LAYERS:
            mine = [x for x in items if x["layer"] == layer]
            layers[layer] = {"measured": bool(mine), "years": round(sum(x["years"] for x in mine), 2) if mine else None}
        return {"items": items, "layers": layers, "left_out": self.left_out, "explained_sd_years": round(math.sqrt(self.point_w["var"]) / b, 2),
                "unmeasured_sd_years": round(math.sqrt(self.point_w["rest"]) / b, 2)}

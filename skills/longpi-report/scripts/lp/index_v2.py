"""120 Index of model 2: how the body stands today, then what is being done and what was inherited, over the years ahead.

    hazard of the person at age x = hazard of the peers at x  *  M(x)          (frailty fades the ratio at high ages)
    M(x) = R_body * habits(x) * genes(x) * environment                         1 = the typical body, the average habits

  R_body     exp(b (LongPi Age - age)), constant as in 1.1.x: a body as old as its years scores exactly 100, and a
             further normal test moves neither number
  habits     smoking grows with the years smoked and fades after stopping, for the person and for the peers they are
             compared with; drinking and sleep act at their present strength while they last and fade after a change;
             exercise and up-to-date screening count from the first day
  genes      1 + sum_d share_d(x) (RR_d - 1): a disease's relative risk weighted by its share of all deaths at that age

The index looks at three stretches of the future (10 years, 30 years, to age 120). Within a stretch the changing M(x) is
replaced by the constant ratio that gives the same expected risk, and that ratio is read on the 1.1.x scale
100 + 10 log10(P_you(120) / P_peers(120)); a ratio that does not change therefore scores exactly as before. The index is
the mean of the three. It is given twice: going on as now, and changing the habits that can be changed today.

Part of a habit is already visible in the measured body (`expressed_share`); that part is taken off here, once.
"""
from __future__ import annotations

import copy
import math
import re
import statistics
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import domains as DM, mortality as M, terms as TM
from .state_age import StateModel, scaled

MILESTONES = (80, 90, 100, 110, 120)


class Factor:
    """One multiplier over the years ahead: per draw a list over the grid, going on as now and after changing today."""

    def __init__(self, fid: str, name: str, kind: str, now: List[List[float]], change: Optional[List[List[float]]] = None,
                 known: bool = True, current: str = "", target: str = "", notes: Optional[List[str]] = None, **extra):
        self.id, self.name, self.kind, self.known = fid, name, kind, known
        self.now, self.changed = now, change
        self.current, self.target, self.notes, self.extra = current, target, notes or [], extra
        self.mean_now = _mean(now) if known else [1.0] * len(now[0])
        self.mean_change = _mean(change) if change is not None else self.mean_now

    def path(self, change: bool) -> List[List[float]]:
        return self.changed if (change and self.changed is not None) else self.now


def _mean(rows: List[List[float]]) -> List[float]:
    n = len(rows)
    return [sum(c) / n for c in zip(*rows)]


def smoking_history(person: dict, at_year: float, age: float, par: dict) -> dict:
    """Years smoked and years since stopping, from the questionnaire. What was not answered is estimated and said so."""
    from .engine import decimal_year, parse_date
    sm = (person.get("lifestyle") or {}).get("smoking") or {}
    st, notes = sm.get("status"), []
    birth = at_year - age

    def when(day_key: str, year_key: str) -> Optional[float]:
        if sm.get(day_key):
            return decimal_year(parse_date(sm[day_key]))
        y = sm.get(year_key)
        if y is None:
            return None
        return (float(y) + min(float(y) + 1.0, at_year)) / 2        # only the year is known: the middle of what has passed of it
    if st not in ("former", "current"):
        return {"status": st, "years": 0.0, "since_quit": None, "notes": notes}
    quit_at = when("quit", "quit_year") if st == "former" else None
    start = when("start", "start_year")
    if start is None:
        start = birth + min(par["assumed_start_age"], max(0.0, age - 1.0))
        notes.append(f"没有开始吸烟的年份，按 {par['assumed_start_age']} 岁开始估算")
    if st == "former" and quit_at is None:
        return {"status": st, "years": None, "since_quit": None, "notes": ["没有戒烟的年份，按已戒烟人群的平均水平计"]}
    end = at_year if st == "current" else min(quit_at, at_year)
    n = sm.get("cigs_per_day")
    if n is None:
        notes.append("没有每天支数，按平均水平计")
    return {"status": st, "years": max(0.0, end - start), "since_quit": None if st == "current" else max(0.0, at_year - quit_at),
            "cigs": n, "notes": notes}


def _plain(note: str) -> str:
    """The two discounts of a registry term (terms.py) in words the person can read."""
    share = f"{float(re.search(r'按 ([0-9.]+) 计', note).group(1)) * 100:.0f}%"
    return f"体能、血压等检测已经反映了其中一部分，按 {share} 计入" if "中介" in note else f"依据自述估计，按 {share} 计入"


class IndexModel:
    def __init__(self, sm: StateModel, n: int = 400, body_shift: float = 0.0):
        """`body_shift` moves the body part on the log-hazard scale: b times the years the host model moved the age by."""
        self.sm, self.m, self.b, self.par = sm, sm.m, sm.b, sm.par
        self.spec, self.hab = sm.par["index"], sm.par["habits"]
        m = self.m
        step = max(1, sm.n // n)
        self.pick = list(range(0, sm.n, step))[:n]
        self.n = len(self.pick)
        self.ages = m.ages
        self.mid = [(a + b) / 2 for a, b in zip(self.ages, self.ages[1:])]
        self.dt = [x - m.age for x in self.mid]
        s2, rng = m.pp["frailty"]["s2"], sm.rng("frailty")
        self.s2_mean = s2["value"]
        self.s2 = [min(max(rng.gauss(s2["value"], s2["sd"]), 0.06), 0.35) for _ in range(self.n)]
        self.weights = m.pp["scenarios"]["weights"]
        self._dh: Dict[Tuple[str, float], List[float]] = {}
        c, gap = sm.draws("c"), sm.gap() * self.b
        flat = lambda x: [x] * len(self.mid)
        self.body = Factor("body", "身体现状", "body", [flat(math.exp(c[i] + body_shift)) for i in self.pick])
        self.body.mean_now = self.body.mean_change = flat(math.exp(gap + body_shift))
        self.to_table = math.exp(sm.log_risk() - gap)            # typical peer -> average peer, for absolute probabilities
        self.factors: List[Factor] = [self.body, self._smoking(), self._alcohol(), self._sleep(), *self._registry_habits(), *self._genes(),
                                      *self._environment()]
        self.boost: List[float] = [1.0] * len(self.mid)          # set by join_host: the host model's view of the next 20 years

    # ------------------------------------------------------------------------------------------------ expressed share
    def _expressed(self, habit: str) -> float:
        """Part of the habit's excess that today's measurements already show (0 when they were not taken)."""
        sh = self.hab["expressed_share"][habit]
        meth = self.sm.omics is not None and any(r["layer"] == "methylation" for r in self.sm.omics.rows)
        return min(0.9, (sh["clock"] if self.m.has_clock else 0.0) + (sh["methylation"] if meth else 0.0))

    # ------------------------------------------------------------------------------------------------ smoking
    def _smoking(self) -> Factor:
        m, par = self.m, self.hab["smoking"]
        sp, rng = m.specs["smoking"], self.sm.rng("smoking")
        h = smoking_history(m.person, m.year0, m.age, par)
        known, seen = h["status"] is not None, self._expressed("smoking")
        mix = [DM.norm_for(sp, m.sex, x)["p"] for x in self.mid]      # never / former / current among peers at each age ahead
        amount = 1.0
        if h.get("cigs") is not None:
            amount = next(r["f"] for r in par["amount_factor"] if float(h["cigs"]) <= r["max"])
        now, change = [], []
        for _ in range(self.n):
            p = DM.draw_params(sp, rng, m.region)
            power = max(0.8, rng.gauss(par["duration_power"]["value"], par["duration_power"]["sd"]))
            hl = par["half_life_years"]
            half = rng.triangular(hl["lo"], hl["hi"], hl["value"])
            keep = rng.uniform(*par["residual_share"])
            u, share = rng.random(), seen if known else 0.0
            quitters = math.exp(p["log_rr_pop"]["former"]) - 1

            def excess(years: float, full: float) -> float:
                return full * (min(max(years, 0.0), par["max_years"]) / par["reference_years"]) ** power

            # peers follow the same rule: those who smoke started at the usual age and go on
            smokers = [excess(x - par["assumed_start_age"], math.exp(p["log_rr_pop"]["current"]) - 1) for x in self.mid]
            norm = [1 + (q["former"] * quitters + q["current"] * e) * (1 - share) for q, e in zip(mix, smokers)]
            full = (math.exp(p["log_rr"]["current"]) - 1) * amount

            def curve(stop_now: bool) -> List[float]:
                if not known:                                        # one peer drawn at random; the spread stays in the interval
                    q0 = mix[0]
                    lvl = "never" if u <= q0["never"] else ("former" if u <= q0["never"] + q0["former"] else "current")
                    e = {"never": [0.0] * len(self.mid), "former": [quitters] * len(self.mid), "current": smokers}[lvl]
                    return [(1 + a) / b for a, b in zip(e, norm)]
                if h["status"] == "never":
                    return [1 / b for b in norm]
                if h["years"] is None:
                    return [(1 + quitters * (1 - share)) / b for b in norm]
                stays = keep * min(1.0, h["years"] / par["residual_full_years"])
                smokes = h["status"] == "current" and not stop_now
                fade = lambda t: stays + (1 - stays) * 0.5 ** (t / half)
                t0 = h["since_quit"] or 0.0
                today = excess(h["years"], full) * (1.0 if h["status"] == "current" else fade(t0))
                out = []
                for t, b in zip(self.dt, norm):
                    e = excess(h["years"] + t, full) if smokes else excess(h["years"], full) * fade(t0 + t)
                    out.append((1 + e - share * min(e, today)) / b)
                return out
            now.append(curve(False))
            if h["status"] == "current":
                change.append(curve(True))
        yrs = h.get("years")
        words = {None: "", "never": "从不吸烟", "current": f"目前吸烟，约 {_span(yrs)}", "former": "已戒烟" if yrs is None else
                 f"吸了约 {_span(yrs)}，已戒 {_span(h['since_quit'])}"}[h["status"]]
        since = h.get("since_quit")
        return Factor("smoking", "吸烟", "habit", now, change or None, known, words, "今天开始戒烟" if change else "", h["notes"],
                      expressed_share=round(seen, 2) if known else None, years_smoked=None if yrs is None or not known else round(yrs, 1),
                      years_since_quit=None if since is None else round(since, 1))

    # ------------------------------------------------------------------------------------------------ alcohol, sleep
    def _level(self, did: str, x: Optional[dict]) -> Tuple[List[List[float]], List[tuple]]:
        """Constant-strength habit at its present level: curves and the per-draw parameters for a later change."""
        m, sp, rng, known = self.m, self.m.specs[did], self.sm.rng(did), x is not None
        cf = m.pp["calibration"][m.coef_set][did]
        share = self._expressed(did) if known else 0.0
        rows, pars = [], []
        for _ in range(self.n):
            p = scaled(DM.draw_params(sp, rng, m.region), max(0.0, rng.gauss(cf["value"], cf["sd"])) * (1 - share))
            norm = DM.log_mean_exp_pop(sp, p, m.sex, m.age)
            z = rng.gauss(0.0, 1.0)
            if known:
                level = float(x["x"]) + (x["sd"] or 0.0) * z + (x["device"]["bias"] if x.get("device") else 0.0)
            else:
                level = DM.draw_from_population(sp, m.sex, m.age, rng)
            rows.append([math.exp(DM.f_raw(sp, p, level) - norm)] * len(self.mid))
            pars.append((p, norm, level))
        return rows, pars

    def _moved(self, did: str, pars: List[tuple], new: Callable[[float], float]) -> List[List[float]]:
        """The habit moved today from its level to new(level): the difference fades with the half-life."""
        sp, half = self.m.specs[did], self.hab[did]["half_life_years"]
        out = []
        for p, norm, x in pars:
            a, b = DM.f_raw(sp, p, x), DM.f_raw(sp, p, new(x))
            out.append([math.exp(b + (a - b) * 0.5 ** (t / half) - norm) for t in self.dt])
        return out

    def _alcohol(self) -> Factor:
        v, par = self.m.I.values.get("alcohol"), self.hab["alcohol"]
        now, self._alcohol_pars = self._level("alcohol", v)
        cut = v is not None and v["x"] > par["target"]
        change = self._moved("alcohol", self._alcohol_pars, lambda x: min(x, par["target"])) if cut else None
        return Factor("alcohol", "饮酒", "habit", now, change, v is not None, "" if v is None else f"每周约 {v['x']:.0f} 克酒精",
                      par["target_zh"] if cut else "", [])

    def _sleep(self) -> Factor:
        v, par = self.m.I.values.get("sleep"), self.hab["sleep"]
        now, self._sleep_pars = self._level("sleep", v)
        lo, hi = par["target_lo"], par["target_hi"]
        off = v is not None and not lo <= v["x"] <= hi
        change = self._moved("sleep", self._sleep_pars, lambda x: min(max(x, lo), hi)) if off else None
        seen = self._expressed("sleep")
        return Factor("sleep", "睡眠", "habit", now, change, v is not None, "" if v is None else f"每晚约 {v['x']:.1f} 小时",
                      par["target_zh"] if off else "", [], expressed_share=round(seen, 2) if v is not None else None)

    # ------------------------------------------------------------------------------------------------ exercise, screening
    def _registry_habits(self) -> List[Factor]:
        """Exercise and guideline screening from the registry, counted from the first day (no minimum number of weeks)."""
        m, ext, out = self.m, self.m.ext, []
        have = {T.id: T for T in ext.terms}
        cap = ext.bcap_single
        lim = lambda x: max(-cap, min(cap, x))
        for sp in TM.RG.ext_terms(ext.reg):
            if sp["kind"] != "behavior":
                continue
            T0, rng = have.get(sp["id"]), self.sm.rng(sp["id"])
            coef = float((sp.get("overlap") or {}).get("coef", 1.0))
            med = (sp.get("overlap") or {}).get("mediated_by") or {}
            coef *= max(0.0, 1 - sum(v for k, v in med.items() if TM._mediator_measured(k, m)))
            flat = lambda x: [math.exp(lim(x))] * len(self.mid)
            if sp.get("screening"):
                st = TM._screening_state(sp, m, None)
                if not st["eligible"]:
                    continue
                done = T0 is not None and T0.status == "counted"
                share = TM.screening_share(ext.reg, sp["screening"]["disease_id"], m.sex, m.age)
                u, rr = TM.screening_uptake(sp, m.sex, m.age), sp["screening"]["mortality_rr"]
                tr = sp.get("transport") or {}
                mean = math.log(rr["hr"]) * float(tr.get("shrink", 1.0))
                sd = TM._se(rr, float(tr.get("sd_inflate", 1.0)))
                yes, no = [], []
                for _ in range(self.n):
                    red = coef * share * (1 - math.exp(rng.gauss(mean, sd)))
                    peers = math.log(max(1e-6, 1 - u * red))
                    yes.append(flat(math.log(max(1e-6, 1 - red)) - peers))
                    no.append(flat(-peers))
                known = done or (T0 is not None)
                out.append(Factor(sp["id"], sp["name_zh"], "screening", yes if done else no, None if done else yes, known,
                                  "已按期完成" if done else ("已过期" if known else ""), "" if done else "按指南完成一次", []))
                continue
            bh = sp.get("behavior") or {}
            tgt = bh.get("target")
            T = copy.copy(T0) if T0 is not None and T0.level is not None and T0.status in ("counted", "not_sustained") else None
            notes: List[str] = []
            if T is not None and T.status == "not_sustained":
                T.coef, T.notes = {}, []
                TM._finish_coef(T, sp, m, m.obs.rows(sp["input"]["code"])[-1])
            if T is not None and "all_cause" not in T.coef:
                T = None
            now, change, better = [], [], False
            cm, cs = T.coef["all_cause"] if T is not None else (coef, float((sp.get("overlap") or {}).get("coef_sd", 0.0)))
            p0 = TM.draw_effect(sp, "all_cause", None)
            if tgt is not None:
                better = T is None or TM.normalised(sp, p0, tgt, m.sex, m.age, cm) < TM.normalised(sp, p0, T.level, m.sex, m.age, cm) - 1e-9
            for _ in range(self.n):
                eff, c = TM.draw_effect(sp, "all_cause", rng), min(1.0, max(0.0, rng.gauss(cm, cs)))
                z = rng.gauss(0.0, 1.0)
                if T is None:
                    now.append([1.0] * len(self.mid))
                else:
                    now.append(flat(TM.normalised(sp, eff, max(0.0, T.level + (T.level_sd or 0.0) * z), m.sex, m.age, c)))
                if better:
                    change.append(flat(TM.normalised(sp, eff, tgt, m.sex, m.age, c)))
            if T is not None:
                notes = [_plain(x) for x in T.notes if x.startswith(("自述行为", "中介指标"))]
            unit = {"ext.mvpa": "每周 {} 分钟", "ext.resistance": "每周 {} 次"}.get(sp["id"], "{} " + str(sp["input"].get("unit") or ""))
            words = lambda x: unit.format(f"{x:.0f}" if sp["id"] == "ext.mvpa" else f"{x:.1f}".removesuffix(".0"))
            out.append(Factor(sp["id"], sp["name_zh"], "habit", now, change if better else None, T is not None,
                              "" if T is None else words(T.level), words(tgt) if better else "", notes))
        return out

    # ------------------------------------------------------------------------------------------------ genes, environment
    def _genes(self) -> List[Factor]:
        m, ext = self.m, self.m.ext
        terms = [T for T in ext.counted if T.kind == "genetic" and any(oc in T.coef for oc in ext.reg["outcomes"])]
        used = sorted({oc for T in terms for oc in T.coef if ((ext.reg["outcomes"].get(oc) or {}).get("mortality_share") or {}).get("by_sex_age")
                       and ext.reg["outcomes"][oc].get("sex", "both") in ("both", m.sex)})
        if not used:
            return []
        shares = {oc: [TM.screening_share(ext.reg, oc, m.sex, x) for x in self.mid] for oc in used}
        cap, rng = self.par["genes"]["cap_abs_log_hr"], self.sm.rng("genes")
        rows = []
        for _ in range(self.n):
            th, tot = ext.draw(rng), [1.0] * len(self.mid)
            for oc in used:
                rr = math.exp(sum(ext.contribution(T, th, oc) for T in terms if oc in T.coef))
                tot = [x + s * (rr - 1) for x, s in zip(tot, shares[oc])]
            rows.append([math.exp(max(-cap, min(cap, math.log(max(1e-6, x))))) for x in tot])
        shown = [T for T in terms if any(oc in used for oc in T.coef)]
        return [Factor("genes", "基因与家族史", "gene", rows, None, True, f"{len(shown)} 项", "", [],
                       terms=[{"id": T.id, "name": T.spec["name_zh"], "value": T.value if T.level is None else round(T.level, 2),
                               "disclosure": T.spec.get("disclosure", "standard")} for T in shown])]

    def _environment(self) -> List[Factor]:
        sp = self.par["environment"]["pm25"]
        obs = [o for o in self.m.obs.rows(sp["code"]) if isinstance(o.get("value"), (int, float))]
        if not obs:
            return []
        x = min(max(float(sorted(obs, key=lambda o: o.get("datetime") or "")[-1]["value"]), sp["clip"][0]), sp["clip"][1])
        hr, rng = sp["hr"], self.sm.rng("environment")
        se = (math.log(hr["hi"]) - math.log(hr["lo"])) / (2 * 1.959964)
        rows = [[math.exp(rng.gauss(math.log(hr["value"]), se) / hr["per"] * (x - sp["reference"]))] * len(self.mid) for _ in range(self.n)]
        return [Factor("pm25", "空气污染 PM2.5", "environment", rows, None, True, f"年均 {x:.0f} 微克/立方米", "", [])]

    # ------------------------------------------------------------------------------------------------ scores
    def _dH(self, k: str, s2: float) -> List[float]:
        key = (k, round(s2, 9))
        if key not in self._dh:
            H = [((max(s, 1e-300) ** -s2) - 1) / s2 for s in self.m.s_ref[k]]
            self._dh[key] = [b - a for a, b in zip(H, H[1:])]
        return self._dh[key]

    def windows(self) -> List[dict]:
        m = self.m
        return [dict(w, end=min(120.0, m.age + w["years"]) if "years" in w else float(w["to_age"])) for w in self.spec["windows"]]

    def _score(self, k: str, R: float, s2: float) -> float:
        """100 + 10 log10(P_you(120) / P_peers(120)) for a constant ratio (the 1.1.x definition, closed form)."""
        if self.ages[0] >= 120:
            return 100.0
        s = max(M.at_age(self.ages, self.m.s_ref[k], 120), 1e-300)
        return 100 + 10 * math.log10(max((1 + R * (s ** -s2 - 1)) ** (-1 / s2), 1e-300) / s)

    def score(self, mult: Sequence[float], s2: float) -> dict:
        """Index of one multiplier path: per stretch of the future, per scenario, and overall."""
        by_w, by_k = {}, {k: 0.0 for k in self.weights}
        for w in self.windows():
            tot = 0.0
            for k, wk in self.weights.items():
                num = den = 0.0
                for x, dh, a, b in zip(mult, self._dH(k, s2), self.ages, self.ages[1:]):
                    if a >= w["end"]:
                        break
                    part = dh * min(1.0, (w["end"] - a) / (b - a))
                    num += x * part
                    den += part
                v = self._score(k, num / den if den > 0 else mult[0], s2)
                tot += wk * v
                by_k[k] += self.spec["weights"][w["id"]] * v
            by_w[w["id"]] = tot
        return {"windows": by_w, "scenarios": by_k, "total": sum(self.spec["weights"][w] * v for w, v in by_w.items())}

    def path(self, change: Optional[set] = None, neutral: Optional[set] = None, every: bool = False, extra: float = 1.0,
             swap: Optional[Dict[str, List[float]]] = None) -> List[float]:
        """Expected multiplier over the grid. change: ids of the habits changed today; neutral: ids set to the peers' average."""
        out = [extra * x for x in self.boost]
        for f in self.factors:
            if neutral and f.id in neutral:
                continue
            c = (swap or {}).get(f.id) or (f.mean_change if (every or (change and f.id in change)) else f.mean_now)
            out = [a * b for a, b in zip(out, c)]
        return out

    def draw_path(self, i: int, every: bool) -> List[float]:
        out = list(self.boost)
        for f in self.factors:
            out = [a * b for a, b in zip(out, f.path(every)[i])]
        return out

    def survival(self, mult: Sequence[float], k: str, s2: float) -> List[float]:
        """Survival curve of the person. The life table averages over peers, some of them seriously ill, so the typical
        peer (body = 100 in the index) lives a little longer than the table: `to_table` puts that difference back."""
        acc, out = 0.0, [1.0]
        for x, dh in zip(mult, self._dH(k, s2)):
            acc += self.to_table * x * dh
            out.append((1 + s2 * acc) ** (-1 / s2))
        return out

    # ------------------------------------------------------------------------------------------------ the host model
    def join_host(self, percent: float) -> dict:
        """Move the first `index_years` toward the host model's 20-year risk by w_index, on the log-ratio scale. Later
        years keep the formula: there are no follow-up data to check a longer prediction against."""
        from .host_llm import implied_ratio
        h, k, s2 = self.par["host_llm"], self.m.scen["central"], self.s2_mean
        end = self.m.age + h["index_years"]
        p_formula = 1 - M.at_age(self.ages, self.survival(self.path(), k, s2), end)
        s_ref = M.at_age(self.ages, self.m.s_ref[k], end)
        lo, hi = h["rr20_range"]
        r_formula = implied_ratio(p_formula, s_ref, s2)
        r_host = min(hi, max(lo, implied_ratio(percent / 100.0, s_ref, s2)))
        move = h["w_index"] * (math.log(r_host) - math.log(r_formula))
        self.boost = [math.exp(move) if t <= h["index_years"] else 1.0 for t in self.dt]
        return {"weight": h["w_index"], "years": h["index_years"], "risk_formula": round(100 * p_formula, 2), "risk_host": round(percent, 2),
                "risk_peers": round(100 * (1 - s_ref), 2), "ratio_formula": round(r_formula, 3), "ratio_host": round(r_host, 3),
                "ratio_joined": round(r_formula * math.exp(move), 3)}

    # ------------------------------------------------------------------------------------------------ interventions
    def habit_path(self, iv: dict, effects: List[dict]) -> Dict[str, List[float]]:
        """Expected curves of the habits a plan changes, with the plan's share of people who keep to it."""
        from .engine import intervention_effect
        rng, out = self.sm.rng("iv-habit:" + iv["id"]), {}
        for did in {e["domain"] for e in effects}:
            f = next(x for x in self.factors if x.id == did)
            rows = []
            pars = {"alcohol": self._alcohol_pars, "sleep": self._sleep_pars}.get(did)
            for i in range(self.n):
                ov, _ = intervention_effect(dict(iv, effects=[e for e in effects if e["domain"] == did]), rng)
                if did not in ov:
                    rows.append(f.now[i])
                elif did == "smoking":
                    rows.append((f.changed or f.now)[i])
                else:
                    rows.append(self._moved(did, [pars[i]], ov[did])[0])
            out[did] = _mean(rows)
        return out


def _span(years: Optional[float]) -> str:
    if years is None:
        return ""
    if years < 1:
        return f"{max(1, round(years * 12))} 个月"
    return f"{years:.0f} 年"


def compute(ix: IndexModel) -> dict:
    """The index120 block: 1.1.x fields (so every reader keeps working) plus the three stretches and the two scores."""
    from .engine import q, summ
    m, s2 = ix.m, ix.s2_mean
    now, changed = ix.score(ix.path(), s2), ix.score(ix.path(every=True), s2)
    d_now = [ix.score(ix.draw_path(i, False), ix.s2[i]) for i in range(ix.n)]
    d_chg = [ix.score(ix.draw_path(i, True), ix.s2[i]) for i in range(ix.n)]
    others = {f.id for f in ix.factors if f.id != "body"}
    body_only = ix.score(ix.path(neutral=others), s2)["total"]
    windows = [{"id": w["id"], "name": w["name_zh"], "to_age": round(w["end"], 1), "weight": round(ix.spec["weights"][w["id"]], 4),
                "index": summ([d["windows"][w["id"]] for d in d_now], 1, now["windows"][w["id"]]),
                "index_if_changed": summ([d["windows"][w["id"]] for d in d_chg], 1, changed["windows"][w["id"]])} for w in ix.windows()]
    rows, gains = [], []
    for f in ix.factors:
        if f.id == "body":
            continue
        without = ix.score(ix.path(neutral={f.id}), s2)["total"]
        gain = ix.score(ix.path(change={f.id}), s2)["total"] - now["total"] if f.changed is not None else None
        row = {"id": f.id, "name": f.name, "kind": f.kind, "answered": f.known, "current": f.current, "target": f.target, "notes": f.notes,
               "points": round(now["total"] - without, 2) if f.known else None,
               "points_if_changed": None if gain is None else round(gain, 2),
               "hr_now": round(f.mean_now[0], 3) if f.known else None, "hr_in_30_years": round(_at(ix, f.mean_now, 30), 3) if f.known else None}
        row.update({k: v for k, v in f.extra.items() if v is not None})
        rows.append(row)
        if gain is not None and gain > 0.05:
            gains.append({"id": f.id, "name": f.name, "target": f.target, "target_source": None, "current": f.current or None,
                          "points_if_adopted": round(gain, 2), "screening": f.kind == "screening", "status": "changeable", "why_not_now": None,
                          "min_weeks": None, "evidence_grade": None})
    rows.sort(key=lambda r: -abs(r["points"] or 0.0))
    gains.sort(key=lambda r: -r["points_if_adopted"])
    path, scen = ix.path(), {}
    for k, sc in m.scen["defs"].items():
        curve = ix.survival(path, k, s2)
        dd = [ix.survival(ix.draw_path(i, False), k, ix.s2[i]) for i in range(ix.n)]
        ref = m.s_ref[k]
        at = lambda s, x: M.at_age(ix.ages, s, x)
        scen[k] = {"name": sc["name_zh"], "desc": sc["desc_zh"], "index": summ([d["scenarios"][k] for d in d_now], 1, now["scenarios"][k]),
                   "p120": summ([at(s, 120) for s in dd], 14, at(curve, 120)),
                   "milestones": {str(x): summ([at(s, x) for s in dd], 6, at(curve, x)) for x in MILESTONES},
                   "ref_milestones": {str(x): at(ref, x) for x in MILESTONES},
                   "life_exp": summ([M.life_expectancy(ix.ages, s) for s in dd], 1, M.life_expectancy(ix.ages, curve)),
                   "ref_life_exp": round(M.life_expectancy(ix.ages, ref), 1),
                   "curve": {"ages": [round(a, 1) for a in ix.ages], "median": [round(x, 10) for x in curve],
                             "p10": [round(q([s[j] for s in dd], 0.1), 10) for j in range(len(ix.ages))],
                             "p90": [round(q([s[j] for s in dd], 0.9), 10) for j in range(len(ix.ages))], "ref": [round(x, 10) for x in ref]}}
    total = summ([d["total"] for d in d_now], 1, now["total"])
    return {"model": 2, "scenarios": scen, "weights": dict(ix.weights), "weighted_index": total, "central": m.scen["central"],
            "windows": windows, "if_changed": summ([d["total"] for d in d_chg], 1, changed["total"]),
            "factors": rows,
            "behavior": {"state_index": round(body_only, 1), "total_index": total, "behavior_points": round(now["total"] - body_only, 1),
                         "behaviors": [{"id": r["id"], "name": r["name"], "points": r["points"], "hr": r["hr_now"], "level": None, "value": r["current"],
                                        "notes": r["notes"], "screening": r["kind"] == "screening"} for r in rows if r["answered"]],
                         "how_to_gain": gains[:8], "guardrail": {"single_cap_log_hr": m.ext.bcap_single},
                         "note": "120 Index 从身体现状出发，再计入习惯、基因和环境对未来 10 年、30 年和到 120 岁的影响，三段取平均；"
                                 "吸烟随烟龄累积，戒烟后逐渐消退"}}


def _at(ix: IndexModel, curve: Sequence[float], years: float) -> float:
    i = min(range(len(ix.dt)), key=lambda j: abs(ix.dt[j] - years))
    return curve[i]


def interventions(ix: IndexModel, ivs: List[dict], core: List[dict]) -> List[dict]:
    """Every applicable plan: what it does to the body (LongPi Age) and to the 120 Index, on the 1.1.x fields."""
    from .engine import summ
    m, sm, b, s2 = ix.m, ix.sm, ix.b, ix.s2_mean
    thr, central, cp = m.pp["benefit_threshold_years"], m.scen["central"], m.pp["core_plan"]
    base, c0 = ix.path(), sm.draws("c")
    e0 = statistics.fmean(math.exp(x) for x in c0)
    s0 = ix.score(base, s2)["scenarios"][central]
    le0 = M.life_expectancy(ix.ages, ix.survival(base, central, s2))
    parts = {iv["id"]: sm.intervention(iv) for iv in ivs}
    rows, out = [(iv, [iv]) for iv in ivs], []
    if core:
        rows.append(({"id": "core", "name_zh": cp["name_zh"], "domain": "综合", "evidence": cp["evidence"], "evidence_note_zh": cp["evidence_note_zh"],
                      "verify_zh": cp["verify_zh"], "verify_weeks": 12, "adherence": None, "medical": False, "safety_zh": "", "modifiers": [],
                      "sources": []}, core))
    for iv, members in rows:
        quant = iv["evidence"] in ("A", "B", "C") and iv["id"] != "nmn"
        row = {"id": iv["id"], "name": iv["name_zh"], "domain": iv["domain"], "evidence": iv["evidence"], "evidence_note": iv["evidence_note_zh"],
               "modifiers": iv.get("modifiers", []), "verify": iv["verify_zh"], "verify_weeks": iv.get("verify_weeks"), "safety": iv.get("safety_zh", ""),
               "medical": iv.get("medical", False), "adherence": iv.get("adherence"), "quantified": quant, "sources": iv.get("sources", []),
               "d_longpi_age": None, "p_benefit": None, "d_index_central": None, "d_life_exp_central": None, "acts_on": None}
        if quant:
            delta = [sum(x) for x in zip(*(parts[x["id"]]["delta"] for x in members))]
            habits: Dict[str, List[float]] = {}
            for x in members:
                habits.update(ix.habit_path(x, parts[x["id"]]["habit_effects"]))
            body = any(parts[x["id"]]["body"] for x in members)
            yrs = [x / b for x in delta]
            ratio = statistics.fmean(math.exp(a + d) for a, d in zip(c0, delta)) / e0
            path = ix.path(extra=ratio, swap=habits)
            d_index = ix.score(path, s2)["scenarios"][central] - s0
            row.update({"d_longpi_age": summ(yrs, 2, statistics.fmean(yrs)) if body else {"median": 0.0, "p10": 0.0, "p90": 0.0},
                        "p_benefit": round(sum(1 for x in yrs if x <= -thr) / len(yrs), 2) if body else 0.0,
                        "d_index_central": {"median": round(d_index, 1)},
                        "d_life_exp_central": round(M.life_expectancy(ix.ages, ix.survival(path, central, s2)) - le0, 2),
                        "acts_on": "body_and_habits" if (body and habits) else ("body" if body else "habits")})
            if iv["id"] != "core" and body and row["d_longpi_age"]["median"] > -0.05 and row["p_benefit"] < 0.2:
                row["small_effect"] = True
        out.append(row)
    return out

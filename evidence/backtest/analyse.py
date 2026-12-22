#!/usr/bin/env python3
"""The weight of the host model, by the rules fixed in PROTOCOL.md before anybody saw an answer.

Usage: analyse.py <out_dir of prepare.py> <answers.jsonl> <skill_dir> <result.json> [--partial]
       analyse.py --selftest      the same rules on invented people and answers of known quality
       analyse.py --power         how often the first rule finds a weight that is really there

    joined age  G = F + w (L - F)      F the formula, L the host model's answer
    risk        exp( b G + sex )       b the rise of the hazard per year of age, from other people

With b fixed, w is the Cox coefficient of b (L - F) next to the offset b F.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import coxfast  # noqa: E402

BOOT, SEED, FOLDS = 1000, 20261223, 5
STEP, CAP_BASIC, CAP_UNREAD, SHARE, STABLE_YEARS = 0.05, 0.30, 0.50, 0.50, 0.5
MEDIAN5 = 0.5355                     # SD of the median of five draws, in SDs of one draw (normal)
# The layers of data/params_v2.json whose weight each arm decides; a layer whose arm fails or was not run counts as basic.
LAYERS = {"omics": ["epigenetic", "proteomic", "metabolomic", "microbiome"], "disease": ["imaging", "disease"]}


# ----------------------------------------------------------------------------------------------- the statistics

class Sample:
    """People with a formula age `f` and an answer `l`; every statistic can be asked for a bootstrap sample."""

    def __init__(self, p: pd.DataFrame, f: np.ndarray, l: np.ndarray, b: float):
        self.t, self.e, self.male = p.years.values, p.died.values, p.male.values.astype(float)
        self.fold, self.f, self.l, self.b = p.fold.values, np.asarray(f, float), np.asarray(l, float), b

    def weight(self, i) -> tuple:
        X = np.column_stack([self.b * (self.l - self.f)[i], self.male[i]])
        c, V, _ = coxfast.Risk(self.t[i], self.e[i]).fit(X, offset=self.b * self.f[i])
        return float(c[0]), float(np.sqrt(V[0, 0])), float(c[1])

    def fit(self, age, i) -> float:
        """Log likelihood of an age as it stands (slope b), with the effect of sex fitted."""
        return coxfast.Risk(self.t[i], self.e[i]).fit(self.male[i][:, None], offset=self.b * age[i])[2]

    def gain(self, i, cap: float) -> float:
        """Cross-validated: w and sex from four folds, log likelihood of the fifth, joined minus formula alone."""
        out = 0.0
        for k in range(FOLDS):
            tr, te = i[self.fold[i] != k], i[self.fold[i] == k]
            g = self.f + min(max(self.weight(tr)[0], 0.0), cap) * (self.l - self.f)
            train, test = (coxfast.Risk(self.t[x], self.e[x]) for x in (tr, te))
            for age, sign in ((g, 1), (self.f, -1)):
                male = train.fit(self.male[tr][:, None], offset=self.b * age[tr])[0][0]
                out += sign * test.loglik(self.b * age[te] + male * self.male[te])
        return out

    def c_index(self, age, i) -> float:
        male = coxfast.Risk(self.t[i], self.e[i]).fit(self.male[i][:, None], offset=self.b * age[i])[0][0]
        return coxfast.concordance(self.b * age[i] + male * self.male[i], self.t[i], self.e[i])


def interval(x) -> list:
    return [round(float(v), 4) for v in np.nanquantile(np.asarray(x, float), [0.025, 0.975])]


def step(w: float, cap: float) -> float:
    return round(min(max(round(w / STEP) * STEP, 0.0), cap), 2)


def draws(n: int, boot: int, seed: int = SEED):
    rng = np.random.default_rng(seed)
    return [rng.integers(0, n, n) for _ in range(boot)]


def compare(p, f, l, b, cap, boot=BOOT) -> dict:
    """What the answers add to the formula."""
    s, i = Sample(p, f, l, b), np.arange(len(p))
    w, se, _ = s.weight(i)
    joined = s.f + step(w, cap) * (s.l - s.f)
    idx = draws(len(p), boot)
    g = [s.gain(j, cap) for j in idx]
    c = [s.c_index(joined, j) - s.c_index(s.f, j) for j in idx[:200]]
    free = coxfast.Risk(s.t, s.e).fit(np.column_stack([b * s.f, b * s.l, s.male]))
    return {"n": len(p), "deaths": int(s.e.sum()), "w": round(w, 4), "w_se": round(se, 4), "w_95": [round(w - 1.96 * se, 4), round(w + 1.96 * se, 4)],
            "w_rounded": step(w, cap), "cv_gain_loglik": round(s.gain(i, cap), 3), "cv_gain_95": interval(g),
            "c_formula": round(s.c_index(s.f, i), 4), "c_host": round(s.c_index(s.l, i), 4), "c_joined": round(s.c_index(joined, i), 4), "c_gain_95": interval(c),
            "free_slopes": {"formula": round(float(free[0][0]), 3), "host": round(float(free[0][1]), 3)},
            "corr_of_gaps": round(float(np.corrcoef(s.f - p.age, s.l - p.age)[0, 1]), 3)}


def recovered(p, f, l, f_reads, b, cap, boot=BOOT) -> dict:
    """The formula cannot read a layer and the host model can: the share of what a formula with that layer would gain."""
    s, i = Sample(p, f, l, b), np.arange(len(p))

    def share(j):
        w = min(max(s.weight(j)[0], 0.0), cap)
        base = s.fit(s.f, j)
        return s.fit(s.f + w * (s.l - s.f), j) - base, s.fit(np.asarray(f_reads, float), j) - base
    got, full = share(i)
    d = [share(j) for j in draws(len(p), boot)]
    return {"gain_host": round(got, 2), "gain_formula_that_reads_it": round(full, 2), "share": round(got / full, 3) if full > 0 else None,
            "share_95": interval([a / x if x > 0 else np.nan for a, x in d]), "gain_host_95": interval([a for a, _ in d])}


def quality(p, l, b) -> dict:
    """What one year of the answer is worth, and whether the average person is told their own age."""
    gap, w = np.asarray(l, float) - p.age.values, p.WTDN4YR.values
    c, V, _ = coxfast.Risk(p.years, p.died).fit(np.column_stack([gap, p.age, p.male]))
    mean = lambda k: round(float(np.average(gap[k], weights=w[k])), 2) if k.sum() >= 30 else None
    every = np.ones(len(p), bool)
    return {"mean_gap_years": mean(every), "sd_gap_years": round(float(np.sqrt(np.average((gap - np.average(gap, weights=w)) ** 2, weights=w))), 2),
            "mean_gap_by_age": {f"{a}-{z}": mean(p.age.between(a, z).values) for a, z in ((50, 59), (60, 69), (70, 84))},
            "mean_gap_by_sex": {"M": mean(p.male.values == 1), "F": mean(p.male.values == 0)},
            "hr_per_year": round(float(np.exp(c[0])), 4), "hr_per_year_of_age": round(float(np.exp(c[1])), 4),
            "worth_of_one_year": round(float(c[0] / b), 3), "worth_se": round(float(np.sqrt(V[0, 0]) / b), 3)}


def stability(x: np.ndarray, w: float) -> dict:
    """How far LongPi Age moves when the same record is predicted again. `x`: people by five answers."""
    if not len(x):
        return {"people": 0, "passed": False, "w": 0.0}
    one = float(np.sqrt(np.mean(np.var(x, axis=1, ddof=1))))
    five = MEDIAN5 * one
    held = w if w * five < STABLE_YEARS else float(np.floor(STABLE_YEARS / five / STEP) * STEP)     # the largest weight that keeps it steady
    return {"people": int(len(x)), "sd_one_answer": round(one, 3), "sd_median_of_five": round(five, 3), "sd_longpi_age": round(w * five, 3),
            "passed": bool(w * five < STABLE_YEARS), "w": round(held, 2)}


def decide(p: pd.DataFrame, ans: dict, runs: dict, b: float, boot=BOOT) -> dict:
    """PROTOCOL.md, "Rules". `ans`: arm -> one answer per person (nan: no usable answer, the formula stands)."""
    use = lambda l, f: np.where(np.isfinite(l), l, f)
    f = p.f_basic.values
    basic = compare(p, f, use(ans["basic"], f), b, CAP_BASIC, boot)
    basic["passed"] = bool(basic["cv_gain_loglik"] > 0 and basic["w_rounded"] > 0)
    w_basic = basic["w_rounded"] if basic["passed"] else 0.0

    def unread(l, reads):
        x = compare(p, f, l, b, CAP_UNREAD, boot)
        x.update(recovered(p, f, l, reads, b, CAP_UNREAD, boot))
        x["passed"] = bool(x["cv_gain_loglik"] > 0 and x["share"] is not None and x["share"] >= SHARE)
        return x
    layers = {"omics": unread(use(ans["meth"], f), p.f_meth.values)}
    if np.isfinite(ans.get("disease", np.array([np.nan]))).any():        # optional arm: only people with a major diagnosis differ
        k = p.major.values.astype(bool)
        layers["disease"] = unread(np.where(k, use(ans["disease"], f), f), np.where(k, p.f_disease.values, f))
    passed = [x["w_rounded"] for x in layers.values() if x["passed"]]
    w_unread = max(min(passed), w_basic) if passed else w_basic
    steady = {"basic": stability(runs["basic"], w_basic), "unread": stability(runs["meth"], w_unread)}
    w = {k: v["w"] for k, v in steady.items()}
    return {"basic": basic, "unread": layers, "repeat": steady, "unread_layers": [x for k, v in LAYERS.items() if k in layers and layers[k]["passed"] for x in v],
            "w_age": {"basic": w["basic"], "unread": max(w["unread"], w["basic"]), "rich": max(w["unread"], w["basic"])}}


# ----------------------------------------------------------------------------------------------- the answers

def load(folder: Path) -> tuple:
    """Everything asked, and the first line of the main file."""
    asked, head = {}, None
    for name in ("requests", "requests-disease", "requests-index"):
        lines = [json.loads(x) for x in (folder / f"{name}.jsonl").read_text(encoding="utf-8").splitlines() if x.strip()]
        head = head or lines[0]
        asked.update((x["id"], dict(x, file=name)) for x in lines[1:])
    return asked, head


def read_answers(asked: dict, answers: Path, people: pd.DataFrame, skill: Path) -> tuple:
    """Every answer goes through the engine's own check. Returns (arm -> one answer per person, arm -> repeats, counts, models)."""
    sys.path.insert(0, str(skill / "scripts"))
    from lp import host_llm as HL, state_age as SA
    gap = SA.params()["host_llm"]["max_abs_gap_years"]
    age, got, why, models = dict(zip(people.person, people.age)), {}, {}, set()
    for line in answers.read_text(encoding="utf-8").splitlines():
        x = json.loads(line) if line.strip() else {}
        q = asked.get(x.get("id"))
        if not q or "answer" not in x:
            continue
        ids = {row[1:row.index("]")] for row in q["prompt"].split("\n")[1:]}
        a = age[int(x["id"].split("-")[1])]
        lo, hi = (max(1.0, a - gap), a + gap) if q["task"] == "age" else (0.01, 99.9)
        ok, reason = HL.check_run(x["answer"], q["task"], lo, hi, ids)
        models.add(x.get("model"))
        got[x["id"]] = ok["value"] if ok else np.nan
        if not ok:
            why[reason] = why.get(reason, 0) + 1
    first = {arm: np.array([got.get(f"{arm}-{n:04d}-1", np.nan) for n in people.person]) for arm in ("basic", "meth", "disease", "index")}
    runs = {}
    for arm in ("basic", "meth"):
        who = sorted({i.rsplit("-", 1)[0] for i in asked if i.startswith(arm) and i.endswith("-5")})
        x = np.array([[got.get(f"{w}-{k}", np.nan) for k in range(1, 6)] for w in who], float).reshape(-1, 5)
        runs[arm] = x[np.isfinite(x).all(axis=1)]
    counts = {name: {"asked": sum(q["file"] == name for q in asked.values()), "answered": sum(asked[i]["file"] == name for i in got)} for name in ("requests", "requests-disease", "requests-index")}
    return first, runs, dict(counts, rejected=why), sorted(str(m) for m in models)


def risk_in_years(percent: np.ndarray, p: pd.DataFrame, b: float) -> np.ndarray:
    """A 20-year risk as the age whose peers have it: the log hazard ratio against same-age, same-sex peers over b."""
    cum = lambda x: np.log(-np.log1p(-np.clip(x, 1e-4, 1 - 1e-4)))
    return p.age.values + (cum(percent / 100) - cum(p.p20_peers.values)) / b


def show(res: dict) -> None:
    r = res["basic"]
    print(f"basic    n {r['n']}, deaths {r['deaths']}: w {r['w']} {r['w_95']}, gain {r['cv_gain_loglik']} {r['cv_gain_95']}, "
          f"C {r['c_formula']} -> {r['c_joined']} {r['c_gain_95']}, passed {r['passed']}")
    for k, x in res["unread"].items():
        print(f"{k:8s} w {x['w']} {x['w_95']}, gain {x['cv_gain_loglik']} {x['cv_gain_95']}, share {x['share']} {x['share_95']}, passed {x['passed']}")
    for k, x in res["repeat"].items():
        print(f"repeat   {k}: {x}")
    for k, x in res.get("quality", {}).items():
        print(f"{k:8s} one year of the answer is worth {x['worth_of_one_year']} (SE {x['worth_se']}), average gap {x['mean_gap_years']}, {x['mean_gap_by_age']}, {x['mean_gap_by_sex']}")
    if "index" in res:
        x = res["index"]
        print(f"index    w {x['w']} {x['w_95']}, gain {x['cv_gain_loglik']} {x['cv_gain_95']}, C {x['c_formula']} -> {x['c_joined']}, w_index {x['w_index']}")
    print("weights ", res["w_age"], "above basic:", res["unread_layers"])


def invent(rng, n=2105, b=0.09, s_body=3.8, s_formula=1.5, s_rest=4.0) -> tuple:
    """People as many and as old as in the backtest. `body` is what the tests show, `f_basic` reads it with an error, and
    `rest` is what no test here shows. Returns (people, body)."""
    age, male = rng.integers(50, 85, n).astype(float), rng.integers(0, 2, n)
    body, rest = rng.normal(0, s_body, n), rng.normal(0, s_rest, n)
    haz = np.exp(-4.85 + b * (age - 65 + body + rest) + 0.35 * male)
    t = np.log(1 + b * rng.exponential(1, n) / haz) / b
    return pd.DataFrame({"age": age, "male": male, "years": np.minimum(t, 18.0), "died": (t <= 18).astype(int), "fold": rng.permutation(n) % FOLDS, "WTDN4YR": 1.0,
                         "major": rng.random(n) < 0.28, "f_basic": age + body + rng.normal(0, s_formula, n)}), body, rest


def selftest() -> int:
    """One kind of answer knows what the formula does not, one adds noise to it, one is right but unsteady."""
    rng, b = np.random.default_rng(5), 0.09
    p, body, rest = invent(rng, b=b)
    print(f"{len(p)} people, {int(p.died.sum())} deaths")
    p = p.assign(f_meth=p.f_basic + 0.6 * rest, f_disease=np.where(p.major, p.f_basic + 0.6 * rest, p.f_basic))
    f = p.f_basic.values
    knows = lambda k, noise: f + k * (body + rest - (f - p.age.values)) + rng.normal(0, noise, len(p))
    rep = lambda noise: {"basic": 60 + rng.normal(0, noise, (100, 5)), "meth": 60 + rng.normal(0, noise, (100, 5))}
    cases = {"informative": decide(p, {"basic": knows(0.5, 2), "meth": knows(0.7, 2), "disease": knows(0.7, 2)}, rep(1.5), b, 30),
             "noise": decide(p, {"basic": knows(0, 5), "meth": knows(0, 5), "disease": knows(0, 5)}, rep(1.5), b, 30),
             "unsteady": decide(p, {"basic": knows(0.5, 2), "meth": knows(0.7, 2)}, rep(6.0), b, 30)}
    for name, r in cases.items():
        print(f"--- {name}")
        show(r)
    good, noise, unsteady = cases.values()
    assert good["basic"]["passed"] and good["w_age"]["basic"] == CAP_BASIC and good["w_age"]["unread"] > CAP_BASIC and "disease" in good["unread_layers"]
    assert noise["w_age"] == {"basic": 0.0, "unread": 0.0, "rich": 0.0} and noise["unread_layers"] == []
    assert not unsteady["repeat"]["unread"]["passed"] and 0 < unsteady["w_age"]["unread"] < good["w_age"]["unread"] and "disease" not in unsteady["unread_layers"]
    print("ok")
    return 0


def power(times: int = 150) -> int:
    """Share of repeated studies in which the first rule passes, by the weight that is really best."""
    print("best w   passes   mean w used   of which 95% interval above 0")
    for best in (0.0, 0.1, 0.15, 0.2, 0.3):
        got = []
        for k in range(times):
            rng = np.random.default_rng([SEED, int(best * 100), k])
            p, body, _ = invent(rng)
            f = p.f_basic.values
            l = p.age.values + body + rng.normal(0, 1.5 * np.sqrt((1 - best) / best), len(p)) if best else f + rng.normal(0, 4, len(p))
            s, i = Sample(p, f, l, 0.09), np.arange(len(p))
            w, se, _ = s.weight(i)
            ok = s.gain(i, CAP_BASIC) > 0 and step(w, CAP_BASIC) > 0
            got.append((ok, step(w, CAP_BASIC) if ok else 0.0, w - 1.96 * se > 0))
        ok, used, sure = np.array(got, float).T
        print(f"{best:5.2f}   {100 * ok.mean():5.0f}%   {used.mean():8.3f}   {100 * sure.mean():10.0f}%")
    return 0


def main() -> int:
    if sys.argv[1:] in (["--selftest"], ["--power"]):
        return selftest() if sys.argv[1] == "--selftest" else power()
    ap = argparse.ArgumentParser()
    for name in ("folder", "answers", "skill", "result"):
        ap.add_argument(name, type=Path)
    ap.add_argument("--partial", action="store_true", help="look at an unfinished run; its result is marked and cannot be applied")
    a = ap.parse_args()
    p = pd.read_parquet(a.folder / "people.parquet")
    asked, head = load(a.folder)
    first, runs, counts, models = read_answers(asked, a.answers, p, a.skill)
    if len(models) != 1:
        raise SystemExit(f"answers of more than one model, or none: {models}")
    done = {k: v["answered"] >= 0.98 * v["asked"] for k, v in counts.items() if k != "rejected"}
    if not done["requests"] and not a.partial:
        raise SystemExit(f"{counts['requests']}: finish the run, or look with --partial")
    for arm in ("disease", "index"):                                      # an optional arm counts when it is complete
        if not done[f"requests-{arm}"]:
            first[arm][:] = np.nan
    b = head["formula"]["b_age"]
    if a.partial:
        k = np.isfinite(first["basic"]) & np.isfinite(first["meth"])
        p, first = p[k].reset_index(drop=True), {arm: v[k] for arm, v in first.items()}
    res = decide(p, first, runs, b)
    res["quality"] = {arm: quality(p[np.isfinite(v)], v[np.isfinite(v)], b) for arm, v in first.items() if arm != "index" and np.isfinite(v).sum() > 200}
    if np.isfinite(first["index"]).any():
        l = risk_in_years(first["index"], p, b)
        x = compare(p, p.f_index.values, np.where(np.isfinite(l), l, p.f_index.values), b, CAP_BASIC)
        x["passed"] = bool(x["cv_gain_loglik"] > 0 and x["w_rounded"] > 0)
        res["index"] = dict(x, w_index=x["w_rounded"] if x["passed"] else 0.0)
    res.update(schema="longpi.age-backtest-result/1", model=models[0], prompt_version=head["prompt_version"], formula=head["formula"], answers=counts, partial=a.partial)
    show(res)
    a.result.write_text(json.dumps(res, ensure_ascii=False, indent=1), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

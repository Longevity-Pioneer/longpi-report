"""Model 2 (engine 1.1.3): body state -> LongPi Age, body + habits + genes -> 120 Index, joined with the host model."""
import copy
import json
import math
import random
import statistics
import sys
import tempfile
import shutil
import unittest
from pathlib import Path

SKILL = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SKILL / "scripts"))

from lp import derive as DV, domains as DM, engine as EN, host_llm as HL, index_v2 as IX, params as PR, registry as RG, render as RD, state_age as SA, v2 as V2  # noqa: E402

N = 300
LABS = {"albumin": 45, "creatinine": 80, "glucose": 5.2, "crp": 1.0, "lymph_pct": 32, "mcv": 90, "rdw": 13.0, "alp": 70, "wbc": 6.0, "ldl": 3.0, "hba1c": 5.4}


def person(sex="M", age=45, **kw):
    return dict({"as_of": "2026-12-23", "person": {"sex": sex, "age": age}}, **kw)


def full(**kw):
    """A 45-year-old man with an ordinary checkup."""
    return person(labs=[{"date": "2026-10-10", "items": dict(LABS)}], vitals=[{"date": "2026-10-10", "sbp": 128, "dbp": 80, "pulse": 70}],
                  anthropometrics=[{"date": "2026-10-10", "bmi": 24.0}], fitness=[{"date": "2026-10-10", "vo2max": 34, "method": "cpet", "grip_kg": 42}], **kw)


def model(p, n=N, seed=5):
    return EN.Model(p, {}, n_draws=n, seed=seed)


def state(p, n=N, seed=5):
    return SA.StateModel(model(p, n, seed), n=n, seed=seed)


def with_observations(case, rows, **kw):
    tmp = Path(tempfile.mkdtemp())
    case.addCleanup(shutil.rmtree, tmp)
    f = tmp / "obs.json"
    f.write_text(json.dumps({"schema": "longpi.observations/1", "observations": rows}), encoding="utf-8")
    return full(observations_file=str(f), **kw)


def index(p, n=N, shift=0.0):
    return IX.IndexModel(state(p, n), n=100, body_shift=shift)


def now(ix, change=False):
    return ix.score(ix.path(every=change), ix.s2_mean)["total"]


def run(p, n=N, seed=5, base=SKILL / "examples"):
    dm = EN.P()["data_menu"]
    saved, dm["n_draws"] = dm["n_draws"], 40
    try:
        return EN.run(p, DV.derive(p, base), n_draws=n, seed=seed)
    finally:
        dm["n_draws"] = saved


def answers(p, age=None, percent=None, runs=5, names=None, **over):
    """host_prediction as a host would write it after reading its request."""
    pack = HL.build_input(model(p, 20), SA.params(), names)
    out = {"schema": HL.ANSWER_SCHEMA, "model": "test-model", "prompt_version": pack["prompt_version"], "names": pack["names"]}
    if age is not None:
        out["age"] = {"sha256": pack["age"]["sha256"],
                      "runs": [{"age": age + d, "low": age - 6, "high": age + 6, "reasons": [{"rows": ["r1"], "direction": "older", "why": "测试"}]}
                               for d in (0.0, 0.4, -0.3, 0.2, -0.5)[:runs]]}
    if percent is not None:
        out["index"] = {"sha256": pack["index"]["sha256"],
                        "runs": [{"death_risk_20y_percent": percent + d, "low": 1, "high": 60, "reasons": [{"rows": ["r1"], "direction": "higher", "why": "测试"}]}
                                 for d in (0.0, 0.4, -0.3, 0.2, -0.5)[:runs]]}
    out.update(over)
    return out


HABITS = {
    "one month": {"smoking": {"status": "current", "start": "2026-11"}},
    "thirty years": {"smoking": {"status": "current", "start_year": 1996, "cigs_per_day": 30}},
    "never": {"smoking": {"status": "never"}},
    "drinks": {"alcohol": {"grams_per_week": 500}},
    "short sleep": {"sleep_h": 5.0},
    "exercise from this week": {"mvpa_min_week": {"value": 200, "since": "2026-12"}},
}


class HabitsAreNotAge(unittest.TestCase):
    """What a person does moves the 120 Index and never the LongPi Age, nor what the host model is shown for the age."""

    def test_age_and_request_do_not_change(self):
        base = full()
        d0, pack0 = state(base).draws("c"), HL.build_input(model(base, 20), SA.params())
        for name, life in HABITS.items():
            p = full(lifestyle=life)
            self.assertEqual(state(p).draws("c"), d0, name)
            pack = HL.build_input(model(p, 20), SA.params())
            self.assertEqual(pack["age"], pack0["age"], name)
            self.assertNotEqual(pack["index"]["sha256"], pack0["index"]["sha256"], name)

    def test_index_does_change(self):
        base = now(index(full()))
        for name, sign in (("one month", -1), ("thirty years", -1), ("never", 1), ("drinks", -1), ("short sleep", -1), ("exercise from this week", 1)):
            self.assertGreater(sign * (now(index(full(lifestyle=HABITS[name]))) - base), 0.1, name)

    def test_genes_and_family_history_are_not_age(self):
        p = with_observations(self, [{"code": "PGS:PGS002262", "value": 2.0, "unit": "SD", "method": "tool", "datetime": "2026-01-01"},
                                     {"code": "LONGPI:sport-snp", "value": 1, "method": "vendor", "datetime": "2026-01-01"}],
                              family_history=[{"condition": "冠心病", "disease_id": "chd", "relation": "father"}])
        self.assertEqual(state(p).draws("c"), state(full()).draws("c"))
        a, b = (HL.build_input(model(x, 20), SA.params(), {"LONGPI:sport-snp": "运动能力基因 rs1815739"}) for x in (p, full()))
        self.assertEqual(a["age"]["rows"], b["age"]["rows"])
        self.assertGreater(len(a["index"]["rows"]), len(b["index"]["rows"]))


class SmokingThatNoTestShows(unittest.TestCase):
    """The age does not guess at the damage of long smoking: it says that no test shows it, until one is done."""

    def unseen(self, p):
        block = run(p)["v2"]["results"]
        said = any("LongPi Age 可能偏低" in x["why"] for x in block["asks_default"]["items"])
        self.assertEqual(said, bool(block["longpi_age"]["unseen"]))
        return block["longpi_age"]["unseen"]

    def test_named_until_measured(self):
        long = HABITS["thirty years"]
        self.assertEqual([(x["id"], x["years"]) for x in self.unseen(full(lifestyle=long))], [("smoking", 30.5)])
        for habit in ("one month", "never"):
            self.assertEqual(self.unseen(full(lifestyle=HABITS[habit])), [], habit)
        self.assertEqual(self.unseen(full(lifestyle=long, methylation=[{"clock_type": "GrimAge2", "bio_age": 60, "date": "2026-10-10"}])), [])
        breath = [{"code": "LOINC:20150-9", "value": 2.9, "unit": "L", "method": "lab", "datetime": "2026-06-01"}]
        self.assertEqual(self.unseen(with_observations(self, breath, lifestyle=long)), [])


class BodyIsAge(unittest.TestCase):
    def gap(self, **change):
        p = full()
        for sec, kv in change.items():
            target = p[sec][0]["items"] if sec == "labs" else p[sec][0]
            target.update(kv)
        return state(p).gap()

    def test_each_measurement_moves_the_right_way(self):
        base = self.gap()
        for worse in ({"vitals": {"sbp": 155}}, {"vitals": {"pulse": 88}}, {"labs": {"ldl": 4.8}}, {"labs": {"rdw": 14.6}}, {"labs": {"albumin": 40}},
                      {"labs": {"hba1c": 7.2}}, {"anthropometrics": {"bmi": 32}}, {"fitness": {"vo2max": 26}}, {"fitness": {"grip_kg": 30}}):
            self.assertGreater(self.gap(**worse), base + 0.1, worse)
        self.assertLess(self.gap(fitness={"vo2max": 44}), base - 0.5)

    def test_the_average_peer_is_as_old_as_they_are(self):
        self.assertEqual(state(person()).gap(), 0.0)
        for did, sec, key in (("bp", "vitals", "sbp"), ("lipid", "labs", "ldl"), ("adiposity", "anthropometrics", "bmi")):
            sp = {d["id"]: d for d in DM.domain_specs()}[did]
            nb, tot = DM.norm_for(sp, "M", 45), 0.0
            zs = [statistics.NormalDist().inv_cdf((i + 0.5) / 15) for i in range(15)]
            for z in zs:
                x = nb["mean"] + z * nb["sd"]
                p = person(**{sec: [{"date": "2026-10-10", "items": {key: x}} if sec == "labs" else {"date": "2026-10-10", key: x}]})
                tot += state(p, 150).gap() / len(zs)
            self.assertLess(abs(tot), 0.35, did)

    def test_a_further_test_changes_its_own_term_only(self):
        p, q = full(), full()
        del p["fitness"][0]["grip_kg"]
        a, b = state(p), state(q)
        self.assertEqual({k: t.c for k, t in a.terms.items() if k not in ("muscle", "omics")}, {k: t.c for k, t in b.terms.items() if k not in ("muscle", "omics")})
        self.assertAlmostEqual(b.gap() - a.gap(), b.terms["muscle"].point / b.b, places=9)

    def test_same_input_same_result(self):
        p = full(lifestyle={"smoking": {"status": "former", "start_year": 2000, "quit_year": 2015}})
        a, b = run(copy.deepcopy(p)), run(copy.deepcopy(p))
        self.assertEqual(json.dumps(a["v2"], sort_keys=True), json.dumps(b["v2"], sort_keys=True))


class Omics(unittest.TestCase):
    def gap(self, **clocks):
        rows = [{"clock_type": k, "bio_age": v, "date": "2026-10-10"} for k, v in clocks.items()]
        return state(full(methylation=rows)).gap()

    def test_older_clock_older_body_and_no_double_counting(self):
        base = state(full()).gap()
        expected = 24.221 + 0.73591 * 44.8 + 2.0
        g2 = self.gap(GrimAge2=expected + 8) - base
        both = self.gap(GrimAge2=expected + 8, GrimAge=16.93 + 0.7666 * 44.8 + 10) - base
        self.assertGreater(g2, 1.0)
        self.assertLess(both, 1.35 * g2)
        self.assertLess(self.gap(GrimAge2=expected - 8), base)

    def test_dunedinpace_is_a_rate_not_an_age(self):
        """It is read off a report like every other clock, so the input check must take a value near 1."""
        from lp import schema as SC
        for value, errors in ((0.82, 0), (1.05, 0), (45, 1), ("1.0", 1)):
            p = full(methylation=[{"clock_type": "DunedinPACE", "bio_age": value, "date": "2026-10-10"}])
            self.assertEqual(len(SC.check(p, SKILL)["errors"]), errors, value)
        base = state(full()).gap()
        self.assertGreater(self.gap(DunedinPACE=1.3), base)
        self.assertLess(self.gap(DunedinPACE=0.8), base)
        names = [w for w in SC.check(full(methylation=[{"clock_type": t, "bio_age": 50, "date": "2026-10-10"} for t in ("Hannum", "Horvath", "PhenoAge")]), SKILL)["warnings"] if "不认识" in w]
        self.assertEqual(names, [])

    def _with(self, code, value):
        return with_observations(self, [{"code": code, "value": value, "method": "vendor", "datetime": "2026-10-12"}])

    def test_gut_index_is_bounded(self):
        base = state(full()).gap()
        good, bad = state(self._with("LP:micro.gmwi2", 5.0)).gap() - base, state(self._with("LP:micro.gmwi2", -5.0)).gap() - base
        self.assertTrue(-1.0001 <= good < 0 < bad <= 1.0001, (good, bad))

    def test_proteomic_age_counts(self):
        p = self._with("LP:prot.protage_gap", 6.0)
        self.assertGreater(state(p).gap(), state(full()).gap() + 0.5)
        res = run(p)                                       # model 1 lists it for reference only, model 2 counts it: never both
        noted = lambda block: "ext.prot_protage_gap" in {q["id"] for q in block["extension"]["qualitative"]}
        self.assertEqual((noted(res), noted(res["v2"]["results"])), (True, False))
        self.assertEqual([(x["id"], x["gap"]) for x in res["v2"]["results"]["longpi_age"]["omics"]["items"]], [("ProtAge", True)])

    def test_sample_in_an_acute_phase_is_left_out(self):
        p = full(methylation=[{"clock_type": "GrimAge2", "bio_age": 70, "date": "2026-10-12"}])
        p["labs"][0]["items"]["crp"] = 40.0
        sm = state(p)
        self.assertEqual(sm.omics.rows, [])
        self.assertIn("急性", sm.omics.left_out[0]["why"])

    def test_weights_never_negative(self):
        from lp import omics as OM
        rng = random.Random(3)
        for _ in range(50):
            n = rng.randint(1, 6)
            L = [[rng.gauss(0, 1) if j <= i else 0.0 for j in range(n)] for i in range(n)]
            A = [[sum(L[i][k] * L[j][k] for k in range(n)) + (0.5 if i == j else 0) for j in range(n)] for i in range(n)]
            u = [rng.uniform(0, 1) for _ in range(n)]
            w = OM.nonneg_weights(A, u)
            self.assertTrue(all(x >= 0 for x in w))
            f = lambda v: sum(v[i] * A[i][j] * v[j] for i in range(n) for j in range(n)) - 2 * sum(a * b for a, b in zip(u, v))
            for i in range(n):
                for step in (-0.01, 0.01):
                    v = list(w); v[i] = max(0.0, v[i] + step)
                    self.assertGreaterEqual(f(v), f(w) - 1e-9)


class Index(unittest.TestCase):
    def smoke(self, **kw):
        return index(person(lifestyle={"smoking": kw}))

    def test_smoking_accumulates_and_fades(self):
        never = now(self.smoke(status="never"))
        self.assertAlmostEqual(now(self.smoke(status="former", start="2026-11", quit="2026-12")), never, delta=0.05)      # a month, then stopped
        going_on = self.smoke(status="current", start="2026-11")
        self.assertLess(now(going_on), never - 2)
        self.assertAlmostEqual(now(going_on, True) - now(self.smoke(status="never"), True), 0.0, delta=0.05)
        left = [never - now(self.smoke(status="former", start_year=2026 - y, quit="2026-12")) for y in (5, 15, 25)]       # longer habit, less recovery
        self.assertTrue(0 <= left[0] < left[1] < left[2], left)
        self.assertLess(now(self.smoke(status="current", start_year=2001)), now(self.smoke(status="former", start_year=2001, quit="2026-12")) - 2)
        self.assertGreater(now(self.smoke(status="former", start_year=1996, quit_year=2011)), now(self.smoke(status="former", start_year=1996, quit="2026-12")))

    def test_a_smoker_is_never_better_than_average(self):
        for year in (1998, 2005):
            f = next(x for x in self.smoke(status="current", start_year=year).factors if x.id == "smoking")
            self.assertGreater(f.mean_now[-1], 1.0)
        f = next(x for x in self.smoke(status="current").factors if x.id == "smoking")           # the usual start: today as the other smokers
        self.assertGreater(f.mean_now[0], 1.0)

    def test_discounts_are_told_in_plain_words(self):
        p = full(lifestyle={"mvpa_min_week": {"value": 120, "since": "2026-11-20"}})
        notes = next(x for x in index(p).factors if x.id == "ext.mvpa").notes
        self.assertEqual(notes, ["体能、血压等检测已经反映了其中一部分，按 70% 计入", "依据自述估计，按 50% 计入"])

    def test_constant_ratio_scores_as_before(self):
        ix = index(person())
        for R in (0.4, 0.8, 1.0, 1.7, 3.5):
            old = sum(w * ix.m.outcomes(R, ix.s2_mean, k)["index"] for k, w in ix.weights.items())
            s = ix.score([R] * len(ix.mid), ix.s2_mean)
            self.assertAlmostEqual(s["total"], old, places=6)
            for v in s["windows"].values():
                self.assertAlmostEqual(v, old, places=6)

    def test_body_as_old_as_its_years_scores_100(self):
        self.assertAlmostEqual(now(index(person())), 100.0, places=6)
        sm = state(full())
        ix = IX.IndexModel(sm, n=100, body_shift=-sm.gap() * sm.b)
        others = {f.id for f in ix.factors if f.id != "body"}
        self.assertAlmostEqual(ix.score(ix.path(neutral=others), ix.s2_mean)["total"], 100.0, places=6)

    def test_genes_act_through_the_share_of_deaths(self):
        def score(z):
            p = with_observations(self, [{"code": "PGS:PGS002262", "value": z, "unit": "SD", "method": "tool", "datetime": "2026-01-01"}])
            ix = index(p)
            f = next(x for x in ix.factors if x.id == "genes")
            return f.mean_now[0], now(ix), ix.sm.draws("c")
        (hr_hi, hi, a), (hr_lo, lo, b) = score(2.0), score(-2.0)
        self.assertTrue(0.9 < hr_lo < 1 < hr_hi < 1.1, (hr_lo, hr_hi))        # a heart score moves heart deaths, a tenth of all deaths at 45
        self.assertLess(hi, lo - 0.5)
        self.assertEqual(a, b)

    def test_plans_act_where_they_act(self):
        p = full(lifestyle={"smoking": {"status": "current", "start_year": 2000}, "alcohol": {"grams_per_week": 400}, "sleep_h": 5.5})
        p["vitals"][0]["sbp"] = 150
        r = {x["id"]: x for x in run(p)["v2"]["results"]["interventions"]}
        for i in ("quit", "alcohol_cut", "sleep"):
            self.assertEqual((r[i]["d_longpi_age"]["median"], r[i]["acts_on"]), (0.0, "habits"), i)
            self.assertGreater(r[i]["d_index_central"]["median"], 0, i)
        self.assertLess(r["aerobic"]["d_longpi_age"]["median"], -0.2)


class HostModel(unittest.TestCase):
    def test_joined_age_and_index(self):
        base = run(full())["v2"]["results"]
        f = base["longpi_age"]["formula"]["value"]["median"]
        self.assertFalse(base["longpi_age"]["host_llm"]["used"])
        self.assertEqual(base["longpi_age"]["value"], base["longpi_age"]["formula"]["value"])
        p = full()
        p["host_prediction"] = answers(p, age=f + 4, percent=20)
        r = run(p)["v2"]["results"]
        h = r["longpi_age"]["host_llm"]
        self.assertTrue(h["used"])
        self.assertEqual((h["tier"], h["weight"], h["n_valid"]), ("basic", 0.15, 5))
        self.assertAlmostEqual(r["longpi_age"]["value"]["median"], f + 0.15 * 4, delta=0.11)
        self.assertEqual(r["longpi_age"]["formula"], base["longpi_age"]["formula"])
        self.assertFalse(h["review"])
        self.assertLess(r["index120"]["behavior"]["state_index"], base["index120"]["behavior"]["state_index"])
        self.assertTrue(r["index120"]["host_llm"]["used"])
        self.assertLess(r["index120"]["host_llm"]["risk_formula"], 20)
        self.assertGreater(r["index120"]["host_llm"]["ratio_joined"], r["index120"]["host_llm"]["ratio_formula"])

    def test_weight_grows_with_what_the_formula_cannot_read(self):
        P = SA.params()
        self.assertEqual([HL.age_weight(x, P)[1] for x in ([], ["microbiome"], ["imaging", "microbiome"])], ["basic", "unread", "rich"])
        p = full(imaging=[{"date": "2026-10-10", "type": "腹部超声", "finding": "未见明显异常"}])
        rows = HL.build_input(model(p, 20), P)["age"]["rows"]
        self.assertEqual(HL.unread_layers(rows, P), [])
        p["imaging"][0]["finding"] = "肝内多发囊肿，最大 3 cm"
        self.assertEqual(HL.unread_layers(HL.build_input(model(p, 20), P)["age"]["rows"], P), ["imaging"])
        # what a vendor's algorithm printed is shown, and adds no weight
        v = full(methylation=[{"date": "2026-10-10", "clock_type": "unknown", "bio_age": 47, "organs": {"大脑": 44, "心脏": 49, "肝脏": 46, "肾脏": 50}}])
        shown = HL.build_input(model(v, 20), P)["age"]["rows"]
        self.assertIn("检测机构给出的心脏年龄：49 岁", "\n".join(r["text"] for r in shown))
        self.assertEqual(HL.unread_layers(shown, P), [])
        q = full(conditions=[{"name": "冠心病", "icd10": "I25.1"}, {"name": "过敏性鼻炎", "icd10": "J30.4"}])
        self.assertEqual(HL.unread_layers(HL.build_input(model(q, 20), P)["age"]["rows"], P), ["disease"])

    def test_a_vendors_disease_risk_is_not_a_body_state(self):
        p = with_observations(self, [{"code": "LONGPI:gut/1", "value": 85, "method": "vendor", "datetime": "2026-09-01"},
                                     {"code": "LONGPI:gut/2", "value": 1.2, "method": "vendor", "datetime": "2026-09-01"}])
        pack = HL.build_input(model(p, 20), SA.params(), {"LONGPI:gut/1": "肠道菌群 冠心病疾病风险指数", "LONGPI:gut/2": "肠道菌群 丁酸合成能力"})
        texts = {k: "\n".join(r["text"] for r in pack[k]["rows"]) for k in ("age", "index")}
        self.assertNotIn("疾病风险指数", texts["age"])
        self.assertIn("（检测机构的风险评估）肠道菌群 冠心病疾病风险指数：85", texts["index"])
        self.assertIn("（肠道菌群）肠道菌群 丁酸合成能力：1.2", texts["age"])

    def test_written_conclusions_go_to_their_own_layer(self):
        p = full(imaging=[{"date": "2026-10-10", "type": "肠道菌群检测", "finding": "多样性偏低"}, {"date": "2026-10-10", "type": "基因检测", "finding": "2 型糖尿病风险较高"},
                          {"date": "2026-10-10", "type": "基因检测 结论", "finding": "阿尔茨海默病遗传风险较高；体重易增加"},
                          {"date": "2026-10-10", "type": "腹部超声", "finding": "轻度脂肪肝"}])
        pack = HL.build_input(model(p, 20), SA.params())
        layers = {r["item"]: r["layer"] for r in pack["age"]["rows"]}
        self.assertEqual((layers["肠道菌群检测"], layers["腹部超声"], "基因检测" in layers), ("microbiome", "imaging", False))
        shown = [r["item"] for r in pack["index"]["rows"]]
        self.assertIn("基因检测", shown)
        self.assertNotIn("基因检测 结论", shown, "a genetic result the person did not choose to see is left out")

    def test_rows_are_written_in_words(self):
        """Home readings no observation carries are listed, and codes the model could only guess at are spelled out."""
        p = with_observations(self, [{"code": "LP:micro.gmwi2", "value": 1.2, "method": "vendor", "datetime": "2026-09-01"},
                                     {"code": "LP:prot.protage_gap", "value": -2.5, "method": "vendor", "datetime": "2026-09-01"}],
                              lifestyle={"smoking": {"status": "former"}},
                              family_history=[{"condition": "糖尿病", "disease_id": "t2d", "relation": "parent"}])
        few = {"data": {"home_bp_series": [["2026-12-01 07:10", 131, 84], ["2026-12-02 07:05", 128, 82]]}}
        many = {"wearables": {"home_bp": {"n": 24, "sbp": 127.5, "dbp": 81, "from": "2026-12-01", "to": "2026-12-20"}, "spo2_90d": 95.5},
                "data": {"cgm_metrics": {"days": 13.6, "mean": 5.82, "cv_pct": 17.4, "titr_3_9_7_8_pct": 95.2}}}
        text = lambda task, derived={}: "\n".join(r["text"] for r in HL.build_input(EN.Model(p, derived, n_draws=20, seed=5), SA.params())[task]["rows"])
        self.assertIn("肠道菌群健康指数 GMWI2：1.2", text("age"))
        self.assertIn("蛋白组年龄（与同龄参考之差）：-2.5", text("age"))
        self.assertIn("家庭血压：最近 2 次 131/84、128/82 mmHg（2026-12-01 至 2026-12-02）", text("age", few))
        self.assertIn("家庭血压：24 次平均 127.5/81 mmHg", text("age", many))
        self.assertIn("手表夜间血氧：近 90 天中位 95.5 %", text("age", many))
        self.assertIn("连续血糖监测：13.6 天，平均 5.82 mmol/L", text("age", many))
        self.assertIn("吸烟状态：已戒烟", text("index"))
        self.assertIn("家族史 2 型糖尿病：父母", text("index"))
        self.assertNotRegex(text("age") + text("index"), r"LP:|LOINC:")

    def test_the_reports_own_reference_range_is_shown(self):
        p = with_observations(self, [{"code": "LP:micro.scfa_butyrate", "value": 1.2, "method": "vendor", "datetime": "2026-09-01", "ref_low": 2.0, "ref_high": 5.0, "judged": "偏低"},
                                     {"code": "LP:micro.other", "value": 4, "method": "vendor", "datetime": "2026-09-01", "ref_high": 5}])
        text = "\n".join(r["text"] for r in HL.build_input(model(p, 20), SA.params())["age"]["rows"])
        self.assertIn("参考 2–5，报告判断：偏低", text)
        self.assertIn("参考 ≤5", text)

    def test_answers_that_do_not_count(self):
        P, p = SA.params(), full()
        read = lambda doc, q=None: HL.read_answers(model(dict(q or p, host_prediction=doc), 20), P)
        good = answers(p, age=50)
        self.assertIsNotNone(read(good)["age"])
        newer = full(); newer["labs"][0]["items"]["rdw"] = 13.4
        self.assertIsNone(read(good, newer)["age"])                                                   # another record
        self.assertIn("另一份资料", read(good, newer)["note"])
        self.assertIsNone(read(answers(p, age=50, runs=2))["age"])                                    # too few
        for spoil in (lambda x: x.update(age=130), lambda x: x.update(age="50"), lambda x: x.update(age=float("nan")), lambda x: x.update(reasons=[]),
                      lambda x: x["reasons"][0].update(rows=["r999"]), lambda x: x["reasons"][0].update(direction="up")):
            doc = copy.deepcopy(good)
            for x in doc["age"]["runs"][:3]:
                spoil(x)
            self.assertIsNone(read(doc)["age"])
        doc = copy.deepcopy(good)
        doc["age"]["runs"][0] = "not an object"
        self.assertEqual(read(doc)["age"]["n_rejected"], 1)
        for bad in (None, [], "x", {"schema": "other"}):
            self.assertIsNone(read(bad)["age"])

    def test_the_average_offset_is_taken_out(self):
        P, p = SA.params(), full()
        pack = HL.build_input(model(p, 20), P)
        p["host_prediction"] = HL.prediction(pack, {"age": [{"age": v, "reasons": [{"rows": ["r1"], "direction": "older", "why": "x"}]} for v in (47, 50, 49, 48, 51)]}, "m")
        told = {b: HL.read_answers(model(p, 20), dict(P, host_llm=dict(P["host_llm"], bias_years=b)))["age"] for b in (0.0, 1.5)}
        self.assertEqual((told[0.0]["value"], told[1.5]["value"]), (49, 47.5))
        self.assertEqual(told[1.5]["runs"], [45.5, 48.5, 47.5, 46.5, 49.5])

    def test_far_answer_is_flagged(self):
        p = full()
        p["host_prediction"] = answers(p, age=65)
        h = run(p)["v2"]["results"]["longpi_age"]["host_llm"]
        self.assertTrue(h["review"])
        self.assertIn("长寿师核对", h["review_why"])

    def test_age_request_never_speaks_of_habits_or_genes(self):
        import re
        p = full(lifestyle={"smoking": {"status": "current", "start_year": 2001, "cigs_per_day": 20}, "alcohol": {"grams_per_week": 300}, "sleep_h": 5},
                 imaging=[{"date": "2026-10-10", "type": "胸部 CT", "finding": "右肺磨玻璃结节 6 mm，长期吸烟史，建议戒烟；冠脉钙化"}],
                 medications=[{"name": "尼古丁贴片", "since": "2026-10"}, {"name": "阿托伐他汀", "class": "statin", "since": "2025-01"}],
                 conditions=[{"name": "烟草依赖", "icd10": "F17.2"}, {"name": "睡眠呼吸暂停", "icd10": "G47.3"}])
        pack = HL.build_input(model(p, 20), SA.params())
        text = "\n".join(r["text"] for r in pack["age"]["rows"])
        for w in ("吸烟", "戒烟", "尼古丁", "烟草", "酒", "支"):
            self.assertNotIn(w, text)
        for w in ("右肺磨玻璃结节 6 mm", "冠脉钙化", "阿托伐他汀", "睡眠呼吸暂停", "收缩压"):
            self.assertIn(w, text)
        self.assertIsNone(re.search(r"公式|LongPi", pack["age"]["header"] + text))
        self.assertIn("烟草依赖", "\n".join(r["text"] for r in pack["index"]["rows"]))

    def test_genetic_results_nobody_asked_for_stay_out(self):
        rows = [{"code": "LP:apoe_e4_count", "value": 2, "method": "vendor", "datetime": "2026-01-01"},
                {"code": "LP:monogenic:HGNC:1100", "value": 1, "method": "vendor", "datetime": "2026-01-01"},
                {"code": "LONGPI:gene-x", "value": 1, "method": "vendor", "datetime": "2026-01-01"}]
        names = {"LONGPI:gene-x": "APOE ε4 携带"}
        text = lambda p: json.dumps(HL.build_input(model(p, 20), SA.params(), names), ensure_ascii=False)
        quiet, open_ = text(with_observations(self, rows)), text(with_observations(self, rows, genetic_preferences={"show_opt_in": True, "secondary_findings": True}))
        for w in ("APOE ε4 携带：", "BRCA1", "等位基因"):
            self.assertNotIn(w, quiet)
            self.assertIn(w, open_)

    def test_host_decides_which_local_items_are_shown(self):
        """A local code repeats the report's own words, so with a list of names only the named ones are listed."""
        rows = [{"code": "LONGPI:同型半胱氨酸", "value": 14.2, "unit": "umol/L", "method": "lab", "datetime": "2026-10-10"},
                {"code": "LONGPI:张三的备注", "value": "已复核", "method": "lab", "datetime": "2026-10-10"},
                {"code": "LP:mvpa_min_week", "value": 90, "unit": "min/week", "method": "self_report", "datetime": "2026-10-10"}]
        P, p = SA.params(), with_observations(self, rows)
        text = lambda names: json.dumps([HL.build_input(model(p, 20), P, names)[t]["rows"] for t in ("age", "index")], ensure_ascii=False)
        open_, named = text(None), text({"LONGPI:同型半胱氨酸": "同型半胱氨酸", "LP:mvpa_min_week": None})
        for w, here in (("同型半胱氨酸", True), ("张三", False), ("90 min/week", False), ("收缩压", True)):
            self.assertIn(w, open_)
            self.assertEqual(w in named, here, w)
        pack = HL.build_input(model(p, 20), P, {})
        self.assertNotIn("LONGPI", json.dumps(pack["index"]["rows"]))
        self.assertEqual(pack["names"], {})
        row = [r["id"] for r in pack["age"]["rows"]][:1]
        doc = HL.prediction(pack, {"age": [{"age": 50, "low": 45, "high": 55, "reasons": [{"rows": row, "direction": "older", "why": "x"}]}] * 5}, "test")
        self.assertIsNotNone(HL.read_answers(model(dict(p, host_prediction=doc), 20), P)["age"])                      # the same rows are rebuilt
        doc["names"] = None
        self.assertIsNone(HL.read_answers(model(dict(p, host_prediction=doc), 20), P)["age"])

    def test_order_of_rows_changes_between_runs_only(self):
        pack = HL.build_input(model(full(), 20), SA.params())["age"]
        self.assertEqual(len({tuple(o) for o in pack["orders"]}), 5)
        self.assertTrue(all(sorted(o) == list(range(len(pack["rows"]))) for o in pack["orders"]))
        self.assertEqual(pack, HL.build_input(model(full(), 20), SA.params())["age"])
        self.assertEqual(sorted(HL.request_text(pack, 0).split("\n")[1:]), sorted(HL.request_text(pack, 3).split("\n")[1:]))


class Assembled(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.p = json.loads((SKILL / "examples" / "demo_person.json").read_text(encoding="utf-8"))
        cls.r = run(cls.p)

    def test_same_fields_as_model_1(self):
        new = self.r["v2"]["results"]
        for k in ("longpi_age", "index120", "data_value", "system_ages", "asks_default", "extension"):
            self.assertEqual(sorted(set(self.r[k]) - set(new[k])), [], k)
        self.assertEqual([x["id"] for x in self.r["interventions"]], [x["id"] for x in new["interventions"]])
        self.assertEqual(self.r["v2"]["status"], SA.params()["status"])

    def test_systems_add_up(self):
        c = self.r["v2"]["results"]["system_ages"]["consistency"]
        self.assertLess(c["max_abs_log_hazard_error"], 1e-9)
        self.assertEqual(c["domains_not_assigned"], [])

    def test_age_is_the_sum_of_its_parts(self):
        la = self.r["v2"]["results"]["longpi_age"]
        parts = la["clock_delta"]["median"] + la["function_delta"]["median"] + la["extension_delta"]["median"]
        self.assertAlmostEqual(la["delta"]["median"], parts, delta=0.12)
        self.assertNotIn("smoking", [d["id"] for d in la["domains"]])

    def test_promote(self):
        out = V2.promote(self.r)
        self.assertEqual(out["longpi_age"], self.r["v2"]["results"]["longpi_age"])
        self.assertEqual(out["v1"]["longpi_age"], self.r["longpi_age"])
        self.assertEqual(out["diseases"], self.r["diseases"])

    def test_report_page_carries_one_model(self):
        """The reader of a report never gets the other model's numbers, not even in the page source."""
        out = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, out)
        new = self.r["v2"]["results"]["index120"]["windows"][0]["name"]
        for res, here in ((self.r, False), (V2.promote(self.r), True)):
            page = RD.render(res, {"wearables": {}}, {}, {"title": "t"}, PR.load(), None, out / "r.html").read_text(encoding="utf-8")
            data = page[page.index("const D = "):]
            self.assertNotIn('"v1":', data)
            self.assertNotIn('"v2":', data)
            self.assertEqual(f'"name":"{new}"' in data, here)

    def test_flagged_blood_test(self):
        p = full()
        p["labs"][0]["items"]["crp"] = 25.0
        a = run(p)["v2"]["results"]["longpi_age"]["clock_alternative"]
        self.assertLess(a["shift_vs_main"], 0)
        self.assertFalse(a["has_clock"])


if __name__ == "__main__":
    unittest.main()

"""The host model's part of model 2: what it is shown, how its answers are checked, and how they join the formula.

"Host" is the language model that runs this skill (on the website, the AI Worker's model). It makes two predictions:

  age     how old the body looks today, from the body-state record only. Habits, genes, family history and environment
          are taken out by code, not by asking the model to ignore them; the formula's result is never shown.
  index   the probability of dying within 20 years if everything goes on as now, from the whole record.

Each is asked several times with the rows in another order, and the median is used. The engine does not call a model: the
host writes its answers to `person["host_prediction"]` (schema longpi.host-prediction/1) and the engine is run again.

    LongPi Age = formula + w * (host median - formula)

w is fixed by backtest and by what the record holds that the formula cannot read (data/params_v2.json, host_llm).
Answers that do not pass the checks are left out; with fewer than `min_valid_runs` left the formula stands alone.
"""
from __future__ import annotations

import hashlib
import json
import math
import random
import re
import statistics
from pathlib import Path
from typing import Dict, List, Optional, Tuple

SKILL_DIR = Path(__file__).resolve().parents[2]
PROMPTS = SKILL_DIR / "references" / "host_prompts"
INPUT_SCHEMA, ANSWER_SCHEMA = "longpi.host-input/1", "longpi.host-prediction/1"
LAYER_ZH = {"clinical": "化验与体征", "epigenetic": "甲基化", "proteomic": "蛋白组", "metabolomic": "代谢组", "microbiome": "肠道菌群",
            "imaging": "影像", "disease": "确诊疾病", "medication": "用药"}
KIND_ZH = {"state": "身体现状", "habit": "习惯与自述", "gene": "基因与家族史", "environment": "环境", "risk": "检测机构的风险评估"}
KEEP_FIRST = ("disease", "medication", "clinical", "imaging", "epigenetic", "habit", "gene", "environment", "proteomic", "metabolomic", "microbiome", "risk")
MAX_HISTORY, MAX_TEXT = 5, 160
TASKS = {"age": ("age", ("older", "younger")), "index": ("death_risk_20y_percent", ("higher", "lower"))}


# ----------------------------------------------------------------------------- what kind of information an item is

def kind_of(code: str, label: str, method: str, params: dict) -> str:
    """'state', 'habit', 'gene', 'environment' or 'risk'. Items without a standard code are read by their name; a
    self-reported answer is never a body state, whatever it is called, and neither is a disease risk a vendor computed.
    A diagnosis is a body state even when self-reported."""
    part, host, c = params["partition"], params["host_llm"], code.strip()
    if any(c.startswith(p) for p in part["environment_code_prefixes"]):
        return "environment"
    if any(c.startswith(p) for p in part["gene_code_prefixes"]):
        return "gene"
    if c in part["habit_codes"] or any(c.startswith(p) for p in part["habit_code_prefixes"]):
        return "habit"
    if c.startswith("ICD10:"):
        return "state"
    name = f"{label} {c if c.startswith('LONGPI:') else ''}"
    if re.search(host["gene_words"], name, re.I):
        return "gene"
    if re.search(host["habit_words"], name, re.I):
        return "habit"
    if any(c.startswith(p) for p in part["state_code_prefixes"]):
        return "state"
    if method != "self_report" and re.search(host["risk_words"], name, re.I):
        return "risk"
    return "habit" if method == "self_report" else "state"


def layer_of(code: str, label: str) -> str:
    c = code.upper()
    if c.startswith("ICD10:"):
        return "disease"
    if c.startswith("LP:CLOCK.") or re.search(r"甲基化|表观|时钟|grimage|horvath|hannum|phenoage|dunedin", label, re.I):
        return "epigenetic"
    if c.startswith("LP:PROT.") or re.search(r"蛋白组|proteom", label, re.I):
        return "proteomic"
    if c.startswith("LP:METAB.") or re.search(r"代谢组|metabolom", label, re.I):
        return "metabolomic"
    if c.startswith("LP:MICRO.") or re.search(r"菌群|菌属|杆菌|球菌|肠型|microbio|GMWI", label, re.I):
        return "microbiome"
    if re.search(r"^LP:(CAC_|CAROTID_|DXA_|LIVER_|CAP_|IMAGING|LUNG)", c) or re.search(r"超声|CT|磁共振|MRI|X线|骨密度|斑块|结节|钙化", label):
        return "imaging"
    return "clinical"


# ----------------------------------------------------------------------------- the record as rows

ZH = {"albumin": "白蛋白", "creatinine": "肌酐", "glucose": "葡萄糖", "glucose_fasting": "空腹血糖", "crp": "超敏 C 反应蛋白", "lymph_pct": "淋巴细胞百分比",
      "mcv": "平均红细胞体积", "rdw": "红细胞分布宽度", "alp": "碱性磷酸酶", "wbc": "白细胞", "ldl": "低密度脂蛋白胆固醇", "hdl": "高密度脂蛋白胆固醇",
      "tc": "总胆固醇", "tg": "甘油三酯", "hba1c": "糖化血红蛋白", "ast": "谷草转氨酶", "alt": "谷丙转氨酶", "platelets": "血小板", "uric_acid": "尿酸",
      "sbp": "收缩压", "dbp": "舒张压", "pulse": "脉搏", "height_cm": "身高", "weight_kg": "体重", "waist_cm": "腰围", "bmi": "体重指数",
      "vo2max": "最大摄氧量", "grip_kg": "握力", "ggt": "谷氨酰转肽酶", "vitd": "25-羟维生素 D", "apob": "载脂蛋白 B", "lpa": "脂蛋白(a)",
      "cystatin_c": "胱抑素 C", "nt_probnp": "NT-proBNP", "uacr": "尿白蛋白肌酐比", "egfr": "估算肾小球滤过率"}
# Categories and relations as words: the codes are the person file's own.
WORDS = {"LP:smoking_status": {"never": "从不吸烟", "former": "已戒烟", "current": "目前吸烟"},
         "LP:glycemic_status": {"normal": "正常", "prediabetes": "糖尿病前期", "diabetes": "糖尿病"}}
RELATIONS = {"father": "父亲", "mother": "母亲", "brother": "兄弟", "sister": "姐妹", "son": "儿子", "daughter": "女儿", "sibling": "兄弟姐妹",
             "parent": "父母", "child": "子女"}


def _names(params: dict) -> Dict[str, str]:
    """Display names of the standard codes: checkup items, registry terms, the project's own codes, the omics readouts."""
    from . import observations as OB, registry as RG
    cm, out = OB.codes(), {}
    for sec in ("labs", "vitals", "anthropometrics", "fitness", "wearables"):
        for k, v in cm[sec].items():
            out[v[0]] = ZH.get(k, k)
    for t in list(RG.load()["terms"].values()) + list(RG.load()["qualitative"].values()):
        c = (t.get("input") or {}).get("code")
        if c and not t.get("core"):
            out.setdefault(c, t.get("name_zh"))
    out.update({k: v.split("（")[0] for k, v in cm["lp_codes"].items() if "<" not in k})
    for v in params["omics"]["variables"].values():
        out.update({c: v["name_zh"] for c in v.get("codes", [])})
        out.update({c: f"{v['name_zh']}（与同龄参考之差）" for c in v.get("gap_codes", [])})
    return out


def _clean(s, limit: int = MAX_TEXT) -> str:
    return re.sub(r"\s+", " ", str(s if s is not None else "")).replace("[", "（").replace("]", "）").strip()[:limit]


def _state_text(s, params: dict, limit: int = 300) -> str:
    """Free text without the clauses that speak of habits or genes."""
    words = f"{params['host_llm']['habit_words']}|{params['host_llm']['gene_words']}"
    parts = [x for x in re.split(r"(?<=[；;。，,\n])", str(s or "")) if x.strip() and not re.search(words, x, re.I)]
    return _clean("".join(parts), limit).rstrip("；;，,")


def _fmt(o: dict) -> str:
    if o["code"] in WORDS:
        return WORDS[o["code"]].get(o["value"]) or _clean(o["value"], 60)
    v = f"{o['value']:.4g}" if isinstance(o["value"], float) else _clean(o["value"], 60)
    return f"{v} {_clean(o['unit'], 20)}" if o.get("unit") and o["unit"] not in ("category", "indicator", "0/1", "years_since") else v


def _reference(o: dict) -> str:
    """The report's own reference range and judgement, when the reader kept them: what an unfamiliar test is read against."""
    lo, hi = _num(o.get("ref_low")), _num(o.get("ref_high"))
    rng = "" if lo is None and hi is None else (f"，参考 ≤{hi:.4g}" if lo is None else (f"，参考 ≥{lo:.4g}" if hi is None else f"，参考 {lo:.4g}–{hi:.4g}"))
    judged = _clean(o.get("judged"), 20) if isinstance(o.get("judged"), str) else ""
    return rng + (f"，报告判断：{judged}" if judged else "")


def _home_rows(derived: dict) -> List[Tuple[str, str, bool]]:
    """What home devices measured of the body and no observation carries: (item, text, the formula reads it)."""
    w, d, out = (derived or {}).get("wearables") or {}, (derived or {}).get("data") or {}, []
    hb, series = w.get("home_bp"), d.get("home_bp_series") or []
    if hb:
        out.append(("家庭血压", f"家庭血压：{hb['n']} 次平均 {hb['sbp']:.4g}/{hb['dbp']:.4g} mmHg（{hb['from']} 至 {hb['to']}）", True))
    elif series:
        last = series[-MAX_HISTORY:]
        out.append(("家庭血压", f"家庭血压：最近 {len(last)} 次 {'、'.join(f'{s:.4g}/{b:.4g}' for _, s, b in last)} mmHg（{last[0][0][:10]} 至 {last[-1][0][:10]}）", True))
    g = d.get("cgm_metrics")
    if g:
        out.append(("连续血糖监测", f"连续血糖监测：{g['days']:.3g} 天，平均 {g['mean']:.3g} mmol/L，变异系数 {g['cv_pct']:.3g}%，3.9–7.8 mmol/L 占 {g['titr_3_9_7_8_pct']:.3g}%", False))
    if w.get("spo2_90d") is not None:
        out.append(("夜间血氧", f"手表夜间血氧：近 90 天中位 {w['spo2_90d']:.4g} %", False))
    if w.get("breathing_dist_90d"):
        b = w["breathing_dist_90d"]
        out.append(("夜间呼吸紊乱", f"手表夜间呼吸紊乱：每小时中位 {b['median']:.4g} 次，较高的夜晚 {b['p90']:.4g} 次（近 90 天，{b['nights']} 晚）", False))
    return out


def record_rows(m, params: dict, names: Optional[Dict[str, Optional[str]]] = None) -> List[dict]:
    """Every item of the person's record as {kind, layer, item, text, read}; `read` = the formula has a term for it, or the
    item says nothing beyond "normal". Genetic results the person did not choose to see are left out altogether.

    `names` gives items their display names. A host that passes it also decides what may be shown: a code named null, and
    a local code (LONGPI:) it does not name, are left out with their values, because a local code repeats a report's own
    words and only the host can tell whether those identify somebody."""
    from .engine import sensitive_codes
    from .schema import OPT_IN_WORDS, SECONDARY_WORDS
    from . import registry as RG
    diseases = {k: v.get("name_zh") for k, v in RG.load()["outcomes"].items()}
    known, host, person = dict(_names(params), **{c: n for c, n in (names or {}).items() if n}), params["host_llm"], m.person
    sensitive, prefs = sensitive_codes(m), m.ext.prefs
    words = [w.lower() for w in (() if prefs["show_opt_in"] else OPT_IN_WORDS) + (() if prefs["secondary_findings"] else SECONDARY_WORDS)]
    unwanted = lambda text: any(w in text.lower() for w in words)
    major = tuple("ICD10:" + x for x in host["major_diseases"])
    read_codes = {c for sp in params["omics"]["variables"].values() for c in sp.get("codes", []) + sp.get("gap_codes", [])}
    diagnoses = {"ICD10:" + str(c.get("icd10") or "").strip().upper().replace("ICD10:", ""): c.get("name") for c in person.get("conditions") or []}
    by: Dict[str, List[dict]] = {}
    for o in m.obs.items:
        by.setdefault(o["code"], []).append(o)
    rows: List[dict] = []

    def add(kind, layer, item, text, code, read):
        rows.append({"kind": kind, "layer": layer if kind == "state" else kind, "item": item, "text": text, "code": code, "read": read})

    for code, obs in by.items():
        if names is not None and not names.get(code) and (code in names or code.startswith("LONGPI:")):
            continue
        label = _clean(known.get(code) or (code[7:] if code.startswith("LONGPI:") else code), 60)
        obs = sorted(obs, key=lambda o: o.get("datetime") or "", reverse=True)
        kind = kind_of(code, label, obs[0].get("method") or "", params)
        layer = layer_of(code, label)
        if kind == "gene" and (sensitive(code) or unwanted(f"{label} {code} {' '.join(str(o['value']) for o in obs)}")):
            continue
        if code.startswith("ICD10:") or code.startswith("LP:fh:"):
            if obs[0]["value"] != 1:
                continue
            if code.startswith("LP:fh:"):
                who = "、".join(sorted({RELATIONS.get(o.get("relation"), "亲属") for o in obs}))
                item = f"家族史 {diseases.get(code[6:]) or code[6:]}"
                add(kind, layer, item, f"{item}：{who}", code, True)
                continue
            name = _state_text(diagnoses.get(code), params, 60) if kind == "state" else _clean(diagnoses.get(code), 60)
            when = f"，{obs[0]['datetime'][:7]}" if obs[0].get("datetime") else ""
            add(kind, layer, name or code[6:], f"已确诊：{name or code[6:]}（{code[6:]}{when}）", code, not code.startswith(major))
            continue
        seen, parts = set(), []
        for o in obs:
            key = (o.get("datetime"), str(o["value"]))
            if key not in seen and len(parts) < MAX_HISTORY:
                seen.add(key)
                fl = o.get("flags") or []
                parts.append(f"{_fmt(o)}（{(o.get('datetime') or '日期不详')[:10]}{'，急性期' if 'acute_illness' in fl else ''}{'，用药期间' if 'treated' in fl else ''}{_reference(o)}）")
        add(kind, layer, label, f"{label}：" + "；此前 ".join(parts), code, code in read_codes)
    for item, text, read in _home_rows(getattr(m, "derived", None)):
        add("state", "clinical", item, text, "home:" + item, read)
    # A clock or an organ age is another algorithm's output: the model may consult it, but it does not make the model's
    # answer worth more weight, whether the formula reads that clock or not.
    for r in person.get("methylation") or []:
        t, d = _clean(r.get("clock_type"), 40), str(r.get("date") or "日期不详")[:10]
        if r.get("bio_age") is not None:
            named = t and t.lower() not in ("unknown", "first_generation")
            add("state", "epigenetic", t if named else "生物学年龄", f"{f'甲基化时钟 {t}' if named else '检测机构给出的生物学年龄'}：{float(r['bio_age']):.4g}（{d}）", "methylation:" + t, True)
        for organ, age in (r.get("organs") or {}).items():
            add("state", "epigenetic", f"{_clean(organ, 20)}年龄", f"检测机构给出的{_clean(organ, 20)}年龄：{float(age):.4g} 岁（{d}）", "organ:" + str(organ), True)
    for im in person.get("imaging") or []:
        text = _state_text(im.get("finding"), params)
        if text:
            t = _clean(im.get("type") or "影像", 30)
            plain = all(re.search(host["plain_finding"], x) for x in re.split(r"[；;。，,]", text) if x.strip())
            kind, layer = kind_of("", t, "", params), layer_of("", t)   # the written conclusion of a gut, methylation or genetic test comes this way too
            if kind != "gene" or not unwanted(f"{t} {im.get('finding')}"):
                add(kind, "imaging" if layer == "clinical" else layer, t, f"{t}：{text}（{str(im.get('date') or '日期不详')[:10]}）", "imaging:" + t, plain)
    for med in person.get("medications") or []:
        if med.get("name") and not (med.get("until") and str(med["until"]) < m.as_of.isoformat()):
            t = _clean(med["name"], 40)
            since = f"（自 {str(med['since'])[:7]}）" if med.get("since") else ""
            add("habit" if re.search(host["habit_words"], t, re.I) else "state", "medication", t, f"正在使用 {t}{since}", "medication:" + t, False)
    sm = (person.get("lifestyle") or {}).get("smoking") or {}
    more = [x for x in (f"开始于 {sm.get('start') or sm.get('start_year')}" if (sm.get("start") or sm.get("start_year")) else "",
                        f"每天 {sm['cigs_per_day']} 支" if sm.get("cigs_per_day") is not None else "",
                        f"戒于 {sm.get('quit') or sm.get('quit_year')}" if (sm.get("quit") or sm.get("quit_year")) else "") if x]
    if more:
        add("habit", "habit", "吸烟经过", "吸烟经过：" + "，".join(more), "LP:smoking_status", True)
    if (person.get("lifestyle") or {}).get("sleep_h") is not None:
        add("habit", "habit", "睡眠时长", f"睡眠时长：每晚 {float(person['lifestyle']['sleep_h']):.4g} 小时（自述）", "LP:sleep_selfreport_h", True)
    rows.sort(key=lambda r: (r["code"], r["text"]))
    return rows


# ----------------------------------------------------------------------------- the two requests

def _sha(x) -> str:
    return hashlib.sha256(json.dumps(x, ensure_ascii=False, sort_keys=True).encode("utf-8")).hexdigest()


def _fit(rows: List[dict], host: dict) -> Tuple[List[dict], int]:
    """Rows that fit the size limit; when they do not, the largest omics tables lose their last rows first."""
    kept, size = [], 0
    for r in sorted(rows, key=lambda r: KEEP_FIRST.index(r["layer"])):
        size += len(r["text"].encode("utf-8")) + 40
        if len(kept) >= host["max_rows"] or size > host["max_bytes"]:
            break
        kept.append(r)
    order = {id(r): i for i, r in enumerate(rows)}
    return sorted(kept, key=lambda r: order[id(r)]), len(rows) - len(kept)


def peers_risk20(m) -> float:
    from . import mortality as M
    return 1 - M.at_age(m.ages, m.s_ref[m.scen["central"]], m.age + 20)


def build_input(m, params: dict, names: Optional[Dict[str, Optional[str]]] = None) -> dict:
    """The two requests: instructions, header, rows, and the order of the rows for each run. The orders are seeded by the
    content, so the same record always gives the same requests."""
    h, rows, sex = params["host_llm"], record_rows(m, params, names), "男" if m.sex == "M" else "女"
    head = f"{sex}性，实际年龄 {m.age:.1f} 岁，资料截至 {m.at.isoformat()}。"
    heads = {"age": head, "index": f"{head}中国同龄{sex}性今后 {h['index_years']} 年的死亡概率是 {100 * peers_risk20(m):.1f}%。"}
    out = {"schema": INPUT_SCHEMA, "prompt_version": h["prompt_version"], "runs": h["runs"],
           "names": None if names is None else {o["code"]: names[o["code"]] for o in m.obs.items if o["code"] in names}}
    for task in TASKS:
        mine, omitted = _fit([r for r in rows if task == "index" or r["kind"] == "state"], h)
        body = [{"id": f"r{i + 1}", "layer": r["layer"], "item": r["item"], "read": r["read"],
                 "text": f"（{LAYER_ZH.get(r['layer'], '') if task == 'age' else KIND_ZH[r['kind']]}）{r['text']}"} for i, r in enumerate(mine)]
        sha = _sha([heads[task], [b["text"] for b in body], h["prompt_version"]])
        orders = []
        for k in range(h["runs"]):
            idx = list(range(len(body)))
            random.Random(f"{sha}:{k}").shuffle(idx)
            orders.append(idx)
        out[task] = {"instructions": (PROMPTS / f"{task}.md").read_text(encoding="utf-8"), "header": heads[task], "rows": body, "omitted": omitted,
                     "orders": orders, "sha256": sha}
    return out


def request_text(part: dict, run: int) -> str:
    """The user message of one run (the instructions are the system message)."""
    return part["header"] + "\n" + "\n".join(f"[{part['rows'][i]['id']}] {part['rows'][i]['text']}" for i in part["orders"][run])


# ----------------------------------------------------------------------------- the answers

def prediction(pack: dict, answers: dict, model: str, answered_at: Optional[str] = None) -> dict:
    """person["host_prediction"] from the request and the raw answers {"age": [...], "index": [...]}, nothing changed."""
    out = {"schema": ANSWER_SCHEMA, "model": _clean(model, 60), "prompt_version": pack["prompt_version"], "names": pack.get("names")}
    if answered_at:
        out["answered_at"] = answered_at
    for task in TASKS:
        if isinstance(answers.get(task), list):
            out[task] = {"sha256": pack[task]["sha256"], "runs": answers[task]}
    return out


def _num(x) -> Optional[float]:
    return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) else None


def check_run(run, task: str, lo: float, hi: float, ids: set) -> Tuple[Optional[dict], str]:
    """One answer: the number inside its range and at least one reason that rests on rows the model was shown."""
    key, words = TASKS[task]
    if not isinstance(run, dict):
        return None, "不是 JSON 对象"
    v = _num(run.get(key))
    if v is None or not lo <= v <= hi:
        return None, "数值缺失或超出范围"
    good = []
    for r in run.get("reasons") if isinstance(run.get("reasons"), list) else []:
        cited = r.get("rows") if isinstance(r, dict) else None
        if isinstance(cited, list) and cited and all(isinstance(x, str) and x in ids for x in cited) and r.get("direction") in words:
            good.append({"rows": cited[:12], "direction": r["direction"], "why": _clean(r.get("why"), 80)})
    if not good:
        return None, "没有能对应到资料行的理由"
    a, b = _num(run.get("low")), _num(run.get("high"))
    ok = a is not None and b is not None and a <= v <= b
    return {"value": v, "low": a if ok else None, "high": b if ok else None, "reasons": good}, ""


def limits(m, params: dict, task: str) -> Tuple[float, float]:
    gap = params["host_llm"]["max_abs_gap_years"]
    return (max(1.0, m.age - gap), m.age + gap) if task == "age" else (0.01, 99.9)


def read_answers(m, params: dict, names: Optional[Dict[str, Optional[str]]] = None) -> dict:
    """Checked answers of person["host_prediction"]: {"age": {...} | None, "index": {...} | None, "note": why not}.

    An answer counts only for the record it was given: the request is built again and its hash compared, so a prediction
    made before a new blood test (or with another prompt) is not carried over."""
    h, doc = params["host_llm"], m.person.get("host_prediction")
    out = {"age": None, "index": None, "note": "", "model": None, "prompt_version": None, "answered_at": None}
    if not doc:
        return dict(out, note="还没有 host LLM 的预测，使用公式结果")
    if not isinstance(doc, dict) or doc.get("schema") != ANSWER_SCHEMA:
        return dict(out, note="host LLM 的预测格式不对，使用公式结果")
    out.update({k: _clean(doc.get(k), 60) or None for k in ("model", "prompt_version", "answered_at")})
    pack, notes = build_input(m, params, names if names is not None else doc.get("names")), []
    for task in TASKS:
        part, zh = doc.get(task), "身体年龄" if task == "age" else "未来风险"
        if not isinstance(part, dict):
            continue
        if part.get("sha256") != pack[task]["sha256"]:
            notes.append(f"{zh}的预测对应的是另一份资料，不采用")
            continue
        rows = pack[task]["rows"]
        name, (lo, hi), good, bad = {r["id"]: r["item"] for r in rows}, limits(m, params, task), [], []
        for run in (part.get("runs") if isinstance(part.get("runs"), list) else [])[: 2 * h["runs"]]:
            x, why = check_run(run, task, lo, hi, set(name))
            (good if x else bad).append(x or why)
        if len(good) < h["min_valid_runs"]:
            notes.append(f"{zh}的预测只有 {len(good)} 次有效，至少要 {h['min_valid_runs']} 次")
            continue
        bias = float(h.get("bias_years", 0.0)) if task == "age" else 0.0     # what the backtest found the average person is told too much
        vals = [x["value"] - bias for x in good]
        mid = statistics.median(vals)
        best = min(good, key=lambda x: abs(x["value"] - bias - mid))
        out[task] = {"value": round(mid, 2), "runs": [round(v, 2) for v in vals], "n_valid": len(good), "n_rejected": len(bad),
                     "rejected_why": sorted(set(bad)), "spread": round(statistics.pstdev(vals), 2), "sha256": part["sha256"],
                     "reasons": [dict(r, items=[name[i] for i in r["rows"]]) for r in best["reasons"]], "unread": unread_layers(rows, params)}
    out["note"] = "；".join(notes)
    return out


def unread_layers(rows: List[dict], params: dict) -> List[str]:
    """Layers with enough items the formula cannot read; they are what makes the host's answer worth more weight."""
    h, n = params["host_llm"], {}
    for r in rows:
        if r["layer"] in h["unread_layers"] and not r["read"]:
            n[r["layer"]] = n.get(r["layer"], 0) + 1
    # one imaging finding or one major diagnosis says something by itself; the other layers need several items
    return sorted(k for k, v in n.items() if v >= (1 if k in ("imaging", "disease") else h["unread_min_rows"]))


def age_weight(unread: List[str], params: dict) -> Tuple[float, str]:
    tier = "basic" if not unread else ("unread" if len(unread) == 1 else "rich")
    return float(params["host_llm"]["w_age"][tier]), tier


def implied_ratio(p20: float, s_ref20: float, s2: float) -> float:
    """The constant hazard ratio under which the 20-year risk is p20 (inverse of the frailty survival formula)."""
    q = s_ref20 ** -s2 - 1
    return ((1 - p20) ** -s2 - 1) / q if q > 0 else 1.0

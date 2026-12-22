#!/usr/bin/env python3
"""Copy the refitted coefficients and the backtested weights of model 2 into data/params_v2.json and freeze the registry.

Usage: apply_model2.py <results_dir> <skill_dir> <version>

Reads nhanes_state_calibration.json and, when it is there, host_llm_backtest.json (evidence/backtest/analyse.py).
Sets no status to "live": that is for the health advisers to decide (references/model_v2.md).
"""
import json
import math
import sys
from pathlib import Path

RES, SKILL, VERSION = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
sys.path.insert(0, str(SKILL / "scripts"))
from lp import registry as RG  # noqa: E402

FILE = SKILL / "data" / "params_v2.json"
par = json.loads(FILE.read_text(encoding="utf-8"))
r = json.loads((RES / "nhanes_state_calibration.json").read_text(encoding="utf-8"))
if r["n_total"] < 30000 or r["methylation"]["n"] < 1500:
    raise SystemExit("this is not the full NHANES file")

# ---------------------------------------------------------------- the blood clock and the body domains
c, cr = r["calibration"], r["clock_residual"]
par["calibration"] = {
    "status": "refitted", "source": r["source"],
    "gap": {k: c["gap"][k] for k in ("knots", "slopes", "slopes_sd")},
    **{k: {d: {x: v[x] for x in ("value", "sd", "rule", "basis")} for d, v in c[k].items()} for k in ("with_clock", "without_clock")},
    "clock_residual": {"age_mid": [round((b["age_lo"] + b["age_hi"]) / 2, 1) for b in cr["by_age"]], "sd": [b["sd"] for b in cr["by_age"]],
                       "source": f"NHANES 1999-2018, n {cr['n']:,}, {cr['deaths']:,} deaths (evidence/scripts/nhanes_state_calibration.py)"},
    "note_zh": f"身体项系数用 NHANES 1999–2018 的 {r['n_total']:,} 人重新拟合，模型里没有吸烟、饮酒和睡眠。"}

# ---------------------------------------------------------------- the methylation clocks
m = r["methylation"]
where = "evidence/results/nhanes_state_calibration.json"
variables = par["omics"]["variables"]
for name in ("GrimAge2", "GrimAge", "DNAm PhenoAge", "Hannum", "Horvath"):
    x = m["clocks"][name]
    variables[name].update({"ref": x["ref"], "on_lp": x["on_lp"], "sd_resid": x["sd_resid"], "beta": round(max(x["beta"], 0.0), 6), "beta_se": round(x["beta_se"], 6),
                            "source": f"{where}: {name}"})
    if x["other_race_mean_resid"] is not None:
        variables[name]["s_pop"] = round(abs(x["other_race_mean_resid"]), 2)
# DunedinPACE was not released: the strength per SD and the overlap with blood are those of its predecessor, on the newer clock's scale.
x, pace, sd = m["clocks"]["DunedinPoAm"], variables["DunedinPACE"], 0.13
slope = math.sqrt(max(x["r2_explained_by_lp"], 0.0)) * sd / m["lp_sd"]
resid = sd * math.sqrt(1 - x["r2_explained_by_lp"])
pace.update({"on_lp": {"intercept": round(-slope * m["lp_mean"], 4), "lp": round(slope, 4), "age": 0.0, "male": 0.0}, "sd_resid": round(resid, 4),
             "beta": round(max(x["beta_per_sd"], 0.0) / resid, 4), "beta_se": round(1.25 * x["se_per_sd"] / resid, 4),
             "source": f"每个标准差的强度取 {where} 里上一代 DunedinPoAm 的结果（HR {math.exp(x['beta_per_sd']):.3f}），标准误放大 1.25 倍；参考均值按 HRS 2016 的 1.02"
                       "（平均约 70 岁，Faul 2023，PMID 36802439）和 45 岁为 1 的定标取线性，标准差取 0.13"})
measured = {frozenset("DunedinPACE" if n == "DunedinPoAm" else n for n in k.split("|")): v for k, v in m["corr"].items()}
for k in par["omics"]["corr"]:
    par["omics"]["corr"][k] = measured[frozenset(k.split("|"))]
par["omics"]["corr_basis"] = "nhanes"
par["omics"]["corr_note_zh"] = "各时钟扣除血液和体征之后剩余部分之间的相关，同一批 NHANES 样本实测；DunedinPACE 用 DunedinPoAm 代"

# ---------------------------------------------------------------- how much of a habit the measurements already show
e = r["expressed"]
clip = lambda v: round(min(max(v["share"], 0.0), 0.9), 2)
share = par["habits"]["expressed_share"]
share["smoking"] = {"clock": clip(e["smoking_in_blood"]), "methylation": clip(e["smoking_in_methylation"])}
share["sleep"]["clock"] = clip(e["sleep_in_blood"])
pct = lambda v: f"{100 * v['share']:.0f}%（80% 区间 {100 * v['lo']:.0f}–{100 * v['hi']:.0f}%）"
share.update({"basis": "nhanes", "source": f"{where}：吸烟的斜率在加入血液年龄后下降 {pct(e['smoking_in_blood'])}，在血液和体征之外再加入 GrimAge2 后下降 "
                                           f"{pct(e['smoking_in_methylation'])}；睡眠在加入血液年龄后下降 {pct(e['sleep_in_blood'])}。"})

# ---------------------------------------------------------------- the weight of the host model
host, test = par["host_llm"], RES / "host_llm_backtest.json"
if test.exists():
    b = json.loads(test.read_text(encoding="utf-8"))
    if b["partial"] or b["prompt_version"] != host["prompt_version"]:
        raise SystemExit("the backtest is unfinished, or was run with another prompt")
    q, base = b["quality"]["basic"], b["basic"]
    bias = q["mean_gap_years"]
    host.update({"w_age": b["w_age"], "unread_layers": b["unread_layers"], "bias_years": bias if abs(bias) > 0.5 else 0.0,
                 "w_index": b.get("index", {}).get("w_index", 0.0), "llm_sd_years": q["sd_gap_years"], "basis": "backtested", "backtest_model": b["model"],
                 "source": f"evidence/results/host_llm_backtest.json：NHANES 1999–2002 的 {base['n']:,} 名 50–84 岁成人，{base['deaths']:,} 人去世；方案见 evidence/backtest/PROTOCOL.md",
                 "w_age_note_zh": "按回测方案里事先定好的规则得出。basic：只有公式能读的资料；unread：另有一类公式读不了、且已通过检验的资料；rich：两类以上，没有单独检验，取与 unread 相同",
                 "status_note_zh": "权重已回测，等长寿师确认后切换"})
par["version"] = VERSION
FILE.write_text(json.dumps(par, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")
RG.freeze(version=VERSION, root=SKILL / "registry")
print(json.dumps({"gap": par["calibration"]["gap"], "with_clock": {k: v["value"] for k, v in par["calibration"]["with_clock"].items()},
                  "omics": {k: [v.get("beta"), v.get("sd_resid")] for k, v in variables.items()}, "corr": par["omics"]["corr"], "expressed": share,
                  "host": {k: host.get(k) for k in ("w_age", "w_index", "bias_years", "unread_layers", "basis")}}, ensure_ascii=False, indent=1))

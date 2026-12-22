#!/usr/bin/env python3
"""LongPi report command line (standard library only, Python 3.9+).

  longpi_report.py check   person.json                  validate inputs, list what is missing
  longpi_report.py host-input person.json -o host_input.json    what the host model reads before it predicts (model 2)
  longpi_report.py host-output host_input.json answers.json --person person.json   put its checked answers into person.json
  longpi_report.py compute person.json -o results.json  run the engine (adds chart series; --model 2 puts model 2 on top)
  longpi_report.py facts   results.json                 compact fact sheet for writing the narrative
  longpi_report.py render  results.json narrative.json -o report.html
  longpi_report.py demo    [-o outdir]                  synthetic example end to end

Paths inside person.json (wearable exports, CGM, BP logs) are relative to the person file.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from lp import derive as DV  # noqa: E402
from lp import engine as EN  # noqa: E402
from lp import host_llm as HL  # noqa: E402
from lp import render as RD  # noqa: E402
from lp import schema as SC  # noqa: E402
from lp import state_age as SA  # noqa: E402
from lp import v2 as V2  # noqa: E402

SKILL = HERE.parent


def cmd_check(a) -> int:
    person = json.loads(Path(a.person).read_text(encoding="utf-8"))
    rep = SC.check(person, Path(a.person).parent)
    print(json.dumps(rep, ensure_ascii=False, indent=1))
    return 0 if not rep["errors"] else 2


def cmd_host_input(a) -> int:
    """The two requests for the host model, without any result of the formula in them."""
    pfile = Path(a.person)
    person = json.loads(pfile.read_text(encoding="utf-8"))
    rep = SC.check(person, pfile.parent)
    if rep["errors"]:
        print(json.dumps(rep, ensure_ascii=False, indent=1))
        return 2
    names = json.loads(Path(a.names).read_text(encoding="utf-8")) if a.names else None
    pack = HL.build_input(EN.Model(person, DV.derive(person, pfile.parent), n_draws=20), SA.params(), names)
    Path(a.output).write_text(json.dumps(pack, ensure_ascii=False, indent=1), encoding="utf-8")
    if a.texts:                                              # one ready-to-read text per run, for a host that works from files
        out = Path(a.texts)
        out.mkdir(parents=True, exist_ok=True)
        for task in HL.TASKS:
            for k in range(pack["runs"]):
                (out / f"{task}_{k + 1}.md").write_text(pack[task]["instructions"] + "\n---\n\n" + HL.request_text(pack[task], k) + "\n", encoding="utf-8")
    print(f"wrote {a.output}: {len(pack['age']['rows'])} rows for the age, {len(pack['index']['rows'])} for the 120 Index, {pack['runs']} runs each")
    return 0


def cmd_host_output(a) -> int:
    """answers.json: {"model": "...", "age": [answer, ...], "index": [answer, ...]}; writes person.json: host_prediction."""
    pack, got = (json.loads(Path(x).read_text(encoding="utf-8")) for x in (a.input, a.answers))
    pfile = Path(a.person)
    person = json.loads(pfile.read_text(encoding="utf-8"))
    person["host_prediction"] = HL.prediction(pack, got, got.get("model") or a.model)
    seen = HL.read_answers(EN.Model(person, DV.derive(person, pfile.parent), n_draws=20), SA.params())
    pfile.write_text(json.dumps(person, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    for task in HL.TASKS:
        x = seen[task]
        print(f"{task}: " + (f"{x['n_valid']} valid, {x['n_rejected']} rejected, median {x['value']}" if x else "not usable"))
    if seen["note"]:
        print(seen["note"])
    return 0 if seen["age"] else 2


def cmd_compute(a) -> int:
    pfile = Path(a.person)
    person = json.loads(pfile.read_text(encoding="utf-8"))
    rep = SC.check(person, pfile.parent)
    if rep["errors"]:
        print(json.dumps(rep, ensure_ascii=False, indent=1))
        return 2
    derived = DV.derive(person, pfile.parent)
    res = EN.run(person, derived, n_draws=a.draws, seed=a.seed)
    new = res["v2"]["results"]
    if getattr(a, "model", 1) == 2:
        res = V2.promote(res)
    out = {"results": res, "data": derived["data"], "wearables": derived["wearables"],
           "person_meta": {"code": person["person"].get("code", ""), "synthetic": bool(person.get("synthetic")),
                           "label": person["person"].get("label", "")},
           "checks": rep}
    Path(a.output).write_text(json.dumps(out, ensure_ascii=False, indent=1), encoding="utf-8")
    la, bh = res["longpi_age"], res["index120"]["behavior"]
    print(f"LongPi Age {la['value']['median']} (80% {la['value']['p10']}-{la['value']['p90']}), chrono {la['chrono']}; "
          f"120 Index {bh['total_index']['median']} (body state {bh['state_index']} + behaviour {bh['behavior_points']:+})")
    h = new["longpi_age"]["host_llm"]
    print(f"model 2 ({res['v2']['status']}): LongPi Age {new['longpi_age']['value']['median']}, 120 Index {new['index120']['weighted_index']['median']}; "
          f"formula {new['longpi_age']['formula']['value']['median']}, "
          + (f"host model {h['value']} at weight {h['weight']}" + (f"; {h['review_why']}" if h["review"] else "") if h["used"] else h["note"]))
    print(f"wrote {a.output}")
    return 0


def cmd_facts(a) -> int:
    out = json.loads(Path(a.results).read_text(encoding="utf-8"))
    print(SC.fact_sheet(out))
    return 0


def cmd_render(a) -> int:
    out = json.loads(Path(a.results).read_text(encoding="utf-8"))
    ev = out.get("results", {}).get("engine_version")
    if ev != EN.ENGINE_VERSION:
        print(f"results.json 由引擎 {ev} 生成，当前为 {EN.ENGINE_VERSION}：请先重新运行 compute", file=sys.stderr)
        return 2
    narrative = json.loads(Path(a.narrative).read_text(encoding="utf-8")) if a.narrative else {}
    problems = SC.check_narrative(narrative, out)
    blocking = SC.structure_problems(narrative) + [x for x in problems if x.startswith("本人未选择")]
    if problems:
        print("narrative problems:\n- " + "\n- ".join(problems), file=sys.stderr)
        if a.strict or blocking:
            return 2
    from lp import params as PR
    params = PR.load()
    evidence = json.loads((SKILL / "data" / "evidence_summary.json").read_text(encoding="utf-8")) \
        if (SKILL / "data" / "evidence_summary.json").exists() else None
    pm = out.get("person_meta", {})
    meta = {"title": a.title or "LongPi 报告", "person_label": pm.get("label") or pm.get("code", ""),
            "synthetic": pm.get("synthetic", False),
            "banner": narrative.get("banner") or ("⚠ 演示页：全部数值为程序生成的虚构数据，不对应任何真实个人。" if pm.get("synthetic") else ""),
            "footer": narrative.get("footer", "")}
    RD.render(out["results"], dict(out["data"], wearables=out.get("wearables", {})), narrative, meta, params, evidence, Path(a.output),
              base=Path(a.narrative).resolve().parent if a.narrative else None)
    print(f"wrote {a.output}")
    return 0


def cmd_demo(a) -> int:
    outdir = Path(a.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    ex = SKILL / "examples"
    ns = argparse.Namespace(person=str(ex / "demo_person.json"), output=str(outdir / "results.json"), draws=a.draws, seed=20261024)
    if cmd_compute(ns):
        return 2
    nr = ex / "demo_narrative.json"
    return cmd_render(argparse.Namespace(results=str(outdir / "results.json"), narrative=str(nr) if nr.exists() else None,
                                         output=str(outdir / "report.html"), title="LongPi Demo", strict=False))


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("check"); p.add_argument("person"); p.set_defaults(f=cmd_check)
    p = sub.add_parser("compute"); p.add_argument("person"); p.add_argument("-o", "--output", default="results.json")
    p.add_argument("--draws", type=int, default=2000); p.add_argument("--seed", type=int, default=20261024); p.set_defaults(f=cmd_compute)
    p.add_argument("--model", type=int, choices=(1, 2), default=1, help="which model's numbers go on the top level (default 1 while model 2 is in shadow)")
    p = sub.add_parser("host-input"); p.add_argument("person"); p.add_argument("-o", "--output", default="host_input.json")
    p.add_argument("--names", help="JSON object: code -> display name, for items without a standard code")
    p.add_argument("--texts", help="also write one text file per run into this folder"); p.set_defaults(f=cmd_host_input)
    p = sub.add_parser("host-output"); p.add_argument("input"); p.add_argument("answers"); p.add_argument("--person", required=True)
    p.add_argument("--model", default="", help="name of the model that answered"); p.set_defaults(f=cmd_host_output)
    p = sub.add_parser("facts"); p.add_argument("results"); p.set_defaults(f=cmd_facts)
    p = sub.add_parser("render"); p.add_argument("results"); p.add_argument("narrative", nargs="?")
    p.add_argument("-o", "--output", default="report.html"); p.add_argument("--title"); p.add_argument("--strict", action="store_true")
    p.set_defaults(f=cmd_render)
    p = sub.add_parser("demo"); p.add_argument("-o", "--outdir", default="longpi_demo_out"); p.add_argument("--draws", type=int, default=1500)
    p.set_defaults(f=cmd_demo)
    a = ap.parse_args(argv)
    return a.f(a)


def _guarded(argv=None) -> int:
    """One-line errors for users; LONGPI_DEBUG=1 shows the traceback."""
    import os
    try:
        return main(argv)
    except SystemExit:
        raise
    except Exception as e:  # noqa: BLE001
        if os.environ.get("LONGPI_DEBUG"):
            raise
        print(f"出错：{type(e).__name__}: {e}（设置 LONGPI_DEBUG=1 查看详情）", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(_guarded())

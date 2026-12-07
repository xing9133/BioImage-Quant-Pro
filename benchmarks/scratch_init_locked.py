"""Locked cross-subset comparison; Init was not used in candidate selection.
Public BBBC019 same collection, only two single-well experiments; descriptive.
No parameters or algorithm selection are changed using Init results.
"""
import json,urllib.request,hashlib
from pathlib import Path
from scratch_development import evaluate_archive
from bbbc019_scratch import URLS,SETTINGS,EXPECTED

DATASET="Init"
CANDIDATE="entropy"
MODES=("fixed",CANDIDATE)
LOCKED_SETTINGS={"threshold":.03,"window":15,"closing":3,"orientation":"vertical"}
TARGET_DICE=.90

def main():
    if SETTINGS!=LOCKED_SETTINGS:raise ValueError("Locked settings changed")
    req=urllib.request.Request(URLS[DATASET],headers={"User-Agent":"BioImage-Quant-Pro research benchmark"})
    with urllib.request.urlopen(req,timeout=60) as response:raw=response.read(150000001)
    if len(raw)>150000000:raise ValueError("Archive exceeds download budget")
    d=evaluate_archive(DATASET,raw,MODES)
    complete=not d["failures"] and all(d["summary"].get(m,{}).get("evaluated")==EXPECTED[DATASET] for m in MODES)
    b=d["summary"].get("fixed",{});c=d["summary"].get(CANDIDATE,{})
    gate=complete and c["mean_dice"]>=TARGET_DICE and c["mean_dice"]>=b["mean_dice"] and c["mean_absolute_area_error_pp"]<=b["mean_absolute_area_error_pp"]
    report={"schema":1,"status":"review_required" if complete else "incomplete",
            "candidate":CANDIDATE,"settings":LOCKED_SETTINGS,"factor":1.0,
            "selection_source":"BBBC019 Melanoma/HEK293/MDCK retrospective development run 47850994005",
            "selection_rule":"Equal-subset mean Dice, prefer balanced improvement; no Init feedback",
            "target_mean_dice":TARGET_DICE,"descriptive_gate_met":bool(gate),
            "dataset":d,"limitations":"Public cross-subset check, only two experiments, no prospective biological generalization, no automatic promotion. Gate is engineering target, not publication certification."}
    with Path("scratch_init_report.json").open("x",encoding="utf-8") as f:json.dump(report,f,indent=2,allow_nan=False)
    print(json.dumps({**{k:v for k,v in report.items() if k!="dataset"},"dataset":{k:v for k,v in d.items() if k not in ("rows","failures")}},indent=2))
    if not complete:
        print("INCOMPLETE DATASET DIAGNOSTICS:")
        print(json.dumps(d["failures"],ensure_ascii=False,indent=2))
        print("Actual paired references:",d["paired"],"expected:",EXPECTED[DATASET])
        raise SystemExit(2)
if __name__=="__main__":main()

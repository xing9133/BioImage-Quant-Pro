"""Local predeclared multi-dataset validation campaign; no tuning or remote calls."""
import csv,json
from pathlib import Path
from .workspace import write_json,digest
from .adaptive import canonical
from .algorithm_compare import file_hash,check_inputs
from .sample_manager import columns
from .reference_validation import run as scalar_run
from .pair_validation import validate_job as paired_run
from .channel_validation import run as channel_run,LAYERS
from .source_studio import studio_fingerprint

def _path(base,value):
    return (base/Path(value)).resolve()

def freeze_campaign(plan_path,output):
    """Bind dataset declarations, task JSONs and all input/reference files."""
    plan_path=Path(plan_path).resolve();plan=json.loads(plan_path.read_text(encoding="utf-8"))
    if plan.get("schema")!=1 or not 1<=len(plan.get("datasets",[]))<=50:raise ValueError("Require 1–50 declared datasets")
    jobs=[];seen=set()
    for d in plan["datasets"]:
        ident=d["id"]
        if not isinstance(ident,str) or not ident or ident in seen:raise ValueError("Unique dataset ID required")
        seen.add(ident)
        if d.get("data_kind") not in ("real","synthetic") or not all(isinstance(d.get(k),str) and d[k].strip() for k in ("origin","license_or_permission")):raise ValueError("Declare origin, data kind and reuse permission")
        mode=d["mode"]
        if mode not in ("scalar","paired","channel_masks"):raise ValueError("Unsupported validation mode")
        jp=_path(plan_path.parent,d["job"]);ref=_path(plan_path.parent,d["reference_csv"])
        job=json.loads(jp.read_text(encoding="utf-8"))
        if job.get("schema")!=1 or not job["cases"]:raise ValueError("Invalid/empty job")
        if mode=="paired" and job["assay"] not in ("puncta_pair","tandem"):raise ValueError("Paired mode requires paired assay")
        if mode=="channel_masks" and job["assay"] not in LAYERS:raise ValueError("Channel-mask mode requires coloc or amyloid_spatial")
        if any(job["settings"].get(k) is not None for k in ("source_plugin","pair_sources")):raise ValueError("Campaign currently accepts built-in jobs only; use dedicated registered source holdout")
        if mode=="scalar" and not isinstance(d.get("metric"),str):raise ValueError("Scalar metric required")
        files={str(jp):file_hash(jp),str(ref):file_hash(ref)}
        req,opt=columns(job["assay"],job["settings"]);input_hashes=set()
        for c in job["cases"]:
            for k in set(req+opt)|{"cells","labels_a","labels_b","green_labels"}:
                if c.get(k):
                    p=Path(c[k])
                    if not p.is_absolute():raise ValueError("Job image and mask paths must be absolute")
                    h=file_hash(p);files[str(p.resolve())]=h;input_hashes.add(h)
        with ref.open(encoding="utf-8-sig",newline="") as f:rows=list(csv.DictReader(f))
        def key(c):return tuple(c[k] for k in ("group","replicate","field"))
        if len(rows)!=len(job["cases"]) or len({key(r) for r in rows})!=len(rows) or {key(r) for r in rows}!={key(c) for c in job["cases"]}:raise ValueError("Reference IDs must exactly match job")
        for row in rows:
            if row.get("partition")!="test":raise ValueError("Campaign reference rows must be declared test only")
            if mode=="channel_masks" and not all(row.get(k) for k in LAYERS[job["assay"]]):raise ValueError("Every channel requires a reference mask")
            for k in ("mask","mask_a","mask_b","mask_c"):
                if row.get(k):
                    p=_path(ref.parent,row[k]);h=file_hash(p)
                    if h in input_hashes:raise ValueError("Reference duplicates an input")
                    files[str(p)]=h
        jobs.append({"id":ident,"data_kind":d["data_kind"],"origin":d["origin"],"license_or_permission":d["license_or_permission"],
                     "mode":mode,"metric":d.get("metric"),"assay":job["assay"],"job":job,"reference_csv":str(ref),"files":files})
    frozen={"schema":1,"runtime":studio_fingerprint(),"datasets":jobs,"plan_sha256":file_hash(plan_path),
            "limitations":"User declarations of independence, provenance and license require review. Frozen hashes do not certify authenticity."}
    write_json(Path(output),{"campaign":frozen,"sha256":digest(canonical(frozen))})
    return frozen

def run_campaign(lock_path,output,confirmed=False):
    if confirmed is not True:raise ValueError("Explicit confirmation of independent test data and permission required")
    raw=json.loads(Path(lock_path).read_text(encoding="utf-8"));plan=raw["campaign"]
    if raw["sha256"]!=digest(canonical(plan)):raise ValueError("Campaign lock changed")
    if plan.get("runtime")!=studio_fingerprint():raise ValueError("Campaign runtime changed; freeze again before evaluating unseen data")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    write_json(out/"campaign_started.json",{"lock_sha256":file_hash(lock_path),"status":"attempted"})
    rows=[]
    for i,d in enumerate(plan["datasets"],1):
        folder=out/f"dataset_{i:03d}"
        row={k:d[k] for k in ("id","assay","data_kind","origin","license_or_permission")}
        try:
            check_inputs(d["files"])
            if d["mode"]=="scalar":
                r=scalar_run(d["job"],d["reference_csv"],folder,d["metric"])
                row.update(expected_fields=r["expected_fields"],evaluated_fields=r["valid_fields"],
                           mask_fields_expected=r["mask_fields_expected"],mask_fields_evaluated=r["mask_fields_evaluated"],
                           metrics={"replicate_agreement":r["replicate_agreement"],"mean_mask_dice":r["mean_mask_dice"],"mean_mask_object_f1":r["mean_mask_object_f1"]})
                complete=r["expected_fields"]==r["valid_fields"] and r["mask_fields_expected"]==r["mask_fields_evaluated"]
            elif d["mode"]=="channel_masks":
                r=channel_run(d["job"],d["reference_csv"],folder)
                row.update(expected_fields=len(d["job"]["cases"]),evaluated_fields=len(r["fields"]),metrics=r["aggregate"])
                complete=r["status"]=="review_required"
            else:
                r=paired_run(d["job"],d["reference_csv"],folder)
                row.update(expected_fields=len(d["job"]["cases"]),evaluated_fields=len(r["fields"]),metrics=r["aggregate"])
                complete=len(r["fields"])==len(d["job"]["cases"])
            check_inputs(d["files"])
            row["status"]="review_required" if complete else "incomplete"
        except Exception as ex:
            row.pop("metrics",None)
            row.update(status="failed",error=type(ex).__name__+": "+str(ex),evaluated_fields=0)
        rows.append(row)
    report={"schema":1,"status":"review_required" if all(r["status"]=="review_required" for r in rows) else "incomplete",
            "datasets":rows,"real_fields_evaluated":sum(r.get("evaluated_fields",0) for r in rows if r["data_kind"]=="real"),
            "synthetic_fields_evaluated":sum(r.get("evaluated_fields",0) for r in rows if r["data_kind"]=="synthetic"),
            "limitations":"Counts reflect declared data kind, not independent authentication. No automated scientific pass, threshold selection or promotion. Failed datasets retained."}
    write_json(out/"campaign_report.json",report);return report

def main():
    import argparse
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest="command",required=True)
    f=sub.add_parser("freeze");f.add_argument("plan");f.add_argument("output")
    r=sub.add_parser("run");r.add_argument("lock");r.add_argument("output");r.add_argument("--confirm-independent",action="store_true")
    a=p.parse_args()
    if a.command=="freeze":freeze_campaign(a.plan,a.output)
    else:
        result=run_campaign(a.lock,a.output,a.confirm_independent)
        print(json.dumps(result,ensure_ascii=False,indent=2))
        if result["status"]!="review_required":raise SystemExit(2)
if __name__=="__main__":main()

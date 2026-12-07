"""Explicitly reviewed content-addressed source entries. Never import candidate code."""
import json
from pathlib import Path
from copy import deepcopy
from dataclasses import asdict
from .adaptive import canonical
from .source_studio import inspect_source,studio_fingerprint,IMAGE_ID
from .source_loop import nondegrading,rank
from .core import Parameters
from .workspace import digest,write_json,now
from . import __version__

def fixed_settings(settings,assay=None):
    from .source_nuclear import NUCLEAR_ASSAYS
    if assay in NUCLEAR_ASSAYS:return {k:v for k,v in settings.items() if k not in ("roi","source_plugin")}
    p=Parameters(**settings.get("parameters",{}))
    return {"min_area":p.min_area,"pixel_size_um":p.pixel_size_um,
            **{k:settings.get(k) for k in ("max_area","min_circularity","max_circularity")}}

def register_source(trial,registry,name,reviewer,confirmed=False):
    if confirmed is not True:raise ValueError("Explicit code and validation review required")
    for v in (name,reviewer):
        if not isinstance(v,str) or not v.strip() or len(v)>120:raise ValueError("Name/reviewer required, max 120 characters")
    trial,registry=Path(trial),Path(registry)
    raw=(trial/"source_lock.json").read_bytes();lock=json.loads(raw)
    if digest(raw)!=json.loads((trial/"lock_hash.json").read_text())["sha256"] or lock["fingerprint"]!=studio_fingerprint():raise ValueError("Lock or runtime changed")
    src=(trial/"candidate.py").read_bytes();info=inspect_source(src.decode("utf-8"))
    evraw=(trial/"source_evaluation.json").read_bytes();ev=json.loads(evraw)
    if info["source_sha256"]!=lock["source_sha256"] or ev["source_sha256"]!=lock["source_sha256"] or ev["lock_sha256"]!=digest(raw) or ev["image_id"]!=lock["image_id"] or ev["status"]!="review_required":raise ValueError("Evaluation does not match source lock")
    if not nondegrading(ev["candidate"],ev["baseline"]) or rank(ev["candidate"])<=rank(ev["baseline"]):raise ValueError("Independent test must show improvement with no degradation of the three metrics")
    if not nondegrading(lock["candidate"],lock["baseline"]):raise ValueError("Calibration did not meet non-degradation gate")
    job=lock["job"]
    from .source_nuclear import SOURCE_ASSAYS
    if job["assay"] not in SOURCE_ASSAYS or not IMAGE_ID.fullmatch(lock["image_id"]):raise ValueError("Invalid assay/image")
    entry={"schema":1,"name":name.strip(),"reviewer":reviewer.strip(),"approved_utc":now(),"status":"user_reviewed_local_candidate",
           "assay":job["assay"],"software_version":__version__,"fingerprint":lock["fingerprint"],"source":src.decode("utf-8"),"source_sha256":info["source_sha256"],"image_id":lock["image_id"],
           "fixed_settings":fixed_settings(job["settings"],job["assay"]),"baseline_parameters":asdict(Parameters(**job["settings"].get("parameters",{}))),
           "calibration":{k:lock[k]["metrics"] for k in ("baseline","candidate")},"holdout":{k:ev[k]["metrics"] for k in ("baseline","candidate")},
           "holdout_independent_repeats":ev["candidate"]["independent_repeats"],"evaluation_sha256":digest(evraw),"limitations":"Local user-reviewed candidate; not general scientific validation or security certification."}
    ident=digest(canonical(entry));registry.mkdir(parents=True,exist_ok=True);path=registry/(ident+".json")
    write_json(path,entry)
    return path

def load_source(path,expected=None,check_runtime=True):
    path=Path(path)
    if path.stat().st_size>128000:raise ValueError("Registry entry too large")
    entry=json.loads(path.read_text(encoding="utf-8"))
    ident=digest(canonical(entry))
    if path.stem!=ident or (expected is not None and expected!=ident) or entry.get("schema")!=1 or entry.get("status")!="user_reviewed_local_candidate":raise ValueError("Registry entry changed or invalid")
    if inspect_source(entry["source"])["source_sha256"]!=entry["source_sha256"] or not IMAGE_ID.fullmatch(entry["image_id"]):raise ValueError("Candidate source or image invalid")
    if check_runtime and (entry["software_version"]!=__version__ or entry["fingerprint"]!=studio_fingerprint()):raise ValueError("Runtime changed; revalidate source before use")
    return entry

def for_job(assay,settings):
    spec=settings.get("source_plugin")
    if not isinstance(spec,dict) or set(spec)!={"path","id"}:raise ValueError("Invalid source plugin reference")
    entry=load_source(spec["path"],spec["id"])
    if assay!=entry["assay"] or fixed_settings(settings,entry["assay"])!=entry["fixed_settings"]:raise ValueError("Assay, pixel calibration or validated size/shape filters changed")
    return entry

def export_source_job(path,job,output,choice="candidate"):
    if choice not in ("candidate","baseline"):raise ValueError("Unknown version choice")
    entry=load_source(path,check_runtime=choice=="candidate")
    if entry["assay"]!=job["assay"]:raise ValueError("Assay mismatch")
    result=deepcopy(job);settings=result["settings"]
    if fixed_settings(settings,entry["assay"])!=entry["fixed_settings"]:raise ValueError("Use matching validated scale and filters; recalibrate for changed settings")
    settings.pop("source_plugin",None)
    if entry["assay"] in ("transwell","colony"):settings["parameters"]=deepcopy(entry["baseline_parameters"])
    if choice=="candidate":
        settings["source_plugin"]={"path":str(Path(path).resolve()),"id":Path(path).stem}
    write_json(Path(output),result);return result

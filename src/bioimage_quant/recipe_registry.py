"""Content-addressed recipe snapshots; no executable plugins."""
import json
from pathlib import Path
from copy import deepcopy
from dataclasses import asdict
from .adaptive import canonical,verify_lock,fingerprint,ALLOWED
from .workspace import digest,write_json
from .core import Parameters
from . import __version__

def save_version(trial,registry):
    trial,registry=Path(trial),Path(registry)
    base,locked,cal=verify_lock(trial)
    ev=json.loads((trial/"evaluation.json").read_text(encoding="utf-8"))
    if ev["lock_sha256"]!=digest((trial/"lock.json").read_bytes()) or ev["selected_id"]!=cal["selected_id"] or ev["status"]!="review_required":raise ValueError("Evaluation does not match locked candidate")
    entry={"schema":1,"assay":locked["assay"],"software_version":cal["software_version"],"code_fingerprint":cal["code_fingerprint"],"baseline_parameters":{k:v for k,v in base["settings"]["parameters"].items() if k in ALLOWED},"candidate_parameters":{k:v for k,v in locked["settings"]["parameters"].items() if k in ALLOWED},"objective":ev["objective"],"calibration_baseline":ev["calibration_baseline"],"calibration_candidate":ev["calibration_candidate"],"test_baseline":ev["test_baseline"]["metrics"],"test_candidate":ev["test_candidate"]["metrics"],"status":"candidate_review_required","evaluation_sha256":digest((trial/"evaluation.json").read_bytes())}
    ident=digest(canonical(entry));registry.mkdir(parents=True,exist_ok=True);dest=registry/(ident+".json")
    if dest.exists():load_version(dest)
    else:write_json(dest,entry)
    return dest

def load_version(path):
    path=Path(path);entry=json.loads(path.read_text(encoding="utf-8"))
    if entry.get("schema")!=1 or path.stem!=digest(canonical(entry)):raise ValueError("Invalid or modified version snapshot")
    return entry

def export_job(path,job,output,choice):
    if choice not in ("baseline","candidate"):raise ValueError("Choose baseline or candidate")
    entry=load_version(path)
    if entry["assay"]!=job["assay"]:raise ValueError("Assay mismatch")
    if entry["software_version"]!=__version__ or entry["code_fingerprint"]!=fingerprint():raise ValueError("Version/code mismatch; revalidate before reuse")
    src=entry[choice+"_parameters"]
    if set(src)-ALLOWED:raise ValueError("Unexpected recipe keys")
    result=deepcopy(job);current=result["settings"].get("parameters",{})
    result["settings"]["parameters"]=asdict(Parameters(**{**current,**src}))
    write_json(Path(output),result)
    return result

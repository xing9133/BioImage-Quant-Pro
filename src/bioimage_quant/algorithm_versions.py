"""Controlled local version selection. Never execute or silently activate a source."""
import json,os,tempfile
from copy import deepcopy
from pathlib import Path
from dataclasses import asdict
from .algorithm_catalog import ID,MAX_BYTES,builtins
from .source_registry import load_source,fixed_settings
from .recipe_registry import load_version
from .adaptive import fingerprint,ALLOWED
from .core import Parameters
from .workspace import write_json
from . import __version__

def config_path():
    return Path.home()/".bioimage-quant"/"algorithm-libraries.json"

def load_directories(path=None):
    path=config_path() if path is None else Path(path)
    if not path.exists():return []
    if path.is_symlink() or path.stat().st_size>65536:raise ValueError("Invalid library preferences")
    d=json.loads(path.read_text(encoding="utf-8"))
    if d.get("schema")!=1 or not isinstance(d.get("directories"),list) or len(d["directories"])>100 or any(not isinstance(x,str) or not Path(x).is_absolute() for x in d["directories"]):raise ValueError("Invalid library preferences")
    return list(dict.fromkeys(d["directories"]))

def save_directories(directories,path=None):
    path=config_path() if path is None else Path(path)
    dirs=list(dict.fromkeys(str(Path(x).expanduser().absolute()) for x in directories))
    if len(dirs)>100:raise ValueError("At most 100 library directories")
    path.parent.mkdir(parents=True,exist_ok=True)
    if path.is_symlink():raise ValueError("Preferences must not be a symlink")
    fd,tmp=tempfile.mkstemp(dir=path.parent,prefix=".libraries-")
    try:
        with os.fdopen(fd,"w",encoding="utf-8") as f:json.dump({"schema":1,"directories":dirs},f,ensure_ascii=False)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
    return dirs

def read_snapshot(path):
    path=Path(path)
    if not ID.fullmatch(path.name) or path.is_symlink() or not path.is_file() or path.stat().st_size>MAX_BYTES:raise ValueError("Require a content-addressed algorithm JSON")
    entry=json.loads(path.read_text(encoding="utf-8"))
    if entry.get("status")=="user_reviewed_local_candidate":
        entry=load_source(path,check_runtime=False)
        from .source_nuclear import SOURCE_ASSAYS
        if entry["assay"] not in SOURCE_ASSAYS or not isinstance(entry["fixed_settings"],dict):raise ValueError("Invalid source assay or settings")
        Parameters(**entry["baseline_parameters"])
        return "source",entry
    if entry.get("status")=="candidate_review_required":
        entry=load_version(path)
        for k in ("baseline_parameters","candidate_parameters"):
            if not isinstance(entry[k],dict) or set(entry[k])-ALLOWED:raise ValueError("Invalid recipe parameters")
            Parameters(**entry[k])
        return "recipe",entry
    raise ValueError("Unknown algorithm snapshot")

def copy_snapshot(path,directory):
    """Import/export only intact snapshots. Imported review claims are not authentication."""
    path=Path(path);kind,entry=read_snapshot(path)
    directory=Path(directory)
    if directory.is_symlink():raise ValueError("Registry must not be a symlink")
    directory.mkdir(parents=True,exist_ok=True)
    dest=directory/path.name
    if dest.is_symlink():raise ValueError("Destination must not be a symlink")
    if dest.exists():
        if read_snapshot(dest)!=(kind,entry):raise ValueError("Destination conflict")
    else:write_json(dest,entry)
    return dest

def clean_job(job):
    if job.get("schema")!=1 or not isinstance(job.get("cases"),list):raise ValueError("Invalid assay job")
    d=deepcopy(job)
    for key in ("source_plugin","pair_sources"):d["settings"].pop(key,None)
    return d

def select_version(job,row,choice="candidate",confirmed=False):
    """Build a new job; preserve all sample paths/ROI/scale unless user changes them separately."""
    if choice not in ("candidate","baseline"):raise ValueError("Invalid version choice")
    d=clean_job(job);cfg=d["settings"];assay=d["assay"]
    if row.get("assay")!=assay:raise ValueError("Algorithm does not match current assay")
    if row.get("kind")=="builtin":
        if row["id"] not in {x["id"] for x in builtins() if x["assay"]==assay}:raise ValueError("Unknown built-in mode")
        mode=row["id"].split(":")[-1]
        if assay in ("transwell","colony"):cfg.setdefault("parameters",{})["engine"]="purple" if mode=="default" else mode
        elif assay in ("scratch","scratch_pair"):cfg["mode"]="fixed" if mode=="default" else mode
        elif assay in ("edu","if","if_multi","tunel"):cfg["nuclear_mode"]="fixed" if mode=="default" else mode
        elif assay=="microglia":cfg["soma_mode"]="fixed" if mode=="default" else mode
        elif assay=="bodipy":cfg["threshold_mode"]="fixed" if mode=="default" else mode
        elif assay=="tandem":cfg.update(red_mode="fixed" if mode=="default" else mode,green_mode="fixed" if mode=="default" else mode)
    else:
        if confirmed is not True:raise ValueError("Explicit version review required")
        path=Path(row["path"]);kind,entry=read_snapshot(path)
        if kind!=row["kind"] or path.stem!=row["id"] or entry["assay"]!=assay:raise ValueError("Selected snapshot changed")
        if kind=="source":
            entry=load_source(path,check_runtime=choice=="candidate")
            if fixed_settings(cfg,assay)!=entry["fixed_settings"]:raise ValueError("Validated settings differ; recalibrate")
            if assay in ("transwell","colony"):cfg["parameters"]=deepcopy(entry["baseline_parameters"])
            if choice=="candidate":cfg["source_plugin"]={"path":str(path.resolve()),"id":path.stem}
        else:
            if entry["software_version"]!=__version__ or entry["code_fingerprint"]!=fingerprint():raise ValueError("Recipe runtime changed; revalidate")
            if assay not in ("transwell","colony"):raise ValueError("Unsupported recipe assay")
            src=entry[choice+"_parameters"]
            cfg["parameters"]=asdict(Parameters(**{**cfg.get("parameters",{}),**src}))
    if assay in ("transwell","colony"):Parameters(**cfg.get("parameters",{}))
    json.dumps(d,allow_nan=False)
    return d

def export_selection(job,row,output,choice="candidate",confirmed=False):
    d=select_version(job,row,choice,confirmed)
    write_json(Path(output),d)
    return d

def export_rollback(job,output):
    """Remove custom code references without altering thresholds, sample list or existing files."""
    d=clean_job(job);write_json(Path(output),d);return d

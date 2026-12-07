"""Reuse registered single-channel puncta candidates, independently and without AI calls."""
from copy import deepcopy
from pathlib import Path
from .source_registry import load_source
from .workspace import write_json
from .source_studio import docker_predict,validate_labels
from .source_neuro import puncta_filter

def resolve_sources(settings):
    spec=settings.get("pair_sources")
    if not isinstance(spec,dict) or set(spec)!={"a","b"}:raise ValueError("Select two independent registered puncta sources")
    entries={}
    for ch in ("a","b"):
        s=spec[ch]
        if not isinstance(s,dict) or set(s)!={"path","id"}:raise ValueError("Invalid registered channel")
        entry=load_source(s["path"],s["id"])
        cfg=entry["fixed_settings"]
        if entry["assay"]!="puncta" or cfg.get("watershed",False) or cfg.get("threshold")!=settings["threshold_"+ch] or cfg.get("min_area",5)!=settings.get("min_area",3) or cfg.get("pixel_size_um")!=settings.get("pixel_size_um"):raise ValueError("Require registered puncta source with matching channel baseline threshold, minimum area, pixel calibration and watershed off")
        entries[ch]=entry
    return entries

def predict_pair(settings,a,b,region,predict=None):
    entries=resolve_sources(settings);predict=docker_predict if predict is None else predict
    result=[]
    for ch,image in (("a",a),("b",b)):
        entry=entries[ch]
        labels=validate_labels(predict(entry["source"],image,region,entry["image_id"]),region)
        result.append(puncta_filter(labels,entry["fixed_settings"]))
    return (*result,entries)

def export_pair_job(job,a_path,b_path,output):
    if job["assay"]!="puncta_pair":raise ValueError("Require paired puncta job")
    if any(c.get("labels_a") or c.get("labels_b") for c in job["cases"]):raise ValueError("Remove supplied labels before selecting registered sources")
    d=deepcopy(job)
    d["settings"]["pair_sources"]={ch:{"path":str(Path(p).resolve()),"id":Path(p).stem} for ch,p in (("a",a_path),("b",b_path))}
    resolve_sources(d["settings"])
    write_json(Path(output),d);return d

import json
import pytest
from bioimage_quant import algorithm_versions as v
from bioimage_quant.algorithm_catalog import builtins,inventory
from bioimage_quant.adaptive import canonical
from bioimage_quant.workspace import digest
from bioimage_quant import __version__

def test_persistent_directories_and_missing_library(tmp_path):
    config=tmp_path/"prefs.json";folder=tmp_path/"registry"
    assert v.load_directories(config)==[]
    assert v.save_directories([folder,folder],config)==[str(folder)]
    assert v.load_directories(config)==[str(folder)]
    report=inventory([folder])
    assert report["rows"] and len(report["directory_errors"])==1
    v.save_directories([],config)
    assert v.load_directories(config)==[]

def test_builtin_selection_and_rollback_preserve_job(tmp_path):
    job={"schema":1,"assay":"bodipy","settings":{"threshold":500,"pixel_size_um":.2,"roi":[1,1,10,10],"source_plugin":{"id":"old","path":"old.json"}},"cases":[{"image":"sample.tif","roi":[2,2,8,8]}]}
    row=next(r for r in builtins() if r["id"]=="builtin:bodipy:local_contrast")
    out=tmp_path/"candidate.json"
    selected=v.export_selection(job,row,out)
    assert selected["settings"]["threshold_mode"]=="local_contrast"
    assert selected["settings"]["threshold"]==500
    assert selected["settings"]["pixel_size_um"]==.2
    assert selected["cases"]==job["cases"]
    assert "source_plugin" not in selected["settings"]
    assert "source_plugin" in job["settings"]
    with pytest.raises(FileExistsError):v.export_selection(job,row,out)
    rolled=v.export_rollback(job,tmp_path/"rollback.json")
    assert rolled["settings"]=={k:x for k,x in job["settings"].items() if k!="source_plugin"}

def test_recipe_snapshot_copy_selection_and_stale_rejection(tmp_path,monkeypatch):
    monkeypatch.setattr(v,"fingerprint",lambda:{"now":1})
    entry={"schema":1,"status":"candidate_review_required","assay":"transwell","software_version":__version__,"code_fingerprint":{"now":1},"baseline_parameters":{"threshold":.15},"candidate_parameters":{"threshold":.2}}
    src=tmp_path/(digest(canonical(entry))+".json");src.write_text(json.dumps(entry),encoding="utf-8")
    dest=v.copy_snapshot(src,tmp_path/"imported")
    assert v.copy_snapshot(src,tmp_path/"imported")==dest
    row={"kind":"recipe","id":dest.stem,"path":str(dest),"assay":"transwell"}
    job={"schema":1,"assay":"transwell","settings":{"parameters":{"threshold":.15,"pixel_size_um":.3},"source_plugin":{"id":"old"}},"cases":[]}
    with pytest.raises(ValueError):v.select_version(job,row)
    d=v.select_version(job,row,confirmed=True)
    assert d["settings"]["parameters"]["threshold"]==.2 and d["settings"]["parameters"]["pixel_size_um"]==.3
    assert "source_plugin" not in d["settings"]
    assert v.select_version(job,row,"baseline",True)["settings"]["parameters"]["threshold"]==.15
    monkeypatch.setattr(v,"fingerprint",lambda:{"now":2})
    with pytest.raises(ValueError):v.select_version(job,row,confirmed=True)
    dest.write_text("{}",encoding="utf-8")
    with pytest.raises(ValueError):v.copy_snapshot(src,tmp_path/"imported")

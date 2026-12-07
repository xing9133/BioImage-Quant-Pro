import json
from pathlib import Path
from bioimage_quant import algorithm_catalog as catalog
from bioimage_quant.adaptive import canonical
from bioimage_quant.workspace import digest
from bioimage_quant import __version__

def write_entry(root,entry):
    path=root/(digest(canonical(entry))+".json")
    path.write_text(json.dumps(entry),encoding="utf-8")
    return path

def test_builtin_inventory_without_registry():
    report=catalog.inventory()
    ids=[r["id"] for r in report["rows"]]
    assert len(ids)==len(set(ids))
    assert "builtin:bodipy:local_contrast" in ids
    assert "builtin:tandem:local_contrast" in ids
    assert all(r["validation"]=="engineering_only_not_scientific" for r in report["rows"])

def test_recipe_inventory_current_stale_and_tampered(tmp_path,monkeypatch):
    monkeypatch.setattr(catalog,"fingerprint",lambda:{"version":"now"})
    monkeypatch.setattr(catalog,"studio_fingerprint",lambda:{"version":"now"})
    entry={"schema":1,"status":"candidate_review_required","assay":"transwell",
           "software_version":__version__,"code_fingerprint":{"version":"now"},
           "test_baseline":{"dice":.6},"test_candidate":{"dice":.8},"objective":"dice"}
    good=write_entry(tmp_path,entry)
    stale=write_entry(tmp_path,{**entry,"code_fingerprint":{"version":"old"}})
    invalid=write_entry(tmp_path,{**entry,"objective":"other"})
    invalid.write_text("{}",encoding="utf-8")
    (tmp_path/"unrelated.json").write_text("{}",encoding="utf-8")
    report=catalog.inventory([tmp_path,tmp_path])
    rows={r["id"]:r for r in report["rows"] if r["kind"]!="builtin"}
    assert len(rows)==3
    assert rows[good.stem]["runtime"]=="current"
    assert rows[good.stem]["validation"]=="review_required"
    assert rows[stale.stem]["runtime"]=="revalidation_required"
    assert rows[invalid.stem]["status"]=="invalid"

def test_source_inventory_never_executes_and_checks_settings(tmp_path,monkeypatch):
    runtime={"version":"now"}
    monkeypatch.setattr(catalog,"studio_fingerprint",lambda:runtime)
    monkeypatch.setattr(catalog,"fingerprint",lambda:{})
    src="def segment(rgb, eligible):\n    raise RuntimeError('never execute during inventory')\n"
    entry={"schema":1,"status":"user_reviewed_local_candidate","assay":"bodipy",
           "name":"candidate","reviewer":"test","software_version":__version__,
           "fingerprint":runtime,"source":src,"source_sha256":digest(src.encode()),
           "image_id":"sha256:"+"a"*64,"fixed_settings":{"threshold":100},
           "holdout":{"baseline":{"dice":.6},"candidate":{"dice":.8}},
           "holdout_independent_repeats":2}
    path=write_entry(tmp_path,entry)
    job={"assay":"bodipy","settings":{"threshold":100}}
    row=next(r for r in catalog.inventory([tmp_path],job)["rows"] if r["id"]==path.stem)
    assert row["runtime"]=="current" and row["job_compatible"] is True
    assert row["validation"]=="local_review_only"
    assert "source" not in row
    job["settings"]["threshold"]=200
    row=next(r for r in catalog.inventory([tmp_path],job)["rows"] if r["id"]==path.stem)
    assert row["job_compatible"] is False

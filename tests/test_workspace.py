import json
from pathlib import Path
import numpy as np
import pytest
from PIL import Image
from openpyxl import load_workbook
from bioimage_quant.core import Parameters
from bioimage_quant.workspace import Sample, Project, Review, save_preset, load_preset, mask_hash
from bioimage_quant.reporting import export_review, run_batch

def sample(tmp_path,name="a",group="g",rep="r",field="1"):
    im=np.full((40,40,3),240,np.uint8)
    im[2:7,2:7]=[140,20,150]
    im[20:30,20:30]=[140,20,150]
    p=tmp_path/(name+".png")
    Image.fromarray(im).save(p)
    return Sample(str(p.resolve()),group,rep,field)

def test_project_roundtrip_and_duplicate(tmp_path):
    a=sample(tmp_path)
    p=Project((a,))
    p.save(tmp_path/"project.json")
    assert Project.load(tmp_path/"project.json")==p
    with pytest.raises(ValueError):Project((a,a))
    b=sample(tmp_path,"b","other","r","2")
    with pytest.raises(ValueError):Project((a,b))
    with pytest.raises(FileExistsError):p.save(tmp_path/"project.json")

def test_preset_roundtrip(tmp_path):
    path=tmp_path/"preset.json"
    p=Parameters(.21,12,.4)
    save_preset(path,p)
    assert load_preset(path)==p
    with pytest.raises(FileExistsError):save_preset(path,p)

def test_roi_denominator_and_filter(tmp_path):
    a=sample(tmp_path)
    r=Review(a,Parameters(.15,10,.5),(0,0,10,10))
    _,m=r.measure()
    assert m["roi_area_px2"]==100
    assert m["positive_area_percent"]==25
    assert m["positive_area_um2"]==6.25
    assert m["component_count"]==1
    r.brush(20,20,3,True)
    assert not r.audit
    with pytest.raises(ValueError):Review(a,Parameters(),(0,0,41,40))

def test_correction_undo_confirmation(tmp_path):
    r=Review(sample(tmp_path),Parameters(.15,10))
    before=mask_hash(r.mask)
    r.delete_component(3,3)
    assert r.measure()[1]["component_count"]==1
    r.confirm()
    assert r.reviewed
    r.undo()
    assert mask_hash(r.mask)==before
    assert not r.reviewed
    r.brush(12,12,2,True)
    assert r.measure()[1]["component_count"]==3
    assert len(r.audit)==4
    assert r.audit[0]["before"]==before

def test_export_immutable_and_audit(tmp_path):
    a=sample(tmp_path)
    raw=Path(a.path).read_bytes()
    r=Review(a,Parameters(.15,10))
    r.delete_component(3,3)
    r.confirm()
    out=tmp_path/"review"
    record=export_review(r,out)
    assert record["reviewed"]
    assert record["initial_metrics"]["component_count"]==2
    assert record["metrics"]["component_count"]==1
    assert (out/"labels_original.tif").exists()
    assert len(json.loads((out/"edit_log.json").read_text()))==2
    assert Path(a.path).read_bytes()==raw
    with pytest.raises(FileExistsError):export_review(r,out)
    Path(a.path).write_bytes(b"changed")
    with pytest.raises(ValueError):export_review(r,tmp_path/"changed")
    assert not (tmp_path/"changed").exists()

def test_batch_replicates_and_failures(tmp_path):
    a=sample(tmp_path,"a","=unsafe","r1","1")
    b=sample(tmp_path,"b","=unsafe","r1","2")
    c=sample(tmp_path,"c","g","r2","1")
    missing=Sample(str((tmp_path/"missing.png").resolve()),"g","r2","2")
    out=tmp_path/"batch"
    records,failed=run_batch(Project((a,b,c,missing)),Parameters(.15,10),out)
    assert len(records)==3 and len(failed)==1
    assert all(not r["reviewed"] for r in records)
    wb=load_workbook(out/"results.xlsx")
    assert wb["Fields"]["A2"].data_type=="s"
    assert wb["Fields"]["A2"].value=="=unsafe"
    rows=list(wb["Replicates"].values)
    assert rows[1][1:7]==("r1",2,2,True,False,2)
    assert rows[2][1:7]==("r2",2,1,False,False,None)
    assert wb["Failures"].max_row==2
    assert json.loads((out/"batch_log.json").read_text())["successful"]==3

def test_split_by_erasing(tmp_path):
    r=Review(sample(tmp_path),Parameters(.15,10))
    r.brush(24,24,1,False)
    assert r.measure()[1]["positive_area_px2"]==120

def test_desktop_import():
    from bioimage_quant.desktop import Workbench
    assert callable(Workbench)


def test_restore_and_consolidate(tmp_path):
    from bioimage_quant.reporting import restore_review,consolidate_reviewed
    a=sample(tmp_path,"a","g","r","1")
    b=sample(tmp_path,"b","g","r","2")
    params=Parameters(.15,10)
    p=Project((a,b))
    review=Review(a,params)
    review.delete_component(3,3)
    review.confirm()
    bundle=tmp_path/"one"
    export_review(review,bundle)
    loaded,record=restore_review(bundle)
    assert loaded.reviewed and loaded.audit==review.audit
    assert np.array_equal(loaded.mask,review.mask)
    loaded.brush(12,12,2,True)
    assert not loaded.reviewed
    records,missing=consolidate_reviewed(p,params,[bundle],tmp_path/"partial")
    assert len(records)==1 and len(missing)==1
    wb=load_workbook(tmp_path/"partial"/"reviewed_results.xlsx")
    assert list(wb["Replicates"].values)[1][4:7]==(False,False,None)
    rb=Review(b,params);rb.confirm()
    two=tmp_path/"two";export_review(rb,two)
    records,missing=consolidate_reviewed(p,params,[bundle,two],tmp_path/"complete")
    assert len(records)==2 and not missing
    wb=load_workbook(tmp_path/"complete"/"reviewed_results.xlsx")
    assert list(wb["Replicates"].values)[1][4:7]==(True,True,1.5)
    with pytest.raises(ValueError):consolidate_reviewed(p,params,[bundle,bundle],tmp_path/"duplicate")
    with pytest.raises(ValueError):consolidate_reviewed(p,Parameters(.2,10),[bundle],tmp_path/"mismatch")
    (bundle/"edit_log.json").write_text("[]")
    with pytest.raises(ValueError):restore_review(bundle)


def test_continuous_stroke_and_single_undo(tmp_path):
    r=Review(sample(tmp_path),Parameters(.15,10))
    original=r.mask.copy()
    r.stroke([(24,20),(24,29)],1,False)
    assert r.measure()[1]["component_count"]==3
    assert len(r.audit)==1
    r.undo()
    assert np.array_equal(original,r.mask)

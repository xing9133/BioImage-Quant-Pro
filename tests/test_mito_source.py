import numpy as np
import pytest
from scipy import ndimage as ndi
from bioimage_quant.source_mito import topology,mito_labels,TOPOLOGY_METRICS
from bioimage_quant.source_loop import nondegrading,rank,summary,validate_feedback
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source as holdout
from bioimage_quant.source_registry import register_source,export_source_job
from bioimage_quant.assay_runner import run_job
from bioimage_quant import source_studio
from mito_source_fixture import make_mito_job,MITO_SOURCE

def predictor(source,a,r,i):
    assert a.dtype==np.uint16 and a.ndim==2
    return ndi.label((a>=10000)&r,structure=np.ones((3,3),bool))[0]

def test_thin_branch_loss_and_gate():
    a=np.zeros((64,64),np.int32);a[26:35,10:48]=1;a[10:26,18]=1;a[35:51,36]=1
    b=a.copy();b[:26]=0;b[35:]=0
    dice=2*((a>0)&(b>0)).sum()/((a>0).sum()+(b>0).sum())
    m=topology(a,b)
    assert dice>.95 and m["cldice"]<dice and m["absolute_skeleton_length_error_px"]>0
    good=topology(a,a)
    assert good["cldice"]==1 and all(good[k]==0 for k in TOPOLOGY_METRICS[1:])
    baseline={"metrics":{"dice":.90,"object_f1":1.,"absolute_count_error":0.,**good}}
    higher_dice={"metrics":{"dice":float(dice),"object_f1":1.,"absolute_count_error":0.,**m}}
    assert not nondegrading(higher_dice,baseline)
    assert rank(higher_dice)<rank(baseline)
    # Adjacent IDs describe one connected network, not two separate mitochondria.
    x=np.zeros((8,8),np.int32);x[2:4,2:4]=1;x[2:4,4:6]=2
    assert mito_labels(x).max()==1
    with pytest.raises(ValueError):mito_labels(x.astype(float))
    assert topology(np.zeros_like(x),np.zeros_like(x))["cldice"]==1
    assert topology(x,np.zeros_like(x))["cldice"]==0

def test_mito_source_batch(tmp_path,monkeypatch):
    job,csv=make_mito_job(tmp_path)
    work=tmp_path/"candidate";create_workspace(work,MITO_SOURCE,assay="mitochondria")
    assert "clDice" in (work/"CONTRACT.txt").read_text()
    trial=tmp_path/"trial"
    r=calibrate_source(job,csv,work,trial,"sha256:"+"b"*64,predictor)
    assert r["candidate"]["metrics"]["cldice"]==1
    assert nondegrading(r["candidate"],r["baseline"]) and rank(r["candidate"])>rank(r["baseline"])
    assert (trial/"calibration_diagnostics/field_001/network_metrics.json").is_file()
    feedback={"baseline":summary(r["baseline"]),"best":summary(r["candidate"]),"last_failure":None}
    assert validate_feedback(feedback)["best"]["metrics"]["cldice"]==1
    ev=holdout(trial,predictor);assert ev["candidate"]["metrics"]["cldice"]==1
    entry=register_source(trial,tmp_path/"registry","Network","reviewer",True)
    custom=export_source_job(entry,job,tmp_path/"custom.json")
    monkeypatch.setattr(source_studio,"docker_predict",predictor)
    rec,fail=run_job(custom,tmp_path/"out",allow_custom_source=True)
    assert not fail and len(rec)==2
    assert all(r["metrics"]["candidate_structure_count"]==2 and r["metrics"]["mitochondrial_footprint_px2"]==390 for r in rec)
    assert rec[0]["effective"]["custom_source"]["scope"]=="mitochondrial_network_segmentation"
    base=export_source_job(entry,job,tmp_path/"base.json","baseline")
    old,fail=run_job(base,tmp_path/"base")
    assert not fail and old[0]["metrics"]["total_skeleton_length_px"]<rec[0]["metrics"]["total_skeleton_length_px"]
    assert old[0]["metrics"]["field_intden_raw"]==rec[0]["metrics"]["field_intden_raw"]

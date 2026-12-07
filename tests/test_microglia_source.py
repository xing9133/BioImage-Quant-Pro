import numpy as np
import pytest
from scipy import ndimage as ndi
from bioimage_quant.source_microglia import micro_run,micro_scores,MICRO_METRICS
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source as holdout
from bioimage_quant.source_registry import register_source,export_source_job
from bioimage_quant.source_loop import nondegrading,rank,summary,validate_feedback
from bioimage_quant.assay_runner import run_job
from bioimage_quant.adaptive import read_split
from bioimage_quant import source_studio
from microglia_source_fixture import make_microglia_job,SOURCE

def predictor(source,a,r,i):
    assert a.dtype==np.uint16
    return ndi.label((a>=10000)&r,structure=np.ones((3,3),bool))[0]

def test_wrong_instance_ownership():
    a=np.zeros((48,64),np.int32);s=a.copy()
    a[20:25,10:15]=1;a[20:25,46:51]=2
    s[:]=a
    a[22,15:30]=1;a[22,30:46]=2
    b=a.copy();b[22,25:30]=2
    image=np.zeros(a.shape,np.uint16);image[a>0]=11000;image[s>0]=20000
    cfg={"threshold":15000,"soma_radius":1,"min_area":5,"sholl_step_px":3,"sholl_max_px":15}
    ref=micro_run(image,cfg,candidate=a,reference_soma=s>0)
    pred=micro_run(image,cfg,candidate=b)
    m=micro_scores(ref,pred)
    assert np.array_equal(ref.labels>0,pred.labels>0)
    assert m["instance_cldice"]<1 and m["absolute_instance_skeleton_length_px_error"]>0
    assert micro_scores(ref,ref)["instance_cldice"]==1
    assert not nondegrading({"metrics":{"dice":1.,**m}},{"metrics":{"dice":1.,**micro_scores(ref,ref)}})

def test_microglia_source_batch(tmp_path,monkeypatch):
    job,csv=make_microglia_job(tmp_path)
    work=tmp_path/"candidate";create_workspace(work,SOURCE,assay="microglia")
    trial=tmp_path/"trial"
    c=calibrate_source(job,csv,work,trial,"sha256:"+"b"*64,predictor)
    assert c["candidate"]["metrics"]["instance_cldice"]==1
    assert c["candidate"]["metrics"]["instance_soma_dice"]==1
    assert all(c["candidate"]["metrics"][k]==0 for k in MICRO_METRICS[2:])
    assert nondegrading(c["candidate"],c["baseline"]) and rank(c["candidate"])>rank(c["baseline"])
    assert validate_feedback({"baseline":summary(c["baseline"]),"best":summary(c["candidate"]),"last_failure":None})
    assert (trial/"calibration_diagnostics/field_001/candidate_skeleton.tif").is_file()
    ev=holdout(trial,predictor)
    path=register_source(trial,tmp_path/"registry","IBA1","reviewer",True)
    custom=export_source_job(path,job,tmp_path/"custom.json")
    monkeypatch.setattr(source_studio,"docker_predict",predictor)
    rec,fail=run_job(custom,tmp_path/"out",allow_custom_source=True)
    assert not fail and len(rec)==2
    assert all(r["metrics"]["candidate_cell_count"]==2 and r["metrics"]["complete_cell_count"]==2 for r in rec)
    assert rec[0]["effective"]["custom_source"]["scope"]=="microglia_whole_cell_instances"
    base=export_source_job(path,job,tmp_path/"base.json","baseline");old,fail=run_job(base,tmp_path/"base")
    assert not fail and old[0]["metrics"]["complete_cell_mean_skeleton_length_px"]<rec[0]["metrics"]["complete_cell_mean_skeleton_length_px"]
    assert ev["candidate"]["metrics"]["absolute_sholl_intersection_error"]==0
    bad=tmp_path/"missing.csv";bad.write_text("\n".join(",".join(l.split(",")[:-1]) for l in csv.read_text().splitlines()))
    with pytest.raises(ValueError):read_split(job,bad)
    job["cases"][0]["soma"]=str(tmp_path/"soma0.tif")
    with pytest.raises(ValueError):read_split(job,csv)

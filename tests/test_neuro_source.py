import numpy as np
import pytest
from scipy import ndimage as ndi
from bioimage_quant.source_studio import create_workspace,calibrate_source,test_source as holdout
from bioimage_quant.source_registry import register_source,export_source_job
from bioimage_quant.source_loop import nondegrading,rank,summary,validate_feedback
from bioimage_quant.assay_runner import run_job
from bioimage_quant import source_studio
from neuro_source_fixture import make_neuro_job,FIBER_SOURCE,PUNCTA_SOURCE

@pytest.mark.parametrize("assay,source",[("neurite",FIBER_SOURCE),("puncta",PUNCTA_SOURCE)])
def test_neuro_source_batch(tmp_path,monkeypatch,assay,source):
    job,csv=make_neuro_job(tmp_path,assay)
    def predict(s,a,r,i):
        assert a.dtype==np.uint16
        if assay=="neurite":return ndi.label((a>=10000)&r,structure=np.ones((3,3),bool))[0]
        return np.where((a==20000)&r,1,np.where((a==11000)&r,2,0)).astype(np.int32)
    work=tmp_path/"candidate";create_workspace(work,source,assay=assay)
    trial=tmp_path/"trial";r=calibrate_source(job,csv,work,trial,"sha256:"+"b"*64,predict)
    m=r["candidate"]["metrics"];assert m["dice"]==m["object_f1"]==1.
    assert nondegrading(r["candidate"],r["baseline"]) and rank(r["candidate"])>rank(r["baseline"])
    assert validate_feedback({"baseline":summary(r["baseline"]),"best":summary(r["candidate"]),"last_failure":None})
    if assay=="neurite":assert m["cldice"]==1 and m["absolute_skeleton_length_error_px"]==0
    else:assert m["absolute_puncta_area_error_px2"]==0 and m["absolute_puncta_raw_integral_error"]==0
    ev=holdout(trial,predict)
    entry=register_source(trial,tmp_path/"registry",assay,"reviewer",True)
    custom=export_source_job(entry,job,tmp_path/"custom.json")
    monkeypatch.setattr(source_studio,"docker_predict",predict)
    rec,fail=run_job(custom,tmp_path/"out",allow_custom_source=True)
    assert not fail and len(rec)==2
    base=export_source_job(entry,job,tmp_path/"base.json","baseline");old,fail=run_job(base,tmp_path/"base")
    assert not fail
    if assay=="neurite":
        assert rec[0]["metrics"]["total_skeleton_length_px"]>old[0]["metrics"]["total_skeleton_length_px"]
    else:
        assert rec[0]["metrics"]["puncta_candidate_count"]==2
        assert rec[0]["metrics"]["field_intden_raw"]==old[0]["metrics"]["field_intden_raw"]==496000
        assert rec[0]["metrics"]["positive_intden_raw"]==496000
        assert old[0]["metrics"]["puncta_candidate_count"]==1

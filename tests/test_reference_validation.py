import pytest
from bioimage_quant.reference_validation import agreement,run
from bioimage_quant.demo_tasks import create_demo

def test_agreement():
    r=agreement([1,2,3],[1,2,3]);assert r["icc_a1"]==pytest.approx(1) and r["mae"]==0
    r=agreement([0,2,4],[1,3,5]);assert r["bias"]==1 and r["mape_percent"]==37.5 and r["mape_nonzero_n"]==2
    assert agreement([1],[1])["icc_a1"] is None

def test_local_reference(tmp_path):
    cfg=create_demo(tmp_path/"demo","transwell")
    p=tmp_path/"reference.csv";p.write_text("group,replicate,field,value\nSYNTHETIC_DEMO,DEMO_R1,1,24\n")
    r=run(cfg,p,tmp_path/"validated","object_count")
    assert r["valid_fields"]==1 and r["replicate_agreement"]["mae"]==0
    assert r["replicate_agreement"]["n"]==1

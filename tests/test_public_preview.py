import numpy as np
import pytest
from PIL import Image
from bioimage_quant.demo_tasks import create_demo
from bioimage_quant.assay_runner import run_job
from bioimage_quant.modern_ui import compare_images
from bioimage_quant.assay_review import paint_segment

@pytest.mark.parametrize("assay,key,value",[("transwell","object_count",24),("edu","edu_positive_percent",50),("microglia","candidate_cell_count",1)])
def test_demo(tmp_path,assay,key,value):
    cfg=create_demo(tmp_path/"demo",assay)
    r,f=run_job(cfg,tmp_path/"out")
    assert not f and r[0]["metrics"][key]==value
    assert r[0]["group"]=="SYNTHETIC_DEMO"

def test_comparison_and_stroke():
    a=Image.new("RGB",(200,100));b=a.copy()
    assert compare_images(a,b).size==(412,100)
    labels=np.zeros((20,30),np.int32);region=np.ones_like(labels,bool);region[:,15]=False
    paint_segment(labels,region,(2,10),(27,10),2,3)
    assert labels[10,3:15].min()==3 and labels[10,16:27].min()==3 and not labels[:,15].any()

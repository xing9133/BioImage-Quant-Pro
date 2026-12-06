import sys
import types
import numpy as np
import pytest
from PIL import Image
from bioimage_quant.quality import evaluate
from bioimage_quant.ai import cellpose_segment,stardist_segment
from bioimage_quant.advanced_cli import compare

def test_object_split_not_hidden_by_dice():
    a=np.ones((10,10),np.int32);b=a.copy();b[:,5:]=2
    r=evaluate(a,b)
    assert r["dice"]==1 and r["object_f1"]==pytest.approx(2/3)
    assert r["predicted_count"]==2

def test_empty_and_shape():
    a=np.zeros((5,5),np.int32)
    assert evaluate(a,a)["object_f1"]==1
    assert evaluate(a,np.ones_like(a))["relative_count_error_percent"] is None
    with pytest.raises(ValueError):evaluate(a,np.zeros((4,4),np.int32))

def test_no_model_download(tmp_path):
    with pytest.raises(ValueError,match="local Cellpose"):cellpose_segment(np.zeros((8,8,3),np.uint8),tmp_path/"absent")
    with pytest.raises(ValueError,match="local StarDist"):stardist_segment(np.zeros((8,8),np.uint16),tmp_path/"absent")

def test_cellpose_mock_contract(monkeypatch,tmp_path):
    from bioimage_quant import ai
    path=tmp_path/"weights";path.write_bytes(b"test only")
    class Device:
        def __init__(self,d):self.type=d
    class Model:
        def __init__(self,**kw):
            assert kw["gpu"] is False and kw["use_bfloat16"] is False
            self.device=kw["device"]
        def eval(self,image,**kw):
            assert kw["batch_size"]==1 and kw["channel_axis"]==-1
            return np.ones(image.shape[:2],np.int32),None,None
    monkeypatch.setitem(sys.modules,"torch",types.SimpleNamespace(device=Device,cuda=types.SimpleNamespace(is_available=lambda:False)))
    monkeypatch.setitem(sys.modules,"cellpose",types.SimpleNamespace(models=types.SimpleNamespace(CellposeModel=Model)))
    monkeypatch.setattr(ai,"version",lambda x:"mock")
    labels,meta=cellpose_segment(np.zeros((8,8,3),np.uint8),path)
    assert labels.max()==1 and meta["device"]=="cpu"
    with pytest.raises(RuntimeError,match="CUDA unavailable"):cellpose_segment(np.zeros((8,8,3),np.uint8),path,device="cuda")

def test_compare(tmp_path):
    image=np.full((32,32,3),235,np.uint8);image[4:14,4:14]=[145,30,155]
    path=tmp_path/"image.png";Image.fromarray(image).save(path)
    rows=compare(path,tmp_path/"compare",min_area=5)
    assert len(rows)==10 and all(r["reference_metrics"] is None for r in rows)
    assert (tmp_path/"compare"/"comparison.json").exists()

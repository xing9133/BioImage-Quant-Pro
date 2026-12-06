from pathlib import Path
import numpy as np
import pytest
from PIL import Image
from bioimage_quant.core import Parameters,TranswellColor
from bioimage_quant.segmentation import ENGINES,boundaries
from bioimage_quant.workspace import Review,Sample,save_preset,load_preset
from bioimage_quant.reporting import export_review,restore_review

def touching():
    y,x=np.ogrid[:96,:96]
    a=(x-35)**2+(y-48)**2<=15**2
    b=(x-60)**2+(y-48)**2<=15**2
    mask=a|b
    im=np.full((96,96,3),235,np.uint8)
    im[mask]=[145,30,155]
    return im,mask

@pytest.mark.parametrize("engine",ENGINES)
def test_engines(engine):
    image,mask=touching()
    r=TranswellColor().analyze(image,Parameters(engine=engine,min_area=5))
    assert r.labels.shape==mask.shape
    assert r.labels.dtype==np.int32
    assert not np.any(r.labels[~mask])
    assert r.metrics["component_count"]>=1
    assert r.effective_parameters

def test_watershed_preserves_area_and_labels(tmp_path):
    image,mask=touching()
    p=Parameters(engine="purple",watershed=True,min_area=5,seed_distance=10)
    r=TranswellColor().analyze(image,p)
    assert r.metrics["component_count"]==2
    assert np.array_equal(r.labels>0,mask)
    assert boundaries(r.labels).sum()>boundaries(mask.astype(np.int32)).sum()
    path=tmp_path/"a.png";Image.fromarray(image).save(path)
    s=Sample(str(path.resolve()),"g","r","1")
    review=Review(s,p)
    assert review.measure()[1]["component_count"]==2
    initial=review.labels()
    review.delete_component(35,48)
    assert review.measure()[1]["component_count"]==1
    review.undo()
    assert np.array_equal(review.labels(),initial)
    review.confirm()
    out=tmp_path/"review";export_review(review,out)
    loaded,record=restore_review(out)
    assert np.array_equal(loaded.labels(),initial)
    assert loaded.reviewed and record["label_mode"]=="instances"
    save_preset(tmp_path/"p.json",p)
    assert load_preset(tmp_path/"p.json")==p

def test_instance_relabel_and_audit(tmp_path):
    image,_=touching()
    path=tmp_path/"a.png";Image.fromarray(image).save(path)
    r=Review(Sample(str(path.resolve()),"g","r","1"),Parameters(watershed=True,seed_distance=10))
    old=r.state_hash()
    merged=(r.labels()>0).astype(np.int32)
    r.replace_instances(merged)
    assert r.measure()[1]["component_count"]==1
    assert r.state_hash()!=old
    assert r.audit[-1]["before"]==old
    r.undo();assert r.state_hash()==old

def test_pixel_budget():
    with pytest.raises(ValueError,match="pixel budget"):
        TranswellColor().analyze(touching()[0],Parameters(max_pixels=10))

import hashlib
import numpy as np
import pytest
from PIL import Image
import tifffile
from bioimage_quant.core import Parameters,TranswellColor,measure_labels
from bioimage_quant.cli import run

def synthetic():
    im=np.full((64,64,3),240,dtype=np.uint8)
    im[5:10,5:10]=[130,30,150]; im[20:30,20:30]=[130,30,150]; im[40,40]=[130,30,150]
    return im

def test_count_area_calibration():
    r=TranswellColor().analyze(synthetic(),Parameters(.15,10,.5))
    assert r.metrics['component_count']==2
    assert r.metrics['positive_area_px2']==125
    assert r.metrics['positive_area_um2']==31.25
    assert r.metrics['positive_area_percent']==pytest.approx(125/4096*100)

def test_empty():
    assert TranswellColor().analyze(np.full((20,20,3),220,dtype=np.uint8),Parameters()).metrics['component_count']==0

@pytest.mark.parametrize('kw',[{'threshold':0},{'threshold':float('nan')},{'min_area':0},{'pixel_size_um':-1}])
def test_invalid_params(kw):
    with pytest.raises(ValueError): Parameters(**kw)

def test_labels():
    objs,metrics=measure_labels(np.array([[0,5],[9,9]]),Parameters())
    assert [o['label'] for o in objs]==[5,9]
    assert metrics['component_count']==2

def test_invalid_image():
    with pytest.raises(ValueError): TranswellColor().analyze(np.zeros((5,5),dtype=np.uint16),Parameters())

def test_export_repeat(tmp_path):
    source=tmp_path/'original.png'; Image.fromarray(synthetic()).save(source); raw=source.read_bytes()
    a=run(source,tmp_path/'a',Parameters(.15,10)); b=run(source,tmp_path/'b',Parameters(.15,10))
    assert a==b
    assert a['source_sha256']==hashlib.sha256(raw).hexdigest()
    assert source.read_bytes()==raw
    assert np.array_equal(tifffile.imread(tmp_path/'a'/'labels.tif'),tifffile.imread(tmp_path/'b'/'labels.tif'))
    for name,digest in a['outputs'].items(): assert hashlib.sha256((tmp_path/'a'/name).read_bytes()).hexdigest()==digest
    with pytest.raises(FileExistsError): run(source,tmp_path/'a',Parameters())

def test_reject_grayscale(tmp_path):
    source=tmp_path/'gray.png'; Image.fromarray(np.zeros((5,5),dtype=np.uint8)).save(source)
    with pytest.raises(ValueError): run(source,tmp_path/'out',Parameters())
    assert not (tmp_path/'out').exists()

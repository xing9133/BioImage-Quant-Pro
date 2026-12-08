import numpy as np
import tifffile
import pytest
from bioimage_quant.display_cache import DisplayCache,stretch_uint
from bioimage_quant.assay_runner import load_plane

@pytest.mark.parametrize("dtype",[np.uint8,np.uint16])
def test_stretch_exact(dtype):
    rng=np.random.default_rng(42)
    for a in (rng.integers(0,np.iinfo(dtype).max,(153,219),dtype=dtype),np.full((25,25),23,dtype),np.arange(103,dtype=dtype).reshape(1,-1)):
        v=a.astype(float);lo,hi=np.percentile(v,(1,99))
        expected=np.clip((v-lo)/max(1,hi-lo)*255,0,255).astype(np.uint8)
        assert np.array_equal(stretch_uint(a),expected)
        assert np.array_equal(stretch_uint(a[:,::2]),np.clip((a[:,::2].astype(float)-np.percentile(a[:,::2],1))/max(1,np.percentile(a[:,::2],99)-np.percentile(a[:,::2],1))*255,0,255).astype(np.uint8))

def test_cache_reuse_eviction_and_replacement(tmp_path):
    p=tmp_path/"a.tif";q=tmp_path/"b.tif";a=np.arange(256,dtype=np.uint16).reshape(16,16)
    tifffile.imwrite(p,a);tifffile.imwrite(q,a+100)
    cache=DisplayCache(budget=256,max_entries=1);calls=[]
    def loader(path,ch,rgb):
        calls.append(path);return load_plane(path,ch)
    first,m=cache.get(p,None,False,loader)
    second,n=cache.get(p,None,False,loader)
    assert first is second and m==n and len(calls)==1 and cache.bytes==256
    cache.get(q,None,False,loader)
    cache.get(p,None,False,loader)
    assert len(calls)==3 and len(cache.entries)==1
    tmp=tmp_path/"replacement.tif";tifffile.imwrite(tmp,a+500);tmp.replace(p)
    _,m=cache.get(p,None,False,loader);assert m["maximum"]==755 and len(calls)==4
    cache.clear();assert cache.bytes==0

@pytest.mark.parametrize("compression",[None,"deflate"])
def test_selected_cyx_plane_exact(tmp_path,compression):
    from hashlib import sha256
    a=np.arange(3*32*48,dtype=np.uint16).reshape(3,32,48)
    p=tmp_path/"cyx.tif";tifffile.imwrite(p,a,photometric="minisblack",metadata={"axes":"CYX"},compression=compression)
    for i in range(3):
        plane,h=load_plane(p,i)
        assert np.array_equal(plane,a[i]) and plane.dtype==a.dtype
        assert h==sha256(p.read_bytes()).hexdigest()
    with pytest.raises(ValueError):load_plane(p)

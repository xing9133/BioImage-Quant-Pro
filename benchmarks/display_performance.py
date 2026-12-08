"""Reproducible local synthetic performance comparison; Linux peak RSS per child."""
import io,json,subprocess,sys,tempfile,time,resource
from pathlib import Path
from statistics import median
import numpy as np
import tifffile
from bioimage_quant.assay_runner import load_plane
from bioimage_quant.display_cache import stretch_uint,DisplayCache
from hashlib import sha256

def old_stretch(a):
    v=a.astype(float);lo,hi=np.percentile(v,(1,99))
    return np.clip((v-lo)/max(1,hi-lo)*255,0,255).astype(np.uint8)
def old_plane(p):
    raw=p.read_bytes()
    with tifffile.TiffFile(io.BytesIO(raw)) as f:a=f.series[0].asarray()[1]
    return a,sha256(raw).hexdigest()
def run(mode,p):
    t=[];digest=None
    if mode.startswith("stretch"):
        a=load_plane(p,1)[0]
        fn=old_stretch if mode=="stretch_old" else stretch_uint
        for _ in range(3):
            start=time.perf_counter();z=fn(a);t.append(time.perf_counter()-start)
            digest=sha256(z.tobytes()).hexdigest();del z
    elif mode.startswith("decode"):
        fn=old_plane if mode=="decode_old" else lambda p:load_plane(p,1)
        for _ in range(3):
            start=time.perf_counter();a,h=fn(p);t.append(time.perf_counter()-start)
            digest=sha256(a.tobytes()).hexdigest()+":"+h;del a
    else:
        cache=DisplayCache()
        def read(path,channel,rgb):return load_plane(path,channel)
        for _ in range(4):
            start=time.perf_counter()
            if mode=="cache_off":
                a,_=read(p,1,False);z=stretch_uint(a);del a
            else:
                im,_=cache.get(p,1,False,read);z=np.asarray(im)
            t.append(time.perf_counter()-start);digest=sha256(z.tobytes()).hexdigest();del z
    return {"mode":mode,"seconds":t,"median_seconds":median(t),"peak_rss_mib":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,"output_hash":digest}
def main():
    if len(sys.argv)==3:
        print(json.dumps(run(sys.argv[1],Path(sys.argv[2]))));return
    with tempfile.TemporaryDirectory() as d:
        p=Path(d)/"three-channel.tif"
        rng=np.random.default_rng(21)
        a=rng.integers(0,4096,(3,3072,4032),dtype=np.uint16)
        tifffile.imwrite(p,a,photometric="minisblack",metadata={"axes":"CYX"},compression="deflate");del a
        rows=[]
        for mode in ("stretch_old","stretch_new","decode_old","decode_new","cache_off","cache_on"):
            rows.append(json.loads(subprocess.check_output([sys.executable,__file__,mode,str(p)],text=True)))
        comparisons={}
        for old,new in ((0,1),(2,3),(4,5)):
            x,y=rows[old],rows[new]
            if x["output_hash"]!=y["output_hash"]:raise ValueError("Output parity failure")
            comparisons[y["mode"]]={"speed_ratio":x["median_seconds"]/y["median_seconds"],"peak_rss_delta_mib":y["peak_rss_mib"]-x["peak_rss_mib"],"exact_output":True}
        report={"shape":[3,3072,4032],"dtype":"uint16","compression":"deflate","source":"synthetic deterministic TIFF; not biological accuracy","rows":rows,"comparisons":comparisons,"limitations":"Single Linux runner, OS page cache may affect timings; peak RSS includes imports and input reads. Cache repeated original view only."}
        Path("display_performance.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
        print(json.dumps(report,indent=2))
if __name__=="__main__":main()

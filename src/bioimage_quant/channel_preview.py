"""Display-only multichannel inspector. Native histograms, bounded display samples.
Channel identities follow assay inputs, never inferred from image color.
"""
from pathlib import Path
import numpy as np
from .assay_runner import load_plane
from .cell_assays import _plane,_region

PALETTE={"gray":(1,1,1),"red":(1,0,0),"green":(0,1,0),"blue":(0,0,1),"cyan":(0,1,1),"magenta":(1,0,1),"yellow":(1,1,0)}
def descriptors(job):
    a=job["assay"];s=job["settings"];c=job["cases"][0]
    def entry(key,name,path,color):return {"key":key,"name":name,"threshold_path":path,"color":color}
    if a=="tandem":return [entry("image","mCherry",("red_threshold",),"red"),entry("signal","GFP",("green_threshold",),"green")]
    if a=="coloc":return [entry("image",c.get("marker_a_name") or "A",("threshold_a",),"green"),entry("signal",c.get("marker_b_name") or "B",("threshold_b",),"red")]
    if a=="puncta_pair":return [entry("image","A",("threshold_a",),"green"),entry("signal","B",("threshold_b",),"red")]
    if a=="amyloid_spatial":return [entry("image","Aβ",("abeta_threshold",),"red"),entry("marker_IBA1","IBA1",("iba1_threshold",),"green"),entry("marker_CD68","CD68",("cd68_threshold",),"blue")]
    if a in ("edu","if","tunel"):return [entry("image","核通道",("nuclear_threshold",),"blue"),entry("signal","标志物",("positive_threshold",),"green")]
    if a=="if_multi":
        colors=("green","red","magenta","cyan","yellow","gray")
        return [entry("image","核通道",("nuclear_threshold",),"blue")]+[entry("marker_"+name,name,("marker_settings",name,"threshold"),colors[i%len(colors)]) for i,name in enumerate(s["marker_settings"])]
    if a=="live_dead":return [entry("image","Live",("live_threshold",),"green"),entry("signal","Dead",("dead_threshold",),"red")]
    if a=="ratio_image":return [entry("image","分子通道",None,"red"),entry("signal","分母通道",None,"green")]
    if a=="nc_auto":return [entry("image","定量信号",None,"green"),entry("nuclei","核通道",("nuclear_threshold",),"blue"),entry("cell_marker","细胞标记",("cell_threshold",),"red")]
    raise ValueError("Select an existing multichannel fluorescence assay")

def inspect(job,max_side=1200,bins=128):
    if len(job["cases"])!=1:raise ValueError("Select one field")
    if type(max_side) is not int or not 64<=max_side<=1600 or type(bins) is not int or not 16<=bins<=256:raise ValueError("Invalid preview budget")
    c=job["cases"][0];s=job["settings"];descs=descriptors(job)
    if not 2<=len(descs)<=9:raise ValueError("Two to nine channels supported")
    ex=load_plane(c["exclude"],c.get("exclude_channel"))[0]>0 if c.get("exclude") else None
    region=None;shape=None;channels=[]
    for desc in descs:
        key=desc["key"]
        a,h=load_plane(c[key],c.get(key+"_channel"));a=_plane(a)
        if shape is None:
            shape=a.shape;region,_=_region(shape,c.get("roi",s.get("roi")),ex)
        if a.shape!=shape:raise ValueError("Aligned channel dimensions required; no automatic registration")
        vals=a[region];limit=int(np.iinfo(a.dtype).max)
        lo,hi=np.percentile(vals,(1,99.8))
        if hi<=lo:lo,hi=float(vals.min()),float(vals.max())
        if hi<=lo:lo,hi=0.,float(limit)
        # Native full-resolution ROI counts. Histogram axis follows observed
        # range, not arbitrary 8-bit display normalization.
        upper=max(255,int(vals.max()))
        counts,edges=np.histogram(vals,bins=bins,range=(0,upper))
        step=max(1,(max(shape)+max_side-1)//max_side)
        path=desc["threshold_path"]
        threshold=None
        if path:
            v=s
            for part in path:v=v[part]
            threshold=float(v)
        editable=bool(path) and not any(s.get(k) is not None for k in ("source_plugin","pair_sources")) and not any(c.get(k) for k in ("labels_a","labels_b","green_labels","cell_reuse"))
        if path and path[-1]=="nuclear_threshold" and s.get("nuclear_mode","fixed")!="fixed":editable=False
        channels.append({**desc,"threshold":threshold,"editable":editable,"sample":a[::step,::step].copy(),
            "sha256":h,"path":str(Path(c[key]).resolve()),"channel":c.get(key+"_channel"),
            "dtype":str(a.dtype),"limit":limit,"lo":float(lo),"hi":float(hi),
            "minimum":int(vals.min()),"maximum":int(vals.max()),"pixels":int(vals.size),
            "counts":counts.tolist(),"edges":edges.tolist()})
        del a,vals
    return {"shape":list(shape),"channels":channels,"display_only":True}

def render(channels,settings):
    if len(channels)!=len(settings) or not channels:raise ValueError("Invalid display settings")
    shape=channels[0]["sample"].shape;out=np.zeros((*shape,3),np.float32)
    for c,s in zip(channels,settings):
        if not s["visible"]:continue
        lo,hi=float(s["lo"]),float(s["hi"])
        if not np.isfinite([lo,hi]).all() or not 0<=lo<hi<=c["limit"]:raise ValueError("Invalid display range")
        color=PALETTE[s["color"]]
        a=np.asarray(c["sample"])
        if a.shape!=shape:raise ValueError("Display samples do not align")
        scaled=np.clip((a.astype(np.float32)-lo)/(hi-lo),0,1)
        out+=scaled[...,None]*np.asarray(color,np.float32)
    return np.round(np.clip(out,0,1)*255).astype(np.uint8)

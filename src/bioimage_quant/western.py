"""Explicit rectangle densitometry on native single-plane Western blot data.
No enhancement, band fabrication, or selective image changes.
"""
import math
import numpy as np
from .cell_assays import _plane

def rect(a,box):
    if len(box)!=4 or any(type(v) is not int for v in box):raise ValueError("Rectangle needs four integer coordinates")
    x0,y0,x1,y1=box
    if not 0<=x0<x1<=a.shape[1] or not 0<=y0<y1<=a.shape[0]:raise ValueError("Rectangle outside membrane")
    return a[y0:y1,x0:x1]

def intersects(a,b):
    return max(a[0],b[0])<min(a[2],b[2]) and max(a[1],b[1])<min(a[3],b[3])

def quantify_bands(image,bands,polarity="dark",saturation_limit=0.01):
    image=_plane(image)
    if polarity not in ("dark","bright") or not math.isfinite(saturation_limit) or not 0<=saturation_limit<=1:raise ValueError("Invalid polarity or saturation limit")
    maxv=np.iinfo(image.dtype).max
    data=image.astype(np.float64)
    if polarity=="dark":data=maxv-data
    rows=[];ids=set();boxes=[]
    for b in bands:
        ident=b["band_id"]
        if not isinstance(ident,str) or not ident or ident in ids:raise ValueError("Unique band ID required")
        ids.add(ident)
        for k in ("lane","protein","sample_id","group"):
            if not isinstance(b.get(k),str) or not b[k].strip():raise ValueError("Missing "+k)
        box=b["roi"];bgbox=b["background_roi"];a=rect(data,box);bg=rect(data,bgbox)
        if intersects(box,bgbox):raise ValueError("Band/background ROIs overlap")
        if any(intersects(box,previous) for previous in boxes):raise ValueError("Band ROIs overlap")
        boxes.append(box)
        saturated=float(np.mean(rect(image,box)==(0 if polarity=="dark" else maxv)))
        raw=float(a.sum());bgmean=float(bg.mean());corrected=raw-a.size*bgmean
        rows.append({**b,"area_px2":int(a.size),"raw_integrated_signal":raw,"background_mean":bgmean,"corrected_integrated_signal":corrected,"saturated_fraction":saturated,"usable_for_ratio":bool(corrected>0 and saturated<=saturation_limit)})
    if any(intersects(b["background_roi"],box) for b in bands for box in boxes):raise ValueError("Background overlaps a measured band")
    return rows

def normalize(rows,pairs):
    lookup={r["band_id"]:r for r in rows};out=[];ids=set()
    for p in pairs:
        ident=p["ratio_id"]
        if ident in ids:raise ValueError("Duplicate ratio ID")
        ids.add(ident)
        a=lookup[p["numerator"]];b=lookup[p["denominator"]]
        if a["band_id"]==b["band_id"] or any(a[k]!=b[k] for k in ("lane","sample_id","group")):raise ValueError("Ratio requires distinct bands from same lane/sample/group")
        value=a["corrected_integrated_signal"]/b["corrected_integrated_signal"] if a["usable_for_ratio"] and b["usable_for_ratio"] else None
        out.append({"ratio_id":ident,"sample_id":a["sample_id"],"group":a["group"],"lane":a["lane"],"numerator":a["band_id"],"denominator":b["band_id"],"numerator_protein":a["protein"],"denominator_protein":b["protein"],"ratio":value})
    return out

def lane_profile(image,roi,polarity="dark"):
    a=rect(_plane(image),roi).astype(float)
    if polarity=="dark":a=np.iinfo(image.dtype).max-a
    elif polarity!="bright":raise ValueError("Invalid polarity")
    return [{"y_px":i+roi[1],"mean_signal":float(v)} for i,v in enumerate(a.mean(axis=1))]


def band_candidates(image,lane_roi,polarity="dark",prominence=10.,min_distance_px=5):
    """Suggest y locations within an explicitly selected lane; no automatic acceptance."""
    from scipy.signal import find_peaks
    if not math.isfinite(prominence) or prominence<=0 or type(min_distance_px) is not int or min_distance_px<1:raise ValueError("Invalid candidate settings")
    profile=lane_profile(image,lane_roi,polarity)
    values=np.asarray([r["mean_signal"] for r in profile])
    indices,props=find_peaks(values,prominence=prominence,distance=min_distance_px)
    return [{"y_px":profile[int(i)]["y_px"],"prominence":float(v),"mean_signal":float(values[i])} for i,v in zip(indices,props["prominences"])]

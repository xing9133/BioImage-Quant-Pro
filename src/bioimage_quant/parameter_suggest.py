"""Conservative, local initialization for selected representative calibration fields.
Suggestions are fixed native thresholds, not per-group or per-field batch tuning.
No reference labels, outcome data, remote AI or inferred biological cutoffs.
"""
import copy
import math
import numpy as np
from skimage.filters import threshold_otsu
from .assay_runner import load_plane,load_rgb_local
from .cell_assays import _plane,_region
from .core import Parameters

SINGLE={"bodipy","mitochondria","puncta","neurite","microglia","golgi"}
NUCLEAR={"edu","if","if_multi","tunel"}
SUPPORTED=SINGLE|NUCLEAR|{"tandem","puncta_pair","transwell","colony"}
def recommend(job):
    assay=job["assay"];before=job["settings"];settings=copy.deepcopy(before)
    if assay not in SUPPORTED:raise ValueError("This assay requires existing presets or control-based thresholds; no automatic biological positivity cutoff.")
    if len(job["cases"])!=1:raise ValueError("Select one representative calibration field")
    if any(before.get(k) is not None for k in ("source_plugin","pair_sources")):raise ValueError("Registered source settings cannot be changed by this recommender")
    c=job["cases"][0];sources={};suggestions=[];warnings=[]
    def read(key,rgb=False):
        a,h=load_rgb_local(c[key]) if rgb else load_plane(c[key],c.get(key+"_channel"))
        if not rgb:a=_plane(a)
        if a.shape[0]*a.shape[1]>16000000:raise ValueError("Calibration image exceeds pixel budget")
        sources[key]={"path":c[key],"channel":c.get(key+"_channel"),"sha256":h,"dtype":str(a.dtype),"shape":list(a.shape)}
        return a
    ex=read("exclude")>0 if c.get("exclude") else None
    roi=c.get("roi",before.get("roi"))
    def set_value(path,v,meta):
        node=settings
        for key in path[:-1]:node=node[key]
        if path[-1] not in node:raise ValueError("Missing threshold setting")
        old=node[path[-1]];node[path[-1]]=v
        suggestions.append({"parameter":".".join(path),"previous":old,"suggested":v,**meta})
    def native(key,name):
        a=read(key);region,_=_region(a.shape,roi,ex);vals=a[region]
        if int(vals.max())==int(vals.min()):warnings.append(key+": constant ROI, threshold unchanged");return
        t=int(threshold_otsu(vals))+1
        fraction=float(np.mean(vals>=t))
        if t>np.iinfo(a.dtype).max or not 0<fraction<.95:
            warnings.append(key+": implausible candidate foreground, threshold unchanged");return
        set_value((name,),t,{"method":"ROI native Otsu + one integer unit for >= comparator","channel":key,"candidate_fraction_before_area_filter":fraction,"roi_min":int(vals.min()),"roi_max":int(vals.max())})
    if assay in ("transwell","colony"):
        a=read("image",True);p=Parameters(**settings["parameters"])
        if p.engine!="purple":raise ValueError("Only the fixed purple-score engine has an automatic threshold suggestion; other engines unchanged")
        if p.median_radius:
            import cv2
            a=cv2.medianBlur(a,2*p.median_radius+1)
        region,_=_region(a.shape[:2],roi,ex)
        # Exact existing signed purple score, quantized in native 8-bit units.
        rgb=a.astype(np.float32)/255
        score=np.minimum(rgb[...,0],rgb[...,2])-rgb[...,1];vals=score[region]
        if float(vals.max())<=0 or np.ptp(vals)==0:raise ValueError("No distinct positive purple signal; confirm stain or select another existing engine")
        t=max(1/255,float(threshold_otsu(vals))+1/255)
        fraction=float(np.mean(vals>=t))
        if not 0<fraction<.95 or t>1:raise ValueError("No plausible purple threshold; inspect stain and ROI")
        set_value(("parameters","threshold"),t,{"method":"ROI purple-score Otsu + 1/255","channel":"image","candidate_fraction_before_area_filter":fraction})
    elif assay in NUCLEAR:
        if before.get("nuclear_mode","fixed")!="fixed":raise ValueError("Nuclear Otsu mode already active; no fixed threshold change")
        native("image","nuclear_threshold")
        warnings.append("Marker positivity thresholds and background remain unchanged; establish with controls.")
    elif assay=="tandem":
        if c.get("green_labels"):raise ValueError("External green labels supplied; no automatic channel threshold recommendation")
        native("image","red_threshold");native("signal","green_threshold")
        warnings.append("Overlap and class thresholds unchanged; no inference of autophagic flux.")
    elif assay=="puncta_pair":
        if c.get("labels_a") or c.get("labels_b"):raise ValueError("External pair labels supplied; no automatic channel threshold recommendation")
        native("image","threshold_a");native("signal","threshold_b")
    else:
        if assay=="microglia" and c.get("soma"):raise ValueError("External soma labels supplied; calibrate manually")
        native("image","threshold")
    if not suggestions:raise ValueError("No safe initial threshold suggestion; inspect ROI and representative controls")
    return {"schema":1,"assay":assay,"case":copy.deepcopy(c),"sources":sources,"settings_before":copy.deepcopy(before),"settings":settings,"suggestions":suggestions,
            "warnings":warnings+["Initial segmentation suggestion only; inspect preview. Object size, scale, background, positivity, morphology and class rules unchanged. Use a representative calibration field, then apply common fixed parameters across groups."]}

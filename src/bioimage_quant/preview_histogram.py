"""Native histogram for a primary threshold, not a display-stretched image."""
import numpy as np
from .assay_runner import load_plane,load_rgb_local
from .cell_assays import _plane,_region
from .core import Parameters
NATIVE={"bodipy":"threshold","filipin":"threshold","mitochondria":"threshold","puncta":"threshold","neurite":"threshold","microglia":"threshold","golgi":"threshold","abeta":"threshold","probe_intensity":"threshold","tandem":"red_threshold","coloc":"threshold_a","puncta_pair":"threshold_a","amyloid_spatial":"abeta_threshold","edu":"nuclear_threshold","if":"nuclear_threshold","if_multi":"nuclear_threshold","tunel":"nuclear_threshold"}
def histogram(job,path,bins=96):
    if len(job["cases"])!=1:raise ValueError("Select one field")
    c=job["cases"][0];s=job["settings"];assay=job["assay"]
    if type(bins) is not int or not 16<=bins<=256:raise ValueError("Invalid histogram bins")
    exclude=load_plane(c["exclude"],c.get("exclude_channel"))[0]>0 if c.get("exclude") else None
    if assay in ("transwell","colony"):
        if tuple(path)!=("parameters","threshold"):raise ValueError("No primary score threshold")
        p=Parameters(**s["parameters"])
        if p.engine!="purple":raise ValueError("Histogram currently supports the fixed purple score only")
        a,h=load_rgb_local(c["image"])
        if a.shape[0]*a.shape[1]>16000000:raise ValueError("Image exceeds histogram budget")
        if p.median_radius:
            import cv2
            a=cv2.medianBlur(a,2*p.median_radius+1)
        region,_=_region(a.shape[:2],c.get("roi",s.get("roi")),exclude)
        a=a.astype(np.float32)/255
        vals=(np.minimum(a[...,0],a[...,2])-a[...,1])[region]
        lo,hi=-1.,1.;unit="purple_score"
    else:
        if len(path)!=1 or NATIVE.get(assay)!=path[-1]:raise ValueError("This threshold is not a native primary intensity threshold")
        a,h=load_plane(c["image"],c.get("image_channel"));a=_plane(a)
        region,_=_region(a.shape,c.get("roi",s.get("roi")),exclude);vals=a[region]
        lo=0.;hi=min(float(np.iinfo(a.dtype).max),max(255.,float(vals.max()),float(s[path[0]] or 0)));unit="native_intensity"
    counts,edges=np.histogram(vals,bins=bins,range=(lo,hi))
    return {"counts":counts.tolist(),"edges":edges.tolist(),"pixels":int(vals.size),"minimum":float(vals.min()),"maximum":float(vals.max()),"unit":unit,"image_sha256":h}

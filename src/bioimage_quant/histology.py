"""CPU brightfield stain quantification. OD is a relative optical-density proxy."""
import math
import numpy as np
from scipy import ndimage as ndi
from .cell_assays import _region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate,compact

# Common initial H/DAB stain-vector estimates, not instrument-specific calibration.
DEFAULT_H=(.650,.704,.286)
DEFAULT_DAB=(.268,.570,.776)

def optical_density(rgb,white=(255,255,255)):
    a=np.asarray(rgb)
    w=np.asarray(white,dtype=float)
    if a.ndim!=3 or a.shape[-1]!=3 or a.dtype!=np.uint8 or not a.size or a.shape[0]*a.shape[1]>16000000:raise ValueError("Require RGB uint8 <=16M pixels")
    if w.shape!=(3,) or not np.all(np.isfinite(w)) or np.any(w<=0) or np.any(w>255):raise ValueError("Invalid white reference RGB")
    return np.maximum(-np.log((a.astype(np.float32)+1)/(w.astype(np.float32)+1)),0)

def deconvolve(rgb,white=(255,255,255),h_vector=DEFAULT_H,dab_vector=DEFAULT_DAB):
    a=np.asarray(rgb)
    if a.ndim!=3 or a.shape[-1]!=3 or a.dtype!=np.uint8 or not a.size or a.shape[0]*a.shape[1]>16000000:raise ValueError("Require RGB uint8 <=16M pixels")
    v=np.asarray([h_vector,dab_vector],dtype=float)
    if v.shape!=(2,3) or not np.all(np.isfinite(v)) or np.any(v<0) or np.any(np.linalg.norm(v,axis=1)==0):raise ValueError("Invalid stain vectors")
    v/=np.linalg.norm(v,axis=1,keepdims=True)
    if np.linalg.cond(v)>20:raise ValueError("Stain vectors too similar")
    hmap=np.empty(a.shape[:2],np.float32);dmap=np.empty_like(hmap);rmap=np.empty_like(hmap)
    inv=np.linalg.pinv(v)
    # Bound temporary linear algebra buffers; pointwise unmixing needs no tile overlap.
    step=max(1,262144//a.shape[1])
    for y in range(0,a.shape[0],step):
        sl=slice(y,y+step)
        flat=optical_density(a[sl],white).reshape(-1,3)
        c=flat@inv
        h=np.maximum(flat@v[0],0);d=np.maximum(flat@v[1],0)
        invalid=np.any(c<0,axis=1)
        if invalid.any():
            use_h=h[invalid]>=d[invalid]
            c[invalid,0]=np.where(use_h,h[invalid],0)
            c[invalid,1]=np.where(use_h,0,d[invalid])
        resid=np.sqrt(np.mean((flat-c@v)**2,axis=1))
        hmap[sl]=c[:,0].reshape(hmap[sl].shape);dmap[sl]=c[:,1].reshape(dmap[sl].shape);rmap[sl]=resid.reshape(rmap[sl].shape)
    return hmap,dmap,rmap,v.tolist()

def _valid_threshold(t,name):
    if not math.isfinite(t) or t<0:raise ValueError("Invalid "+name)

def ihc(rgb,dab_threshold=.2,tissue_od_threshold=.12,white=(255,255,255),h_vector=DEFAULT_H,dab_vector=DEFAULT_DAB,roi=None,exclude=None,pixel_size_um=None,corrected_labels=None):
    _valid_threshold(dab_threshold,"DAB threshold");_valid_threshold(tissue_od_threshold,"tissue threshold")
    if dab_threshold==0:raise ValueError("DAB threshold must be positive")
    h,d,resid,v=deconvolve(rgb,white,h_vector,dab_vector)
    region,roi=_region(d.shape,roi,exclude)
    tissue=region&(optical_density(rgb,white).sum(axis=2)>=tissue_od_threshold)
    if not tissue.any():raise ValueError("No tissue in analysis region")
    p=Parameters(pixel_size_um=pixel_size_um)
    labels=separate((d>=dab_threshold)&tissue,Parameters(min_area=1))
    if corrected_labels is not None:labels=checked_labels(corrected_labels,tissue)
    objects,m=_metrics(labels,tissue,p)
    pos=labels>0;n=int(pos.sum());iod=float(d[pos].sum(dtype=np.float64))
    m.update({"tissue_area_px2":int(tissue.sum()),"dab_positive_area_px2":n,"dab_positive_area_percent_tissue":100*n/int(tissue.sum()),
              "dab_iod_od_px2":iod,"dab_aod_positive":iod/n if n else None,
              "dab_mean_od_tissue":float(d[tissue].mean(dtype=np.float64)),
              "mean_stain_fit_residual":float(resid[tissue].mean(dtype=np.float64))})
    if pixel_size_um is not None:m["dab_iod_od_um2"]=iod*pixel_size_um**2
    return AssayOutput(labels,objects,m,{"dab_threshold_od":dab_threshold,"tissue_od_threshold":tissue_od_threshold,"white_rgb":list(white),"normalized_stain_vectors":v,"roi":list(roi),"pixel_size_um":pixel_size_um},["DAB OD proxy, not absolute antigen concentration; calibrate stain vectors, white reference and thresholds on controls.","Positive area denominator is tissue mask, not the entire field. Review tissue exclusion separately; connected DAB regions are not cell counts."],{"roi":tissue,"analysis_region":region,"hematoxylin_od":h,"dab_od":d,"stain_fit_residual":resid})

def ihc_hscore(rgb,cell_labels,thresholds,white=(255,255,255),h_vector=DEFAULT_H,dab_vector=DEFAULT_DAB,roi=None,exclude=None):
    h,d,resid,v=deconvolve(rgb,white,h_vector,dab_vector)
    region,roi=_region(d.shape,roi,exclude)
    t=np.asarray(thresholds,dtype=float)
    if t.shape!=(3,) or not np.all(np.isfinite(t)) or not 0<t[0]<t[1]<t[2]:raise ValueError("Three ascending positive OD thresholds required")
    labels=checked_labels(cell_labels,region)
    rows,_=_metrics(labels,region,Parameters())
    sums=np.bincount(labels.ravel(),weights=d.ravel());counts=[0]*4
    for row in rows:
        od=float(sums[row["label"]]/row["area_px2"])
        grade=int(np.searchsorted(t,od,side="right"))
        row.update({"mean_dab_od":od,"grade":grade});counts[grade]+=1
    n=len(rows)
    m={"cell_count":n,"positive_cell_count":n-counts[0],"positive_cell_percent":100*(n-counts[0])/n if n else None,"h_score":100*sum(i*c for i,c in enumerate(counts))/n if n else None}
    m.update({f"grade_{i}_count":c for i,c in enumerate(counts)})
    return AssayOutput(labels,rows,m,{"grade_thresholds_od":t.tolist(),"white_rgb":list(white),"normalized_stain_vectors":v,"roi":list(roi)},["H-score 0–300 based on supplied cell masks and mean DAB OD grades. Validate compartment, thresholds and pathology scoring; not an automated clinical score."],{"roi":region,"dab_od":d,"hematoxylin_od":h})

def oil_red_o(rgb,hue_high=12,hue_low=165,saturation_min=.25,red_excess_min=.08,roi=None,exclude=None,pixel_size_um=None,min_area=10,corrected_labels=None):
    import cv2
    optical_density(rgb) # validate shape and budget
    if not 0<=hue_high<hue_low<=179 or not 0<=saturation_min<=1 or not 0<=red_excess_min<=1:raise ValueError("Invalid red color settings")
    hsv=cv2.cvtColor(rgb,cv2.COLOR_RGB2HSV);h,s,_=np.moveaxis(hsv,-1,0)
    a=rgb.astype(np.float32)/255
    excess=a[...,0]-np.maximum(a[...,1],a[...,2])
    region,roi=_region(h.shape,roi,exclude)
    raw=((h<=hue_high)|(h>=hue_low))&(s>=255*saturation_min)&(excess>=red_excess_min)&region
    p=Parameters(min_area=min_area,pixel_size_um=pixel_size_um)
    labels=separate(raw,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    m["red_positive_area_percent_roi"]=m["positive_area_percent"]
    return AssayOutput(labels,objects,m,{"hue_high":hue_high,"hue_low":hue_low,"saturation_min":saturation_min,"red_excess_min":red_excess_min,"roi":list(roi),"parameters":p.__dict__},["Red color segmentation also detects other red material; exclude artifacts with validated controls and ROI. Connected red regions are not necessarily individual lipid droplets."],{"roi":region})

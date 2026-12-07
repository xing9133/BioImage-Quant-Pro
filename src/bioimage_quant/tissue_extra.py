"""Brightfield candidate measurements with explicit tissue/hemisphere support."""
import math
import cv2
import numpy as np
from .histology import optical_density
from .cell_assays import _region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate

def stain(rgb,assay,hue_low,hue_high,saturation_min=.25,tissue_od_threshold=.12,min_area=5,watershed=False,seed_distance=8,pixel_size_um=None,roi=None,exclude=None,corrected_labels=None,cell_labels=None,cell_positive_fraction=.2):
    od=optical_density(rgb)
    if assay not in ("masson","sirius_red","nissl","sa_beta_gal"):raise ValueError("Unknown stain")
    if type(hue_low) is not int or type(hue_high) is not int or not 0<=hue_low<=179 or not 0<=hue_high<=179 or not 0<=saturation_min<=1 or not math.isfinite(tissue_od_threshold) or tissue_od_threshold<=0:raise ValueError("Invalid HSV/OD settings")
    region,roi=_region(rgb.shape[:2],roi,exclude);tissue=region&(od.sum(axis=2)>=tissue_od_threshold)
    if not tissue.any():raise ValueError("No tissue detected in ROI")
    h,s,_=np.moveaxis(cv2.cvtColor(rgb,cv2.COLOR_RGB2HSV),-1,0)
    selected=(h>=hue_low)&(h<=hue_high) if hue_low<=hue_high else (h>=hue_low)|(h<=hue_high)
    p=Parameters(min_area=min_area,watershed=watershed,seed_distance=seed_distance,pixel_size_um=pixel_size_um)
    labels=separate(tissue&selected&(s>=255*saturation_min),p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,tissue)
    rows,m=_metrics(labels,tissue,p)
    m.update(tissue_area_px2=int(tissue.sum()),stain_positive_area_percent_tissue=m["positive_area_percent"])
    if assay=="nissl":
        m["nissl_candidate_object_count"]=len(rows)
        if pixel_size_um is not None:m["candidate_density_per_mm2"]=len(rows)*1e6/(int(tissue.sum())*pixel_size_um**2)
    warnings=["HSV color candidates; calibrate thresholds with stain and acquisition controls. Tissue mask based on OD; exclude artifacts and background, inspect mask. Area fraction is relative to eligible stained tissue."]
    if assay=="nissl":warnings.append("Nissl-positive connected objects are not verified neurons; glia, overlapping cells and background can affect counts.")
    extra={"roi":tissue,"analysis_region":region}
    if assay=="sa_beta_gal":
        warnings.append("Blue area is not a senescent cell rate. Cell positivity uses supplied complete masks; SA-beta-gal alone does not prove senescence.")
        if cell_labels is not None:
            from .organelle import _cells
            from skimage.measure import regionprops
            if not 0<cell_positive_fraction<=1:raise ValueError("Cell positive fraction must be in (0,1]")
            cells=_cells(cell_labels,region);per=[]
            for prop in regionprops(cells):
                sl=prop.slice;mask=cells[sl]==prop.label;fraction=float(np.mean(labels[sl][mask]>0))
                per.append({"cell_label":int(prop.label),"blue_area_fraction":fraction,"positive":fraction>=cell_positive_fraction})
            n=len(per);pos=sum(r["positive"] for r in per)
            m.update(supplied_cell_count=n,blue_positive_cell_count=pos,blue_positive_cell_percent=100*pos/n if n else None)
            extra.update(cell_labels=cells,per_cell=per)
    elif cell_labels is not None:raise ValueError("Cell classification only supported for SA-beta-gal")
    if assay=="sirius_red":warnings.append("Brightfield red area only; polarized-light fiber orientation and collagen type/maturity are not inferred.")
    if assay=="masson":warnings.append("Default blue hue targets blue-collagen protocol; green-collagen variants require recalibrated hue limits.")
    return AssayOutput(labels,rows,m,{"assay":assay,"hue_low":hue_low,"hue_high":hue_high,"saturation_min":saturation_min,"tissue_od_threshold":tissue_od_threshold,"parameters":p.__dict__,"roi":list(roi),"cell_positive_fraction":cell_positive_fraction if cell_labels is not None else None},warnings,extra)

def ttc(rgb,hemispheres,pale_red_excess_max=.12,min_brightness=.45,pixel_size_um=None,section_interval_mm=None,roi=None,exclude=None,corrected_labels=None):
    optical_density(rgb)
    if not 0<=pale_red_excess_max<=1 or not 0<=min_brightness<=1:raise ValueError("Invalid pale threshold")
    if section_interval_mm is not None and (not math.isfinite(section_interval_mm) or section_interval_mm<=0):raise ValueError("Positive section interval required")
    if section_interval_mm is not None and pixel_size_um is None:raise ValueError("Calibrated pixel size required for volume")
    region,roi=_region(rgb.shape[:2],roi,exclude)
    h=np.asarray(hemispheres)
    if h.shape!=region.shape or h.dtype.kind not in "iu" or not np.isin(h,[0,1,2]).all() or np.any((h>0)&~region):raise ValueError("Hemisphere mask must be aligned: 0 background, 1 ipsilateral, 2 contralateral, all within ROI")
    ipsi=h==1;contra=h==2
    if not ipsi.any() or not contra.any():raise ValueError("Both complete hemisphere masks required")
    a=rgb.astype(np.float32)/255
    excess=a[...,0]-np.maximum(a[...,1],a[...,2])
    pale=(excess<=pale_red_excess_max)&(a.mean(axis=2)>=min_brightness)&ipsi
    labels=separate(pale,Parameters(min_area=1))
    if corrected_labels is not None:labels=checked_labels(corrected_labels,ipsi)
    p=Parameters(pixel_size_um=pixel_size_um)
    rows,m=_metrics(labels,ipsi,p)
    i,c,l=int(ipsi.sum()),int(contra.sum()),int((labels>0).sum());indirect=c-(i-l)
    m.update(ipsilateral_area_px2=i,contralateral_area_px2=c,direct_infarct_area_px2=l,indirect_infarct_area_px2=indirect,direct_infarct_percent_ipsilateral=100*l/i,indirect_infarct_percent_contralateral=100*indirect/c,swelling_percent=100*(i-c)/c)
    if pixel_size_um is not None:
        for k in ("ipsilateral","contralateral","direct_infarct","indirect_infarct"):m[k+"_area_mm2"]=m[k+"_area_px2"]*(pixel_size_um/1000)**2
    return AssayOutput(labels,rows,m,{"pale_red_excess_max":pale_red_excess_max,"min_brightness":min_brightness,"pixel_size_um":pixel_size_um,"section_interval_mm":section_interval_mm,"roi":list(roi)},["Pale TTC candidates only; explicit complete hemisphere masks required. Indirect correction C-(I-L); negative values retained, not clamped. Review pallor/hemisphere labels and exclude anatomical white structures only by predefined protocol. Volume uses complete planned section series, one face per section and uniform representative interval; do not average section percentages."],{"roi":ipsi,"analysis_region":region,"hemisphere_labels":h})

def ttc_volume(records,expected,interval):
    if interval is None or len(records)!=expected or not expected:return [None]*6
    try:
        i,c,l,d=[sum(r["metrics"][k+"_area_mm2"] for r in records)*interval for k in ("ipsilateral","contralateral","direct_infarct","indirect_infarct")]
    except KeyError:return [None]*6
    return [i,c,l,d,100*d/c if c>0 else None,100*(i-c)/c if c>0 else None]

"""Independent CPU assay methods; inputs and thresholds explicit, no hidden resizing."""
from dataclasses import dataclass,asdict
import math
import numpy as np
from scipy import ndimage as ndi
from skimage.measure import regionprops
from .core import Parameters,measure_labels
from .segmentation import foreground,separate,compact

@dataclass
class AssayOutput:
    labels: np.ndarray
    objects: list
    metrics: dict
    effective: dict
    warnings: list
    extra: dict

def _plane(a):
    a=np.asarray(a)
    if a.ndim!=2 or a.dtype not in (np.uint8,np.uint16) or not a.size or a.size>16000000:
        raise ValueError("Expected a nonempty uint8/uint16 YX plane <=16M pixels")
    return a

def _region(shape,roi=None,exclude=None):
    h,w=shape
    roi=(0,0,w,h) if roi is None else tuple(roi)
    if len(roi)!=4 or any(type(v) is not int for v in roi):
        raise ValueError("ROI requires integer x0,y0,x1,y1")
    x0,y0,x1,y1=roi
    if not (0<=x0<x1<=w and 0<=y0<y1<=h):raise ValueError("Invalid ROI")
    r=np.zeros(shape,bool);r[y0:y1,x0:x1]=True
    if exclude is not None:
        if exclude.shape!=shape or exclude.dtype!=bool:raise ValueError("Exclusion must be boolean, same shape")
        r &= ~exclude
    if not r.any():raise ValueError("Empty analysis region")
    return r,roi

def _metrics(labels,region,p):
    objects,m=measure_labels(labels,p)
    m["roi_area_px2"]=int(region.sum())
    m.pop("field_area_px2")
    m["positive_area_percent"]=100*m["positive_area_px2"]/m["roi_area_px2"]
    if p.pixel_size_um is not None:m["roi_area_um2"]=m["roi_area_px2"]*p.pixel_size_um**2
    return objects,m

def checked_labels(labels,region,binary=False):
    a=np.asarray(labels)
    if a.shape!=region.shape or a.dtype.kind not in "iu" or np.any(a<0) or np.any((a>0)&~region):
        raise ValueError("Invalid corrected labels or foreground outside analysis region")
    if binary:
        if np.any(a>1):raise ValueError("Scratch correction must be binary")
        return a.astype(np.int32)
    from skimage.measure import label
    return compact(label(a,background=0,connectivity=2))

def _transwell_log_candidates(image,region,p,purple_threshold,log_threshold,center_intensity_max,local_contrast_min):
    """Estimate Transwell cell centers using a purple stain mask and green-channel LoG."""
    import cv2
    from skimage import feature
    if not np.isfinite(purple_threshold) or not 0<=purple_threshold<=255:
        raise ValueError("purple_threshold must be in 0-255 RGB units")
    if not np.isfinite(log_threshold) or log_threshold<=0:
        raise ValueError("log_threshold must be positive")
    if not np.isfinite(center_intensity_max) or not 0<=center_intensity_max<=255:
        raise ValueError("center_intensity_max must be in 0-255 RGB units")
    if not np.isfinite(local_contrast_min) or not 0<=local_contrast_min<=255:
        raise ValueError("local_contrast_min must be in 0-255 RGB units")
    h,w=image.shape[:2]
    sx,sy=w/2048.0,h/1536.0
    if abs(sx-sy)/max(sx,sy)>.02:
        raise ValueError("LoG 核心计数要求图像纵横比接近 2048×1536 参考视野")
    interpolation=cv2.INTER_AREA if sx>=1 and sy>=1 else cv2.INTER_LINEAR
    rgb=cv2.resize(image,(2048,1536),interpolation=interpolation)
    scope=cv2.resize(region.astype(np.uint8),(2048,1536),interpolation=cv2.INTER_NEAREST)>0
    red,green,blue=(rgb[...,i].astype(np.float32) for i in range(3))
    purple_score=(red+blue)/2.0-green
    mask=(purple_score>float(purple_threshold))&scope
    for op,size in ((cv2.MORPH_OPEN,15),(cv2.MORPH_CLOSE,9)):
        kernel=cv2.getStructuringElement(cv2.MORPH_ELLIPSE,(size,size))
        mask=cv2.morphologyEx(mask.astype(np.uint8),op,kernel)>0
    mask=ndi.binary_fill_holes(mask)&scope
    components,n=ndi.label(mask)
    sizes=np.bincount(components.ravel())
    keep=sizes>=p.min_area
    keep[0]=False
    mask=keep[components]

    green_small=cv2.resize(green.astype(np.uint8),(1024,768),interpolation=cv2.INTER_AREA)
    blobs=feature.blob_log((255.0-green_small)/255.0,min_sigma=3.5,max_sigma=10.0,num_sigma=7,
                           threshold=float(log_threshold),overlap=.45)
    distance=ndi.distance_transform_edt(mask)
    detections=[]
    for ys,xs,sigma in blobs:
        y,x=int(ys*2),int(xs*2)
        radius=float(sigma*2*np.sqrt(2.0))
        if not (0<=y<1536 and 0<=x<2048):
            continue
        if distance[y,x]<max(10.0,radius*.65):
            continue
        y0,y1=max(0,y-30),min(1536,y+31)
        x0,x1=max(0,x-30),min(2048,x+31)
        yy,xx=np.ogrid[y0:y1,x0:x1]
        r2=(yy-y)**2+(xx-x)**2
        patch=green[y0:y1,x0:x1]
        center=patch[r2<6**2]
        ring=patch[(r2>12**2)&(r2<20**2)]
        if center.size==0 or ring.size==0:
            continue
        center_mean=float(center.mean())
        contrast=float(ring.mean()-center_mean)
        if center_mean>float(center_intensity_max) or contrast<float(local_contrast_min):
            continue
        ox=int(np.clip(round(x/sx),0,w-1));oy=int(np.clip(round(y/sy),0,h-1))
        detections.append((ox,oy,float(radius/np.sqrt(sx*sy)),center_mean,contrast))

    labels=np.zeros((h,w),np.int32)
    yy,xx=np.ogrid[-2:3,-2:3]
    disk=xx*xx+yy*yy<=4
    for label_id,(x,y,*_) in enumerate(detections,1):
        y0,y1=max(0,y-2),min(h,y+3);x0,x1=max(0,x-2),min(w,x+3)
        local=disk[y0-(y-2):y1-(y-2),x0-(x-2):x1-(x-2)]
        view=labels[y0:y1,x0:x1]
        view[(local)&(view==0)]=label_id
    stain=cv2.resize(mask.astype(np.uint8),(w,h),interpolation=cv2.INTER_NEAREST)>0
    stain &= region
    return labels,stain,detections,{"reference_shape_yx":[1536,2048],"purple_threshold":float(purple_threshold),
        "min_component_area_px2":p.min_area,"opening_kernel":15,"closing_kernel":9,
        "log_min_sigma":3.5,"log_max_sigma":10.0,"log_num_sigma":7,"log_threshold":float(log_threshold),
        "center_intensity_max":float(center_intensity_max),"local_contrast_min":float(local_contrast_min),
        "candidate_count":len(detections)}

def stained(image,p,roi=None,exclude=None,max_area=None,min_circularity=None,max_circularity=None,assay="transwell",plated_cells=None,corrected_labels=None,candidate_labels=None,count_method="regions",purple_threshold=20,log_threshold=.085,center_intensity_max=125,local_contrast_min=18):
    if image.ndim!=3 or image.shape[-1]!=3 or image.dtype!=np.uint8 or not image.size:raise ValueError("Require RGB uint8")
    if assay not in ("transwell","colony"):raise ValueError("Unknown stained assay")
    if max_area is not None and (type(max_area) is not int or max_area<p.min_area):raise ValueError("Invalid max area")
    for v in (min_circularity,max_circularity):
        if v is not None and (not math.isfinite(v) or not 0<=v<=1):raise ValueError("Invalid circularity")
    if min_circularity is not None and max_circularity is not None and min_circularity>max_circularity:raise ValueError("Invalid circularity interval")
    if plated_cells is not None and (assay!="colony" or type(plated_cells) is not int or plated_cells<=0):raise ValueError("Plated cells must be positive integer for colony assay")
    region,roi=_region(image.shape[:2],roi,exclude)
    if assay=="transwell" and count_method not in ("nuclei_log","regions"):
        raise ValueError("count_method must be nuclei_log or regions")
    if assay=="transwell" and count_method=="nuclei_log" and candidate_labels is None:
        if max_area is not None or min_circularity is not None or max_circularity is not None:
            raise ValueError("Area/circularity filters apply only to regions mode")
        labels,stain,detections,used=_transwell_log_candidates(image,region,p,purple_threshold,log_threshold,center_intensity_max,local_contrast_min)
        if corrected_labels is not None:
            labels=checked_labels(corrected_labels,region)
        objects,m=_metrics(labels,region,p)
        for obj,prop in zip(objects,regionprops(labels)):
            obj["centroid_y_px"],obj["centroid_x_px"]=map(float,prop.centroid)
            obj.pop("area_px2",None)
            obj.pop("area_um2",None)
        for key in ("positive_area_px2","positive_area_percent","positive_area_um2"):
            m.pop(key,None)
        m.pop("component_count",None)
        m.update({"object_count":len(objects),"candidate_cell_count":len(objects),
                  "stained_area_px2":int(stain.sum()),"stained_area_percent":100*stain.sum()/int(region.sum())})
        warnings=["LoG 输出为细胞核中心候选数，不是完整细胞轮廓；请检查叠加点并人工复核。",
                  "紫色面积为辅助染色区域指标；检测尺度按 2048×1536 参考视野校准。"]
        if not objects:warnings.append("未检出候选细胞核；检查染色、焦点、RGB颜色和阈值。")
        return AssayOutput(labels,objects,m,{"assay":assay,"count_method":"nuclei_log","parameters":asdict(p),
            "nuclei_log":used,"roi":list(roi),"max_area":max_area,"min_circularity":min_circularity,
            "max_circularity":max_circularity},warnings,{"roi":region,"stained_mask":stain,
            "candidate_centers":[{"x_px":x,"y_px":y,"radius_px":r,"center_green":c,"local_contrast":k} for x,y,r,c,k in detections]})
    x0,y0,x1,y1=roi
    crop=image[y0:y1,x0:x1]
    if crop.shape[0]*crop.shape[1]>p.max_pixels:raise ValueError("ROI exceeds pixel budget")
    # Compute color threshold on eligible ROI only for fixed modes; Otsu/local use rectangular crop, flag exclusions.
    sub=region[y0:y1,x0:x1]
    if candidate_labels is None:
        raw,used=foreground(crop,p)
        from .segmentation import clean_foreground
        labels0=separate(clean_foreground(raw,p,sub),p)
        used["mask_pipeline"]={"opening_radius":p.opening_radius,"closing_radius":p.closing_radius,"hole_area":p.hole_area,"order":"median RGB -> threshold -> ROI -> opening -> closing -> fill small holes -> components/watershed"}
    else:
        from .source_studio import validate_labels
        labels0=compact(validate_labels(candidate_labels,region)[y0:y1,x0:x1],p.min_area)
        used={"mode":"registered_source","built_in_threshold_not_used":True}
    reject=np.zeros(int(labels0.max())+1,bool);rejected=[]
    geometry={}
    for prop in regionprops(labels0):
        circ=min(1.,4*math.pi*prop.area/prop.perimeter**2) if prop.perimeter>0 else None
        reasons=[]
        if max_area is not None and prop.area>max_area:reasons.append("max_area")
        if min_circularity is not None and (circ is None or circ<min_circularity):reasons.append("min_circularity")
        if max_circularity is not None and (circ is None or circ>max_circularity):reasons.append("max_circularity")
        if reasons:reject[prop.label]=True;rejected.append({"original_label":int(prop.label),"area_px2":int(prop.area),"circularity":circ,"reasons":reasons})
    removed=np.zeros(region.shape,bool);removed[y0:y1,x0:x1]=reject[labels0]
    labels=np.zeros(region.shape,np.int32)
    labels[y0:y1,x0:x1]=compact(np.where(reject[labels0],0,labels0))
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    for obj,prop in zip(objects,regionprops(labels)):
        obj["centroid_y_px"],obj["centroid_x_px"]=map(float,prop.centroid)
        obj["equivalent_diameter_px"]=float(prop.equivalent_diameter_area)
        obj["circularity"]=min(1.,4*math.pi*prop.area/prop.perimeter**2) if prop.perimeter>0 else None
        if p.pixel_size_um is not None:obj["equivalent_diameter_um"]=obj["equivalent_diameter_px"]*p.pixel_size_um
    areas=[o["area_px2"] for o in objects]
    m.update({"object_count":len(objects),"rejected_object_count":len(rejected),"mean_object_area_px2":float(np.mean(areas)) if areas else None,"median_object_area_px2":float(np.median(areas)) if areas else None})
    if assay=="colony":
        m["colony_count_estimate"]=len(objects)
        if plated_cells is not None:
            if roi!=(0,0,image.shape[1],image.shape[0]) or exclude is not None:raise ValueError("Plating efficiency requires complete well without exclusions")
            m["plating_efficiency_percent"]=100*len(objects)/plated_cells
    warnings=["Objects are estimates; circularity/area cannot reliably distinguish pores, debris or overlapping colonies.","Review original image and exclusions before publication."]
    if candidate_labels is None and exclude is not None and p.engine in ("otsu","local"):warnings.append("Adaptive threshold calculated on rectangular ROI, including excluded pixels; exclusions applied before object labeling.")
    return AssayOutput(labels,objects,m,{"assay":assay,"count_method":count_method if assay=="transwell" else None,"parameters":asdict(p),"effective_threshold":used,"roi":list(roi),"max_area":max_area,"min_circularity":min_circularity,"max_circularity":max_circularity,"plated_cells":plated_cells},warnings,{"roi":region,"rejected_mask":removed,"rejected_objects":rejected})

def scratch(image,threshold,window=15,closing=3,orientation="vertical",roi=None,exclude=None,pixel_size_um=None,corrected_labels=None,mode="fixed",factor=1.):
    image=_plane(image)
    if not math.isfinite(threshold) or not 0<=threshold<=1:raise ValueError("Texture threshold in normalized intensity units, 0-1")
    if type(window) is not int or window<3 or window>201 or window%2!=1 or type(closing) is not int or not 0<=closing<=50:raise ValueError("Invalid texture window/closing")
    if orientation not in ("vertical","horizontal"):raise ValueError("Invalid scratch orientation")
    p=Parameters(pixel_size_um=pixel_size_um)
    region,roi=_region(image.shape,roi,exclude)
    x0,y0,x1,y1=roi
    data=image[y0:y1,x0:x1].astype(np.float32)/np.iinfo(image.dtype).max
    avg=ndi.uniform_filter(data,size=window)
    sd=np.sqrt(np.maximum(0,ndi.uniform_filter(data*data,size=window)-avg*avg))
    valid=region[y0:y1,x0:x1]
    raw=(sd<=threshold)&valid
    if closing:
        raw=ndi.binary_closing(np.pad(raw,closing,mode="edge"),iterations=closing)[closing:-closing,closing:-closing]&valid
    labels,_=ndi.label(raw,structure=np.ones((3,3),bool))
    # Candidate must intersect central line; no forced gap fill.
    line=labels[:,labels.shape[1]//2] if orientation=="vertical" else labels[labels.shape[0]//2,:]
    candidates=np.unique(line[line>0])
    counts=np.bincount(labels.ravel())
    chosen=int(candidates[np.argmax(counts[candidates])]) if candidates.size else 0
    gap=np.zeros(image.shape,bool)
    if chosen:gap[y0:y1,x0:x1]=labels==chosen
    adaptive_info=None
    if mode!="fixed":
        from .scratch_adaptive import adaptive_gap
        gap,adaptive_info=adaptive_gap(image,mode,window,factor,closing,roi,exclude)
        chosen=int(gap.any())
    if corrected_labels is not None:gap=checked_labels(corrected_labels,region,binary=True)>0
    out=gap.astype(np.int32)
    widths=gap[y0:y1,x0:x1].sum(axis=1 if orientation=="vertical" else 0)
    eligible=valid.any(axis=1 if orientation=="vertical" else 0)
    widths=widths[eligible]
    warnings=["Low-texture central gap is a candidate, not a validated wound. Inspect detached cells, offset/rotated scratches and focus."]
    if mode!="fixed":warnings[0]="Adaptive texture candidate; visually verify wound, focus and detached cells."
    if not chosen:warnings.append("No candidate; zero could mean closure or detection failure.")
    if gap.sum()/region.sum()>.9:warnings.append("Over 90% of ROI classified as wound; inspect focus/threshold.")
    m={"wound_area_px2":int(gap.sum()),"roi_area_px2":int(region.sum()),"wound_area_percent":100*gap.sum()/region.sum(),"mean_width_px":float(widths.mean()),"median_width_px":float(np.median(widths)),"candidate_found":bool(chosen)}
    if pixel_size_um is not None:m.update({"wound_area_um2":m["wound_area_px2"]*pixel_size_um**2,"mean_width_um":m["mean_width_px"]*pixel_size_um})
    return AssayOutput(out,[{"scanline_index":int(i),"width_px":int(w)} for i,w in zip(np.flatnonzero(eligible),widths)],m,{"threshold":threshold,"window_px":window,"closing_iterations":closing,"orientation":orientation,"roi":list(roi),"pixel_size_um":pixel_size_um,"bit_depth":image.dtype.itemsize*8,"mode":mode,"factor":factor},warnings,{"roi":region,"adaptive_info":adaptive_info})

def closure(initial,later,elapsed_hours):
    if not math.isfinite(elapsed_hours) or elapsed_hours<=0:raise ValueError("Positive elapsed hours required")
    if initial.labels.shape!=later.labels.shape or initial.effective!=later.effective or not np.array_equal(initial.extra["roi"],later.extra["roi"]):raise ValueError("Paired images must use identical geometry, ROI, calibration and settings")
    a0=initial.metrics["wound_area_px2"];at=later.metrics["wound_area_px2"]
    if not a0:raise ValueError("Baseline area is zero; closure undefined")
    return {"initial_area_px2":a0,"later_area_px2":at,"elapsed_hours":elapsed_hours,"closure_percent":100*(a0-at)/a0,"closure_percent_per_hour":100*(a0-at)/a0/elapsed_hours,"review_required":True}

def edu(dapi,signal,nuclear_threshold,positive_threshold,positive_fraction=.5,min_area=20,seed_distance=8,watershed=True,roi=None,exclude=None,pixel_size_um=None,corrected_labels=None,nuclear_mode="fixed",nuclear_otsu_factor=.8):
    dapi,signal=_plane(dapi),_plane(signal)
    if dapi.shape!=signal.shape:raise ValueError("DAPI and EdU must be aligned same-shape planes")
    if not math.isfinite(positive_threshold) or not 0<positive_threshold<=np.iinfo(signal.dtype).max:raise ValueError("Threshold outside native intensity range")
    if not math.isfinite(positive_fraction) or not 0<positive_fraction<=1:raise ValueError("Positive fraction in (0,1]")
    p=Parameters(min_area=min_area,seed_distance=seed_distance,watershed=watershed,pixel_size_um=pixel_size_um)
    region,roi=_region(dapi.shape,roi,exclude)
    from .segmentation import nuclear_foreground
    fg,nuc_info=nuclear_foreground(dapi,region,nuclear_threshold,nuclear_mode,nuclear_otsu_factor)
    labels=separate(fg,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    n=int(labels.max())
    counts=np.bincount(labels.ravel(),minlength=n+1)
    positive=np.bincount(labels.ravel(),weights=(signal>=positive_threshold).ravel(),minlength=n+1)
    sums=np.bincount(labels.ravel(),weights=signal.ravel(),minlength=n+1)
    pos=np.zeros(n+1,bool)
    for row in objects:
        i=row["label"];frac=float(positive[i]/counts[i]);pos[i]=frac>=positive_fraction
        row.update({"edu_positive_fraction":frac,"edu_mean_raw":float(sums[i]/counts[i]),"edu_positive":bool(pos[i])})
    npos=int(pos.sum())
    m.update({"nuclear_count":n,"edu_positive_count":npos,"edu_positive_percent":100*npos/n if n else None})
    return AssayOutput(labels,objects,m,{**nuc_info,"edu_threshold_raw":positive_threshold,"positive_fraction":positive_fraction,"parameters":asdict(p),"roi":list(roi),"dapi_dtype":str(dapi.dtype),"edu_dtype":str(signal.dtype)},["Verify channel registration, acquisition settings, background and positive/negative controls. Thresholds are native raw units, not per-image rescaled.","Nuclear objects are proxies for cells; no EdU rate if no nuclei."],{"roi":region,"positive_labels":np.where(pos[labels],labels,0).astype(np.int32)})

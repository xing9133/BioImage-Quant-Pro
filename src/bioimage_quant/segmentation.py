"""CPU-first 2D segmentation. Input intensities are never modified on disk."""
import numpy as np
from scipy import ndimage as ndi

ENGINES=("purple","otsu","local","hsv","lab")
def algorithm_id(params):
    if any((params.median_radius,params.opening_radius,params.closing_radius,params.hole_area)):
        return f"transwell-{params.engine}-pipeline-v3"
    if params.engine=="purple" and not params.watershed:
        return "transwell-purple-components-v1"
    return f"transwell-{params.engine}-{'watershed' if params.watershed else 'components'}-v2"

def compact(labels,min_area=1):
    from skimage.segmentation import relabel_sequential
    a=np.asarray(labels)
    if a.ndim!=2 or a.dtype.kind not in "iu" or np.any(a<0):
        raise ValueError("Invalid 2D nonnegative integer labels")
    a,_,_=relabel_sequential(a)
    if a.size and a.max():
        keep=np.bincount(a.ravel())>=min_area
        keep[0]=False
        a=np.where(keep[a],a,0)
        a,_,_=relabel_sequential(a)
    return a.astype(np.int32)

def foreground(image,p):
    if p.median_radius:
        import cv2
        image=cv2.medianBlur(image,2*p.median_radius+1)
    rgb=image.astype(np.float32)/255
    score=np.minimum(rgb[...,0],rgb[...,2])-rgb[...,1]
    used={"score":"purple","threshold":p.threshold}
    if p.engine=="purple":
        raw=score>=p.threshold
    elif p.engine=="otsu":
        from skimage.filters import threshold_otsu
        if np.ptp(score)==0:
            raw=score>=p.threshold
            used={"score":"purple","constant_image":True,"threshold":p.threshold}
        else:
            t=float(threshold_otsu(score))
            t=max(p.threshold,t)
            raw=score>=t
            used={"score":"purple","threshold":t,"floor":p.threshold}
    elif p.engine=="local":
        # Local mean plus a fixed contrast offset and global chromatic floor.
        local=ndi.uniform_filter(score,size=p.local_window,mode="reflect")
        raw=(score>=p.threshold)&(score>local+p.local_offset)
        used={"score":"purple","floor":p.threshold,"window_px":p.local_window,"offset":p.local_offset}
    elif p.engine=="hsv":
        import cv2
        hsv=cv2.cvtColor(image,cv2.COLOR_RGB2HSV)
        h,s,v=np.moveaxis(hsv,-1,0)
        raw=(h>=p.hue_low)&(h<=p.hue_high)&(s>=round(255*p.threshold))&(v>0)
        used={"opencv_hue_range_0_179":[p.hue_low,p.hue_high],"saturation_floor":p.threshold}
    elif p.engine=="lab":
        import cv2
        lab=cv2.cvtColor(rgb,cv2.COLOR_RGB2LAB)
        a,b=lab[...,1],lab[...,2]
        raw=(a>=p.threshold*100)&(b<=0)
        used={"lab_a_floor":p.threshold*100,"lab_b_max":0}
    else:
        raise ValueError("Unknown segmentation engine")
    used["median_radius_px"]=p.median_radius
    return raw,used

def clean_foreground(mask,p,region=None):
    """Whitelisted morphology; exclusion clipping at every stage. No source edit."""
    from skimage.morphology import disk,remove_small_holes
    valid=np.ones(mask.shape,bool) if region is None else np.asarray(region,bool)
    if valid.shape!=mask.shape:raise ValueError("ROI mismatch")
    out=mask & valid
    if p.opening_radius:out=ndi.binary_opening(out,structure=disk(p.opening_radius)) & valid
    if p.closing_radius:out=ndi.binary_closing(out,structure=disk(p.closing_radius)) & valid
    if p.hole_area:out=remove_small_holes(out,area_threshold=p.hole_area,connectivity=2) & valid
    return out

def separate(mask,p):
    structure=np.ones((3,3),bool)
    components,_=ndi.label(mask,structure=structure)
    components=compact(components,p.min_area)
    if not p.watershed or not components.max():
        return components
    from skimage.feature import peak_local_max
    from skimage.segmentation import watershed
    # Pad to provide a background even when foreground reaches the edges.
    fg=components>0
    dist=ndi.distance_transform_edt(np.pad(fg,1))[1:-1,1:-1]
    coords=peak_local_max(dist,min_distance=p.seed_distance,labels=components,exclude_border=False)
    seeds=np.zeros_like(components)
    for i,(y,x) in enumerate(coords,1): seeds[y,x]=i
    # Every connected foreground component must have a seed.
    seeded=set(np.unique(components[seeds>0]))
    next_id=len(coords)+1
    for i,sl in enumerate(ndi.find_objects(components),1):
        if sl is None or i in seeded:continue
        local=np.where(components[sl]==i,dist[sl],-1)
        y,x=np.unravel_index(np.argmax(local),local.shape)
        seeds[sl][y,x]=next_id;next_id+=1
    labels=watershed(-dist,seeds,mask=fg,connectivity=structure)
    return compact(labels,p.min_area)

def segment_rgb(image,p):
    if image.ndim!=3 or image.shape[-1]!=3 or image.dtype!=np.uint8 or not image.size:
        raise ValueError("expected nonempty 8-bit RGB image")
    if image.shape[0]*image.shape[1]>p.max_pixels:
        raise ValueError("Image exceeds CPU pixel budget; choose smaller ROI, no silent downsampling")
    mask,used=foreground(image,p)
    return separate(clean_foreground(mask,p),p),used

def boundaries(labels):
    from skimage.segmentation import find_boundaries
    return find_boundaries(labels,mode="inner",connectivity=2)&(labels>0)


def nuclear_foreground(image,region,fixed_threshold,mode="fixed",factor=.8):
    """Fixed raw threshold or ROI-only Otsu × factor. Native bit depth preserved."""
    if mode=="fixed":
        if not np.isfinite(fixed_threshold) or not 0<fixed_threshold<=np.iinfo(image.dtype).max:raise ValueError("Nuclear threshold outside native range")
        t=float(fixed_threshold);mask=(image>=t)&region
        info={"nuclear_mode":"fixed","nuclear_threshold_raw":t,"nuclear_threshold_comparison":">="}
    elif mode=="otsu":
        from skimage.filters import threshold_otsu
        if not np.isfinite(factor) or not .1<=factor<=2:raise ValueError("Otsu factor must be 0.1–2")
        vals=image[region]
        if np.ptp(vals)==0:raise ValueError("Constant nuclear ROI: Otsu threshold undefined; inspect image")
        t=float(threshold_otsu(vals))*factor;mask=(image>t)&region
        info={"nuclear_mode":"otsu","nuclear_threshold_raw":t,"nuclear_otsu_factor":float(factor),"nuclear_threshold_comparison":">","nuclear_threshold_scope":"eligible ROI"}
    else:raise ValueError("Unknown nuclear threshold mode")
    return mask,info

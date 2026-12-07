"""Experimental soma seeds for native 2D IBA1 images; no reference at inference."""
import numpy as np
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.filters import threshold_otsu

MODES=("fixed","distance_peaks","adaptive_peaks")

def soma_candidates(signal,region,fg,threshold,soma_radius,seed_distance,mode,soma_threshold=None):
    if mode not in MODES[1:]:raise ValueError("Unknown experimental soma mode")
    # Adaptive mode uses ROI-only Otsu, keeping a user-specified native raw floor.
    effective=float(threshold)
    if mode=="adaptive_peaks" and np.ptp(signal[region])>0:
        effective=max(effective,float(threshold_otsu(signal[region])))
        fg=(signal>=effective)&region
    dist=ndi.distance_transform_edt(np.pad(fg,1))[1:-1,1:-1]
    # Distance maxima favor thick somata over thin processes. Smooth distance
    # inside valid foreground to suppress multiple adjacent pixel maxima.
    sigma=max(.5,soma_radius/3)
    smooth=ndi.gaussian_filter(dist,sigma=sigma)
    eligible=(dist>=soma_radius)&fg
    if soma_threshold is not None:eligible&=signal>=soma_threshold
    score=np.where(eligible,smooth,0)
    centers=peak_local_max(score,min_distance=seed_distance,threshold_abs=0,exclude_border=False,labels=eligible.astype(np.uint8))
    seeds=np.zeros(signal.shape,np.int32)
    # Retain compact soma cores around accepted centers, not entire processes.
    # Assign nearest seed within radius; preserve one connected seed per peak.
    for i,(y,x) in enumerate(centers,1):
        seeds[y,x]=i
    if len(centers):
        d,idx=ndi.distance_transform_edt(seeds==0,return_indices=True)
        nearest=seeds[tuple(idx)]
        cores=(d<=max(1,soma_radius-1))&eligible
        # core may contain disconnected fragments in irregular profiles: retain
        # only the connected fragment containing its seed.
        for i,(y,x) in enumerate(centers,1):
            radius=max(1,soma_radius-1)
            sy=slice(max(0,y-radius),min(signal.shape[0],y+radius+1));sx=slice(max(0,x-radius),min(signal.shape[1],x+radius+1))
            mask=cores[sy,sx]&(nearest[sy,sx]==i)
            cc,_=ndi.label(mask,structure=np.ones((3,3),bool))
            ident=cc[y-sy.start,x-sx.start]
            if ident:seeds[sy,sx][cc==ident]=i
    return fg,seeds,{"mode":mode,"effective_foreground_threshold_raw":effective,"seed_count":len(centers),"distance_smoothing_sigma_px":sigma,"minimum_seed_distance_px":seed_distance,"qc":"experimental; independent morphology masks required"}

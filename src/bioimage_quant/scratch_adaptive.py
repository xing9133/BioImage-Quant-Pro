"""CPU wound candidates; no reference data used during inference."""
import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu,rank
from skimage.morphology import disk
from .cell_assays import _plane,_region

MODES=("multiscale","gradient","entropy","robust_texture")
def adaptive_gap(image,mode="multiscale",window=21,factor=1.,closing=7,roi=None,exclude=None):
    image=_plane(image)
    if mode not in MODES or type(window) is not int or not 5<=window<=101 or window%2!=1 or not np.isfinite(factor) or not .5<=factor<=1.5 or type(closing) is not int or not 0<=closing<=40:
        raise ValueError("Invalid adaptive scratch parameters")
    region,roi=_region(image.shape,roi,exclude)
    x0,y0,x1,y1=roi;valid=region[y0:y1,x0:x1]
    a=image[y0:y1,x0:x1].astype(np.float32)
    if mode=="robust_texture":
        from .scratch_robust import robust_texture
        crop,info=robust_texture(a,valid,window,factor,closing)
        result=np.zeros(image.shape,bool);result[y0:y1,x0:x1]=crop
        return result,info
    lo,hi=np.percentile(a[valid],[1,99])
    result=np.zeros(image.shape,bool)
    if hi<=lo:return result,{"threshold":None,"normalization":[float(lo),float(hi)],"qc":"constant intensity"}
    a=np.clip((a-lo)/(hi-lo),0,1)
    def sd(w):
        mu=ndi.uniform_filter(a,size=w)
        return np.sqrt(np.maximum(0,ndi.uniform_filter(a*a,size=w)-mu*mu))
    if mode=="multiscale":
        texture=(sd(window)+sd(window//2*2+1 if window==5 else max(3,window//2//2*2+1)))/2
    elif mode=="gradient":
        gx=np.diff(a,axis=1,append=a[:,-1:]);gy=np.diff(a,axis=0,append=a[-1:,:])
        texture=ndi.uniform_filter(np.hypot(gx,gy),size=window)
    else:
        # Quantize for texture feature ONLY, never for fluorescence measurement.
        texture=rank.entropy(np.round(a*31).astype(np.uint8),disk(window//2)).astype(np.float32)
    vals=texture[valid]
    if np.ptp(vals)<=1e-7:return result,{"threshold":None,"normalization":[float(lo),float(hi)],"qc":"constant texture"}
    t=float(threshold_otsu(vals))*factor
    raw=(texture<=t)&valid
    if closing:
        raw=ndi.binary_closing(np.pad(raw,closing,mode="edge"),iterations=closing)[closing:-closing,closing:-closing]&valid
    # Fill small enclosed holes only; never force central strip.
    filled=ndi.binary_fill_holes(raw)&valid
    holes,n=ndi.label(filled&~raw)
    sizes=np.bincount(holes.ravel());keep=sizes<=window**2;keep[0]=False
    raw|=keep[holes]
    labels,n=ndi.label(raw,structure=np.ones((3,3),bool))
    if n:
        counts=np.bincount(labels.ravel());counts[0]=0
        chosen=int(np.argmax(counts))
        result[y0:y1,x0:x1]=labels==chosen
    frac=float(result.sum()/region.sum())
    return result,{"threshold":t,"normalization":[float(lo),float(hi)],"qc":"inspect near-full or tiny candidate" if frac>.95 or frac<.005 else "review required"}

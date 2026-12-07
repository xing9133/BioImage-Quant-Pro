"""Experimental ROI-aware wound texture candidate; no reference at inference."""
import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

def robust_texture(data,valid,window,factor,closing):
    """Work on a rectangular crop; masked moments ignore excluded pixels.
    Returns one connected low-texture candidate and diagnostic metadata.
    """
    lo,hi=np.percentile(data[valid],[1,99])
    empty=np.zeros(data.shape,bool)
    info={"normalization":[float(lo),float(hi)],"threshold":None,
          "feature":"masked multiscale standard deviation + gradient"}
    if hi<=lo:return empty,{**info,"qc":"constant intensity"}
    a=np.clip((data-lo)/(hi-lo),0,1).astype(np.float32)
    v=valid.astype(np.float32)
    def smooth(x,w,mask=v):
        denom=ndi.uniform_filter(mask,size=w,mode="constant")
        return np.divide(ndi.uniform_filter(x*mask,size=w,mode="constant"),denom,
                         out=np.zeros_like(x),where=denom>1e-6)
    def std(w):
        mu=smooth(a,w);return np.sqrt(np.maximum(0,smooth(a*a,w)-mu*mu))
    small=max(3,window//2//2*2+1)
    big=min(101,window*2-1)
    gx=np.zeros_like(a);gy=np.zeros_like(a);mx=np.zeros_like(v);my=np.zeros_like(v)
    gx[:,:-1]=np.abs(np.diff(a,axis=1));mx[:,:-1]=valid[:,:-1]&valid[:,1:]
    gy[:-1,:]=np.abs(np.diff(a,axis=0));my[:-1,:]=valid[:-1,:]&valid[1:,:]
    grad=(smooth(gx,window,mx)+smooth(gy,window,my))/2
    features=[]
    for x in (std(small),std(window),std(big),grad):
        q1,q2=np.percentile(x[valid],[5,95])
        if q2-q1>1e-6:features.append(np.clip((x-q1)/(q2-q1),0,1))
    if not features:return empty,{**info,"qc":"constant texture"}
    texture=np.mean(features,axis=0)
    if np.ptp(texture[valid])<=1e-6:return empty,{**info,"qc":"constant texture"}
    t=float(threshold_otsu(texture[valid]))*factor
    raw=(texture<=t)&valid
    if closing:
        raw=ndi.binary_closing(np.pad(raw,closing,mode="edge"),iterations=closing)[closing:-closing,closing:-closing]&valid
    # Only fill small holes completely enclosed by the candidate and eligible ROI.
    holes=ndi.binary_fill_holes(raw)&~raw&valid
    labs,_=ndi.label(holes);counts=np.bincount(labs.ravel())
    keep=counts<=window**2;keep[0]=False
    blocked=ndi.binary_dilation(~valid)&holes
    keep[np.unique(labs[blocked])]=False
    raw|=keep[labs]
    labs,n=ndi.label(raw,structure=np.ones((3,3),bool))
    if n:
        sizes=np.bincount(labs.ravel());sizes[0]=0
        raw=labs==np.argmax(sizes)
    fraction=float(raw.sum()/valid.sum())
    return raw,{**info,"threshold":t,"features_used":len(features),"candidate_fraction":fraction,
                "qc":"inspect near-full or tiny candidate" if fraction>.95 or fraction<.005 else "review required"}

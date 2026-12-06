"""Display-only composites; no mutation or quantitative normalization."""
import numpy as np
def composite(channels,colors=None):
    if not channels:raise ValueError("No display channels")
    palette=colors or [(0,0,1),(0,1,0),(1,0,0),(1,0,1),(0,1,1),(1,1,0),(1,.5,0),(1,1,1),(0.5,0.5,1)]
    if len(channels)>len(palette):raise ValueError("Too many channels")
    shape=np.asarray(channels[0]).shape
    if len(shape)!=2:raise ValueError("YX only")
    out=np.zeros((*shape,3),np.float32)
    for a,color in zip(channels,palette):
        a=np.asarray(a)
        if a.shape!=shape:raise ValueError("Aligned channels required")
        lo,hi=np.percentile(a,(1,99.8))
        if hi<=lo:hi=float(a.max());lo=float(a.min())
        if hi>lo:out+=np.clip((a.astype(np.float32)-lo)/(hi-lo),0,1)[...,None]*np.asarray(color,dtype=np.float32)
    return np.round(np.clip(out,0,1)*255).astype(np.uint8)

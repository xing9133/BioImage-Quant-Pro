"""Display-only acceleration; never cache measurements or modify native pixels."""
from collections import OrderedDict
from pathlib import Path
import numpy as np
from PIL import Image

def stretch_uint(image):
    """Exact linear percentile stretch for uint8/16, using a bounded lookup table."""
    a=np.asarray(image)
    if a.ndim!=2 or a.dtype not in (np.uint8,np.uint16) or not a.size:
        v=a.astype(float);lo,hi=np.percentile(v,(1,99))
        return np.clip((v-lo)/max(1,hi-lo)*255,0,255).astype(np.uint8)
    # Histogram avoids full-size float64 images and percentile sorting.
    counts=np.zeros(256 if a.dtype==np.uint8 else 65536,dtype=np.int64)
    for y in range(0,a.shape[0],256):
        counts+=np.bincount(a[y:y+256].ravel(),minlength=len(counts))
    cum=counts.cumsum()
    def percentile(q):
        rank=(a.size-1)*q
        lower=int(np.floor(rank));upper=int(np.ceil(rank));t=rank-lower
        x=float(np.searchsorted(cum,lower,side="right"));y=float(np.searchsorted(cum,upper,side="right"))
        return x+(y-x)*t if t<.5 else y-(y-x)*(1-t)
    lo,hi=percentile(.01),percentile(.99)
    lut=np.clip((np.arange(len(counts),dtype=float)-lo)/max(1,hi-lo)*255,0,255).astype(np.uint8)
    return lut[a]

class DisplayCache:
    """Bounded LRU of original display rasters, not a source for analysis.
    File stat identity invalidates normal edits/replacements; formal analysis
    always reads and hashes actual source bytes independently.
    """
    def __init__(self,budget=64*1024*1024,max_entries=4):
        self.budget=budget;self.max_entries=max_entries;self.entries=OrderedDict();self.bytes=0;self.hits=0;self.misses=0
    def clear(self):
        self.entries.clear();self.bytes=0
    def get(self,path,channel,rgb,loader):
        p=Path(path).resolve()
        def key():
            s=p.stat()
            return (str(p),channel,bool(rgb),s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_ino,s.st_dev)
        k=key()
        if k in self.entries:
            self.hits+=1;self.entries.move_to_end(k)
            image,meta,n=self.entries[k];return image,dict(meta)
        self.misses+=1
        for old in list(self.entries):
            if old[:3]==k[:3]:
                _,_,n=self.entries.pop(old);self.bytes-=n
        a,_=loader(p,channel,rgb)
        if key()!=k:raise ValueError("Image changed during display read")
        meta={"shape":tuple(a.shape),"dtype":str(a.dtype),"maximum":float(a.max())}
        image=Image.fromarray(a if rgb else stretch_uint(a))
        # Pillow may hold references to array storage. Account conservatively.
        n=image.width*image.height*(4 if rgb else 1)
        if n<=self.budget and self.max_entries>0:
            while self.entries and (self.bytes+n>self.budget or len(self.entries)>=self.max_entries):
                _,(_,_,old_n)=self.entries.popitem(last=False);self.bytes-=old_n
            self.entries[k]=(image,meta,n);self.bytes+=n
        return image,dict(meta)

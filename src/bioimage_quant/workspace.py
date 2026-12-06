"""CPU-only project metadata, presets, and auditable ROI/mask editing."""
from dataclasses import dataclass, asdict
from datetime import datetime, timezone
from pathlib import Path
import hashlib
import io
import json
import math
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from .core import Parameters, TranswellColor, measure_labels
from . import __version__

def now():
    return datetime.now(timezone.utc).isoformat()

def write_json(path, value):
    with Path(path).open("x", encoding="utf-8") as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)

def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def digest(data):
    return hashlib.sha256(data).hexdigest()

def mask_hash(mask):
    return digest(np.ascontiguousarray(mask, dtype=np.uint8).tobytes())

def load_rgb(path):
    raw = Path(path).read_bytes()
    with Image.open(io.BytesIO(raw)) as im:
        if im.mode != "RGB" or getattr(im, "n_frames", 1) != 1:
            raise ValueError("Only single-frame 8-bit RGB images; no implicit conversion.")
        arr = np.array(im, copy=True)
    return arr, digest(raw)

@dataclass(frozen=True)
class Sample:
    path: str
    group: str
    replicate: str
    field: str
    def __post_init__(self):
        for key in ("path","group","replicate","field"):
            value = getattr(self,key)
            if not isinstance(value,str) or not value.strip():
                raise ValueError(f"{key} is required")
        if not Path(self.path).is_absolute():
            raise ValueError("Project paths must be absolute local paths")

@dataclass(frozen=True)
class Project:
    samples: tuple[Sample, ...]
    def __post_init__(self):
        fields = set()
        paths = set()
        groups = {}
        for s in self.samples:
            path = str(Path(s.path).resolve())
            key = (s.replicate, s.field)
            if key in fields or path in paths:
                raise ValueError("Duplicate field or source path")
            if s.replicate in groups and groups[s.replicate] != s.group:
                raise ValueError("Replicate IDs must be globally unique across groups")
            fields.add(key)
            paths.add(path)
            groups[s.replicate] = s.group
    def save(self,path):
        write_json(path,{"schema":1,"samples":[asdict(s) for s in self.samples]})
    @classmethod
    def load(cls,path):
        data=read_json(path)
        if data.get("schema") != 1:
            raise ValueError("Unsupported project schema")
        return cls(tuple(Sample(**s) for s in data["samples"]))

def save_preset(path, params):
    write_json(path,{"schema":1,"assay":"transwell","algorithm":TranswellColor.algorithm,"parameters":asdict(params),"software_version":__version__})

def load_preset(path):
    data=read_json(path)
    if data.get("schema") != 1 or data.get("assay") != "transwell" or data.get("algorithm") != TranswellColor.algorithm:
        raise ValueError("Incompatible preset")
    return Parameters(**data["parameters"])

class Review:
    """Binary foreground correction; connected regions are not validated instances."""
    def __init__(self, sample, params, roi=None):
        self.sample, self.params = sample, params
        self.image, self.source_sha256 = load_rgb(sample.path)
        h,w = self.image.shape[:2]
        self.roi = (0,0,w,h) if roi is None else tuple(roi)
        if len(self.roi)!=4 or any(type(v) is not int for v in self.roi):
            raise ValueError("ROI must be four integer coordinates")
        x0,y0,x1,y1=self.roi
        if not (0<=x0<x1<=w and 0<=y0<y1<=h):
            raise ValueError("Invalid ROI")
        self.region=np.zeros((h,w),bool)
        self.region[y0:y1,x0:x1]=True
        # Run the area filter on the crop, not the entire field before clipping.
        result=TranswellColor().analyze(self.image[y0:y1,x0:x1],params)
        self.original=np.zeros((h,w),bool)
        self.original[y0:y1,x0:x1]=result.labels>0
        self.mask=self.original.copy()
        self.audit=[]
        self.undo_stack=[]
        self.reviewed=False
    def _edit(self, operation, updated, details):
        updated=np.asarray(updated,dtype=bool) & self.region
        if np.array_equal(updated,self.mask):
            return
        self.undo_stack.append(self.mask.copy())
        if len(self.undo_stack)>10:
            self.undo_stack.pop(0)
        before=mask_hash(self.mask)
        self.mask=updated
        self.audit.append({"utc":now(),"operation":operation,"details":details,"before":before,"after":mask_hash(self.mask)})
        self.reviewed=False
    def brush(self,x,y,radius,add):
        if type(radius) is not int or radius<1 or radius>1000:
            raise ValueError("Brush radius must be 1-1000 pixels")
        h,w=self.mask.shape
        if not (0<=x<w and 0<=y<h):
            raise ValueError("Point outside image")
        x0,x1=max(0,x-radius),min(w,x+radius+1)
        y0,y1=max(0,y-radius),min(h,y+radius+1)
        yy,xx=np.ogrid[y0:y1,x0:x1]
        disk=(xx-x)**2+(yy-y)**2<=radius**2
        updated=self.mask.copy()
        updated[y0:y1,x0:x1][disk]=bool(add)
        self._edit("paint" if add else "erase",updated,{"x":int(x),"y":int(y),"radius_px":radius})
    def stroke(self,points,radius,add):
        if type(radius) is not int or not 1<=radius<=1000:
            raise ValueError("Brush radius must be 1-1000 pixels")
        if not points or any(p is None for p in points):
            raise ValueError("Invalid stroke")
        updated=self.mask.copy()
        h,w=updated.shape
        for (ax,ay),(bx,by) in zip(points,points[1:]+[points[-1]]):
            if not (0<=ax<w and 0<=bx<w and 0<=ay<h and 0<=by<h):
                raise ValueError("Point outside image")
            steps=max(1,math.ceil(math.hypot(bx-ax,by-ay)/max(1,radius/2)))
            for i in range(steps+1):
                x=round(ax+(bx-ax)*i/steps);y=round(ay+(by-ay)*i/steps)
                x0,x1=max(0,x-radius),min(w,x+radius+1)
                y0,y1=max(0,y-radius),min(h,y+radius+1)
                yy,xx=np.ogrid[y0:y1,x0:x1]
                updated[y0:y1,x0:x1][(xx-x)**2+(yy-y)**2<=radius**2]=bool(add)
        self._edit("paint_stroke" if add else "erase_stroke",updated,{"points":[list(p) for p in points],"radius_px":radius})
    def delete_component(self,x,y):
        if not (0<=y<self.mask.shape[0] and 0<=x<self.mask.shape[1]):
            raise ValueError("Point outside image")
        labels=self.labels()
        target=labels[y,x]
        if target:
            self._edit("delete_component",self.mask & (labels!=target),{"x":int(x),"y":int(y),"label":int(target)})
    def undo(self):
        if self.undo_stack:
            before=mask_hash(self.mask)
            self.mask=self.undo_stack.pop()
            self.audit.append({"utc":now(),"operation":"undo","before":before,"after":mask_hash(self.mask)})
            self.reviewed=False
    def confirm(self):
        self.reviewed=True
        self.audit.append({"utc":now(),"operation":"confirm_review","mask_sha256":mask_hash(self.mask)})
    def labels(self, original=False):
        return ndi.label(self.original if original else self.mask, structure=np.ones((3,3),bool))[0].astype(np.int32)
    def measure(self,original=False):
        labels=self.labels(original)
        x0,y0,x1,y1=self.roi
        objects,metrics=measure_labels(labels[y0:y1,x0:x1],self.params)
        metrics["image_area_px2"]=int(labels.size)
        metrics["roi_area_px2"]=metrics.pop("field_area_px2")
        return objects,metrics
    def overlay(self):
        image=self.image.copy()
        edge=self.mask & ~ndi.binary_erosion(self.mask)
        image[edge]=[0,255,0]
        return image

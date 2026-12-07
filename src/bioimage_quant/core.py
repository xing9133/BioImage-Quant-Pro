from dataclasses import dataclass, asdict
from typing import Protocol
import numpy as np
from scipy import ndimage as ndi

@dataclass(frozen=True)
class Parameters:
    threshold: float = 0.15
    min_area: int = 20
    pixel_size_um: float | None = None
    engine: str = 'purple'
    watershed: bool = False
    seed_distance: int = 8
    local_window: int = 31
    local_offset: float = 0.02
    hue_low: int = 125
    hue_high: int = 179
    max_pixels: int = 16000000
    median_radius: int = 0
    opening_radius: int = 0
    closing_radius: int = 0
    hole_area: int = 0
    def __post_init__(self):
        for key,limit in (("median_radius",3),("opening_radius",5),("closing_radius",5),("hole_area",500)):
            v=getattr(self,key)
            if type(v) is not int or not 0<=v<=limit:raise ValueError(f"Invalid {key}; require integer 0–{limit}")
        if not np.isfinite(self.threshold) or not 0 < self.threshold <= 1:
            raise ValueError('threshold must be in (0,1]')
        if isinstance(self.min_area, bool) or not isinstance(self.min_area,int) or self.min_area < 1:
            raise ValueError('min_area must be a positive integer')
        if self.pixel_size_um is not None and (not np.isfinite(self.pixel_size_um) or self.pixel_size_um <= 0):
            raise ValueError('pixel size must be positive and finite')
        from .segmentation import ENGINES
        if self.engine not in ENGINES or type(self.watershed) is not bool:
            raise ValueError('Invalid engine or watershed setting')
        if type(self.seed_distance) is not int or not 1<=self.seed_distance<=512:
            raise ValueError('seed distance must be 1-512 px')
        if type(self.local_window) is not int or not 3<=self.local_window<=501 or self.local_window%2!=1:
            raise ValueError('local window must be odd, 3-501 px')
        if not np.isfinite(self.local_offset) or not 0<=self.local_offset<=1:
            raise ValueError('invalid local offset')
        if type(self.hue_low) is not int or type(self.hue_high) is not int or not 0<=self.hue_low<=self.hue_high<=179:
            raise ValueError('invalid HSV hue range')
        if type(self.max_pixels) is not int or not 1<=self.max_pixels<=64000000:
            raise ValueError('invalid pixel budget')

@dataclass
class Result:
    labels: np.ndarray
    objects: list[dict]
    metrics: dict
    parameters: dict
    algorithm: str
    warnings: list[str]
    effective_parameters: dict | None = None

class Assay(Protocol):
    def analyze(self,image: np.ndarray,params: Parameters) -> Result: ...

def measure_labels(labels, params):
    if labels.ndim != 2 or not labels.size or labels.dtype.kind not in 'iu' or np.any(labels < 0):
        raise ValueError('expected nonempty 2D nonnegative integer labels')
    ids, counts = np.unique(labels[labels > 0], return_counts=True)
    objects = [{'label':int(i),'area_px2':int(n)} for i,n in zip(ids,counts)]
    area = int(np.count_nonzero(labels))
    metrics = {'component_count':len(objects),'positive_area_px2':area,'field_area_px2':int(labels.size),'positive_area_percent':100*area/labels.size}
    if params.pixel_size_um is not None:
        for row in objects: row['area_um2'] = row['area_px2']*params.pixel_size_um**2
        metrics['positive_area_um2'] = area*params.pixel_size_um**2
    return objects,metrics

class TranswellColor:
    algorithm = 'transwell-purple-components-v1'
    def analyze(self,image,params):
        from .segmentation import segment_rgb, algorithm_id
        labels,used=segment_rgb(image,params)
        objects,metrics=measure_labels(labels,params)
        warnings=['Segmentation objects are estimates, not validated individual cell counts.','Review foreground, artifacts and any split boundaries.']
        if not objects: warnings.append('No objects detected; review staining and threshold.')
        return Result(labels,objects,metrics,asdict(params),algorithm_id(params),warnings,used)
ASSAYS: dict[str,Assay] = {'transwell':TranswellColor()}

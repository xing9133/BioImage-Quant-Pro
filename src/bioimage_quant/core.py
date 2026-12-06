from dataclasses import dataclass, asdict
from typing import Protocol
import numpy as np
from scipy import ndimage as ndi

@dataclass(frozen=True)
class Parameters:
    threshold: float = 0.15
    min_area: int = 20
    pixel_size_um: float | None = None
    def __post_init__(self):
        if not np.isfinite(self.threshold) or not 0 < self.threshold <= 1:
            raise ValueError('threshold must be in (0,1]')
        if isinstance(self.min_area, bool) or not isinstance(self.min_area,int) or self.min_area < 1:
            raise ValueError('min_area must be a positive integer')
        if self.pixel_size_um is not None and (not np.isfinite(self.pixel_size_um) or self.pixel_size_um <= 0):
            raise ValueError('pixel size must be positive and finite')

@dataclass
class Result:
    labels: np.ndarray
    objects: list[dict]
    metrics: dict
    parameters: dict
    algorithm: str
    warnings: list[str]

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
        if image.ndim != 3 or image.shape[-1] != 3 or image.dtype != np.uint8 or not image.size:
            raise ValueError('expected nonempty 8-bit RGB image')
        rgb = image.astype(np.float32)/255
        score = np.minimum(rgb[...,0],rgb[...,2])-rgb[...,1]
        labels,_ = ndi.label(score >= params.threshold,structure=np.ones((3,3),bool))
        keep = np.bincount(labels.ravel()) >= params.min_area
        keep[0] = False
        labels,_ = ndi.label(keep[labels],structure=np.ones((3,3),bool))
        labels = labels.astype(np.int32)
        objects,metrics = measure_labels(labels,params)
        warnings = ['Connected components are estimates, not validated individual cell counts.','Whole field analyzed; no ROI or scale-bar/debris exclusion implemented.']
        if not objects: warnings.append('No objects detected; review staining and threshold.')
        return Result(labels,objects,metrics,asdict(params),self.algorithm,warnings)
ASSAYS: dict[str,Assay] = {'transwell':TranswellColor()}

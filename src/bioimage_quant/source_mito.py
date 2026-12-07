"""2D mitochondrial network validation, not fission/fusion or mass inference."""
import numpy as np
from scipy import ndimage as ndi
from skimage.morphology import skeletonize
from skimage.measure import regionprops
from .microglia import graph_metrics
from .segmentation import compact,separate
from .core import Parameters
from .fluorescence import _threshold

MITO_CONTRACT="""Implement segment(rgb, eligible). rgb is a native 2D uint8/uint16 mitochondrial fluorescence plane, not RGB. eligible is boolean ROI. Return nonnegative integer labels; zero background. Host treats all foreground as 8-connected networks and applies fixed minimum area. Preserve thin branches, connectivity and genuine gaps; do not split touching network foreground into artificial instances. No reference masks, file/network access or host commands. Host computes clDice, footprint, skeleton length, branch and junction errors and native intensity; no mitochondrial mass, membrane potential or dynamic fission/fusion inference."""
MITO_EXAMPLE="""import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

def segment(rgb, eligible):
    values = rgb[eligible]
    if not values.size or values.min() == values.max():
        return np.zeros(rgb.shape, np.int32)
    t = threshold_otsu(values)
    return ndi.label((rgb > t) & eligible, structure=np.ones((3,3),bool))[0]
"""
TOPOLOGY_METRICS=("cldice","absolute_skeleton_length_error_px","absolute_branch_count_error","absolute_junction_count_error","absolute_footprint_error_px2")
def mito_labels(labels,min_area=1):
    a=np.asarray(labels)
    if a.ndim!=2 or not a.size or a.dtype.kind not in "iub" or np.any(a<0) or a.max()>2147483647:raise ValueError("Invalid mitochondrial foreground labels")
    return compact(ndi.label(a>0,structure=np.ones((3,3),bool))[0],min_area)
def mito_baseline(image,region,settings):
    if settings.get("watershed",False):raise ValueError("Mitochondrial networks do not use watershed")
    p=Parameters(min_area=settings.get("min_area",5),pixel_size_um=settings.get("pixel_size_um"))
    return separate((image>=_threshold(settings["threshold"],image))&region,p)
def mito_filter(labels,settings):
    if settings.get("watershed",False):raise ValueError("Mitochondrial networks do not use watershed")
    return mito_labels(labels,settings.get("min_area",5))
def descriptors(labels):
    mask=labels>0;sk=np.zeros(mask.shape,bool)
    sums={"skeleton_length_px":0.,"branch_count":0,"junction_cluster_count":0}
    for prop in regionprops(labels):
        sl=prop.slice;s=skeletonize(labels[sl]==prop.label);sk[sl]|=s
        gm,_,_=graph_metrics(s)
        for key in sums:sums[key]+=gm[key]
    return mask,sk,sums
def topology(reference,prediction):
    a,sa,ma=descriptors(mito_labels(reference))
    b,sb,mb=descriptors(mito_labels(prediction))
    # Exact centerline-in-mask clDice; no spatial tolerance or dilation.
    if not a.any() and not b.any():cl=1.
    elif not a.any() or not b.any():cl=0.
    else:
        precision=float((sb&a).sum()/max(1,sb.sum()))
        sensitivity=float((sa&b).sum()/max(1,sa.sum()))
        cl=2*precision*sensitivity/(precision+sensitivity) if precision+sensitivity else 0.
    return {"cldice":cl,
            "absolute_skeleton_length_error_px":abs(ma["skeleton_length_px"]-mb["skeleton_length_px"]),
            "absolute_branch_count_error":abs(ma["branch_count"]-mb["branch_count"]),
            "absolute_junction_count_error":abs(ma["junction_cluster_count"]-mb["junction_cluster_count"]),
            "absolute_footprint_error_px2":abs(int(a.sum())-int(b.sum()))}

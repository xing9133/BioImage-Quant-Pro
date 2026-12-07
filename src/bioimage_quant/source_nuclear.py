"""Native nuclear-plane source trials. Marker quantification stays in the host."""
from .assay_runner import load_plane
from .cell_assays import _region
from .core import Parameters
from .segmentation import nuclear_foreground,separate,compact
NUCLEAR_ASSAYS=("edu","if","tunel","if_multi")
PLANE_ASSAYS=(*NUCLEAR_ASSAYS,"mitochondria","microglia","neurite","puncta","bodipy")
from .source_histology import HISTO_ASSAYS
SOURCE_ASSAYS=("transwell","colony",*PLANE_ASSAYS,*HISTO_ASSAYS)
SPECIAL_ASSAYS=(*PLANE_ASSAYS,*HISTO_ASSAYS)
def source_contract(assay):
    if assay=="bodipy":
        from .source_neuro import PUNCTA_CONTRACT,MITO_EXAMPLE
        return PUNCTA_CONTRACT+" Specifically segment BODIPY neutral lipid droplet candidates; preserve distinct touching droplet instances and native intensities.",MITO_EXAMPLE
    if assay in ("neurite","puncta"):
        from .source_neuro import NEURITE_CONTRACT,PUNCTA_CONTRACT,MITO_EXAMPLE
        return (NEURITE_CONTRACT if assay=="neurite" else PUNCTA_CONTRACT),MITO_EXAMPLE
    if assay=="microglia":
        from .source_microglia import MICRO_CONTRACT,MICRO_EXAMPLE
        return MICRO_CONTRACT,MICRO_EXAMPLE
    if assay in HISTO_ASSAYS:
        from .source_histology import HISTO_CONTRACT,HISTO_EXAMPLE
        return HISTO_CONTRACT,HISTO_EXAMPLE
    if assay=="mitochondria":
        from .source_mito import MITO_CONTRACT,MITO_EXAMPLE
        return MITO_CONTRACT,MITO_EXAMPLE
    return NUCLEAR_CONTRACT,NUCLEAR_EXAMPLE
NUCLEAR_EXAMPLE="""import numpy as np
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

def segment(rgb, eligible):
    # rgb is the original 2D uint8/uint16 nuclear plane in this assay.
    v = rgb[eligible]
    if not v.size or v.max() == v.min():
        return np.zeros(rgb.shape, np.int32)
    t = threshold_otsu(v)
    return ndi.label((rgb > t) & eligible, structure=np.ones((3,3),bool))[0]
"""
NUCLEAR_CONTRACT="""Implement segment(rgb, eligible). Despite the argument name, rgb is the native 2D uint8 or uint16 DAPI/nuclear plane, NOT RGB. eligible is the aligned boolean ROI. Return a 2D nonnegative integer instance-label image, zero background, each ID connected and within ROI. NumPy, SciPy, scikit-image and OpenCV available. Do not access files, network, group IDs, reference labels or marker channels. Host applies minimum area and computes all measurements on native signal. No host commands. Improve nuclear segmentation only, not marker positivity or intensity formulas."""
def native_plane(case):
    return load_plane(case["image"],case.get("image_channel"))
def nuclear_baseline(image,region,settings):
    p=Parameters(min_area=settings.get("min_area",20),seed_distance=settings.get("seed_distance",8),watershed=settings.get("watershed",True),pixel_size_um=settings.get("pixel_size_um"))
    fg,_=nuclear_foreground(image,region,settings["nuclear_threshold"],settings.get("nuclear_mode","fixed"),settings.get("nuclear_otsu_factor",.8))
    return separate(fg,p)
def nuclear_filter(labels,settings):
    return compact(labels,settings.get("min_area",20))

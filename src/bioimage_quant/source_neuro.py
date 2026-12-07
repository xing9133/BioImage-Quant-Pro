"""Native-plane neurite and puncta source adaptation. Host measurements unchanged."""
import numpy as np
from .source_mito import MITO_EXAMPLE,mito_labels,topology
from .segmentation import compact,separate
from .core import Parameters
from .fluorescence import _threshold

NEURITE_CONTRACT="""Implement segment(rgb, eligible) on native 2D uint8/uint16 MAP2/TUJ1 or other neurite fluorescence. Return nonnegative integer labels within boolean eligible ROI. Host treats foreground as 8-connected fibers and filters minimum area. Preserve weak processes, true gaps and connectivity; avoid merging unrelated processes. Host computes clDice, length, branches, junctions and footprint. No reference masks/files/network, no single-neuron tracing or axon/dendrite inference."""
PUNCTA_CONTRACT="""Implement segment(rgb, eligible) on native 2D uint8/uint16 punctate fluorescence (e.g., PSD95, synaptophysin, C1q, LC3). Return connected integer instance IDs, zero background, distinct IDs for touching puncta. Keep native intensities unchanged. Host applies fixed minimum area and computes count, Dice, object F1, area and native integrated signal errors. No reference masks/files/network. Puncta are signal candidates, not proof of synapses, complement binding, phagocytosis or flux."""
PUNCTA_METRICS=("absolute_puncta_area_error_px2","absolute_puncta_raw_integral_error")

def puncta_baseline(image,region,settings):
    p=Parameters(min_area=settings.get("min_area",5),seed_distance=settings.get("seed_distance",4),watershed=settings.get("watershed",False),pixel_size_um=settings.get("pixel_size_um"))
    from .punctate_adaptive import punctate_foreground
    fg,_=punctate_foreground(image,region,_threshold(settings["threshold"],image),
        settings.get("threshold_mode","fixed"),settings.get("background_window",31),
        settings.get("contrast_floor",5.),settings.get("noise_sigma",3.))
    return separate(fg,p)

def puncta_filter(labels,settings):
    return compact(labels,settings.get("min_area",5))

def puncta_scores(image,reference,prediction):
    a,b=reference>0,prediction>0
    return {"absolute_puncta_area_error_px2":abs(int(a.sum())-int(b.sum())),
            "absolute_puncta_raw_integral_error":abs(float(image[a].sum(dtype=np.float64))-float(image[b].sum(dtype=np.float64)))}

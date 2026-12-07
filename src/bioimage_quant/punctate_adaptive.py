"""ROI-aware native-intensity punctate foreground; no rescaling or AI execution."""
import math
import numpy as np
from scipy import ndimage as ndi

def punctate_foreground(signal, region, raw_floor, mode="fixed",
                        background_window=31, contrast_floor=5., noise_sigma=3.):
    """Fixed legacy mask or white top-hat contrast with a robust noise floor.

    Window is a square in pixels; choose larger than expected structures.
    Excluded pixels cannot contribute to neighborhood extrema or noise estimates.
    The raw floor is always retained, even in adaptive mode.
    """
    if mode not in ("fixed","local_contrast"):
        raise ValueError("Unknown punctate threshold mode")
    if mode=="fixed":
        return (signal>=raw_floor)&region, {"mode":"fixed","raw_floor":float(raw_floor)}
    if type(background_window) is not int or not 3<=background_window<=101 or background_window%2==0:
        raise ValueError("Background window must be odd, 3–101 pixels")
    if not math.isfinite(contrast_floor) or not 0<contrast_floor<=np.iinfo(signal.dtype).max:
        raise ValueError("Contrast floor must be positive native units")
    if not math.isfinite(noise_sigma) or not 0<=noise_sigma<=10:
        raise ValueError("Noise sigma must be in [0,10]")
    x=signal.astype(np.float32)
    eroded=ndi.minimum_filter(np.where(region,x,np.inf),size=background_window,mode="constant",cval=np.inf)
    opened=ndi.maximum_filter(np.where(region,eroded,-np.inf),size=background_window,mode="constant",cval=-np.inf)
    residual=np.zeros_like(x)
    residual[region]=np.maximum(x[region]-opened[region],0)
    vals=residual[region]
    median=float(np.median(vals))
    mad=float(np.median(np.abs(vals-median)))
    t=max(float(contrast_floor),median+float(noise_sigma)*1.4826*mad)
    mask=region&(signal>=raw_floor)&(residual>=t)
    return mask, {"mode":"local_contrast","raw_floor":float(raw_floor),
                  "background_window_px":background_window,"contrast_floor_raw":float(contrast_floor),
                  "noise_sigma":float(noise_sigma),"residual_median_raw":median,
                  "residual_mad_raw":mad,"effective_contrast_raw":t,
                  "background_estimator":"ROI-masked square morphological opening"}

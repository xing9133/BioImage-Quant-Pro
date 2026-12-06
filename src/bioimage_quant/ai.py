"""Optional local-model adapters; no downloads or silent algorithm fallback."""
from pathlib import Path
from importlib.metadata import version
import hashlib
import numpy as np
from .segmentation import compact

def sha(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()

def cellpose_segment(image, weights, device="cpu", flow_threshold=.4, cellprob_threshold=0., min_area=15, diameter=None):
    path=Path(weights).resolve()
    if not path.is_file():raise ValueError("Supply an existing trusted local Cellpose weights file; no automatic download")
    if device not in ("cpu","cuda"):raise ValueError("Device must be cpu or cuda")
    if image.ndim!=3 or image.shape[-1]!=3 or image.dtype!=np.uint8:raise ValueError("Cellpose adapter expects RGB uint8 YXC")
    if image.shape[0]*image.shape[1]>16000000:raise ValueError("AI pixel budget exceeded")
    if not np.isfinite(flow_threshold) or not np.isfinite(cellprob_threshold) or type(min_area) is not int or min_area<1 or (diameter is not None and (not np.isfinite(diameter) or diameter<=0)):raise ValueError("Invalid AI parameters")
    import torch
    from cellpose import models
    if device=="cuda" and not torch.cuda.is_available():raise RuntimeError("CUDA unavailable; explicitly choose CPU")
    model=models.CellposeModel(gpu=device=="cuda",device=torch.device(device),pretrained_model=str(path),use_bfloat16=False)
    if model.device.type!=device:raise RuntimeError("Device mismatch")
    result=model.eval(image,channel_axis=-1,batch_size=1,flow_threshold=flow_threshold,cellprob_threshold=cellprob_threshold,diameter=diameter,normalize=True,min_size=min_area,do_3D=False)
    labels=compact(np.asarray(result[0]),min_area)
    if labels.shape!=image.shape[:2]:raise ValueError("Unexpected Cellpose output shape")
    return labels,{"engine":"cellpose","version":version("cellpose"),"torch":version("torch"),"device":device,"weights_sha256":sha(path),"flow_threshold":flow_threshold,"cellprob_threshold":cellprob_threshold,"diameter":diameter,"min_area":min_area,"normalize":True,"batch_size":1}

def stardist_segment(image, model_dir, prob_threshold=.5, nms_threshold=.4, min_area=10, tiles=1):
    path=Path(model_dir).resolve()
    if not path.is_dir() or not (path/"config.json").is_file() or not (path/"weights_best.h5").is_file():
        raise ValueError("Supply an existing trusted local StarDist model directory with config.json and weights_best.h5")
    if image.ndim!=2 or image.dtype not in (np.uint8,np.uint16):raise ValueError("StarDist requires explicit single-channel 8/16-bit YX")
    if image.size>16000000:raise ValueError("AI pixel budget exceeded")
    if not 0<=prob_threshold<=1 or not 0<=nms_threshold<=1 or type(min_area) is not int or min_area<1 or type(tiles) is not int or not 1<=tiles<=16:raise ValueError("Invalid AI parameters")
    # CPU-only adapter. Reject if TF already initialized with active GPU.
    import tensorflow as tf
    try:tf.config.set_visible_devices([],"GPU")
    except RuntimeError as exc:raise RuntimeError("Launch StarDist in a fresh CPU-only process") from exc
    if tf.config.get_visible_devices("GPU"):raise RuntimeError("GPU still visible")
    from stardist.models import StarDist2D
    lo,hi=np.percentile(image,(1,99.8))
    if hi<=lo:raise ValueError("No usable intensity range for StarDist")
    data=np.clip((image.astype(np.float32)-lo)/(hi-lo),0,1)
    with tf.device("/CPU:0"):
        model=StarDist2D(None,name=path.name,basedir=str(path.parent))
        # Explicitly reload the hashed file to avoid library-selected fallback weights.
        model.load_weights("weights_best.h5")
        labels,_=model.predict_instances(data,axes="YX",prob_thresh=prob_threshold,nms_thresh=nms_threshold,n_tiles=(tiles,tiles))
    labels=compact(np.asarray(labels),min_area)
    if labels.shape!=image.shape:raise ValueError("Unexpected StarDist output shape")
    hashes={n:sha(path/n) for n in ("config.json","weights_best.h5","thresholds.json") if (path/n).is_file()}
    return labels,{"engine":"stardist","version":version("stardist"),"tensorflow":version("tensorflow"),"device":"cpu","model_files":hashes,"prob_threshold":prob_threshold,"nms_threshold":nms_threshold,"min_area":min_area,"tiles":tiles,"normalization_percentiles":[1,99.8],"normalization_values":[float(lo),float(hi)]}

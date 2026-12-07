"""Fixed tissue denominator; candidate positive mask only. Independent tissue audit."""
import io
from pathlib import Path
import numpy as np
import tifffile
from .histology import ihc
from .tissue_extra import stain
from .source_mito import mito_labels
from .workspace import digest

HISTO_ASSAYS=("ihc","masson","sirius_red")
HISTO_METRICS=("tissue_dice","absolute_tissue_area_error_px2","absolute_positive_area_error_px2","absolute_positive_fraction_error_pp")
IOD_METRICS=("absolute_dab_iod_error_od_px2",)
HISTO_CONTRACT="""Implement segment(rgb, eligible). rgb is original RGB uint8 brightfield image. eligible is host-fixed tissue mask, not whole field. Return nonnegative integer labels, zero background, positive stain only inside eligible. Host canonicalizes connected foreground and applies fixed area filter. Do not alter tissue denominator, reference white, stain vectors, intensity formulas, or access reference masks/files/network. For IHC select DAB candidate area; for Masson select specified collagen stain color; for brightfield Sirius Red select red collagen candidates. No claims of clinical score, collagen type or absolute antigen concentration."""
HISTO_EXAMPLE="""import numpy as np
from scipy import ndimage as ndi

def segment(rgb, eligible):
    # Illustrative brown/red stain candidate; review and adapt for your protocol.
    a = rgb.astype(np.float32)
    mask = (a[...,0] - a[...,2] > 35) & eligible
    return ndi.label(mask, structure=np.ones((3,3),bool))[0]
"""
def histo_run(assay,rgb,settings,roi=None,exclude=None,corrected_labels=None):
    cfg={k:v for k,v in settings.items() if k not in ("roi","exclude","source_plugin")}
    if assay!="ihc" and cfg.get("watershed",False):raise ValueError("Area stain source mode requires watershed off")
    return ihc(rgb,roi=roi,exclude=exclude,corrected_labels=corrected_labels,**cfg) if assay=="ihc" else stain(rgb,assay,roi=roi,exclude=exclude,corrected_labels=corrected_labels,**cfg)
def histo_filter(assay,labels,settings):
    return mito_labels(labels,1 if assay=="ihc" else settings.get("min_area",5))
def reference_tissue(ent,reference,analysis):
    raw=Path(ent["tissue_mask"]).read_bytes()
    if digest(raw)!=ent["tissue_mask_sha256"]:raise ValueError("Tissue reference changed")
    a=tifffile.imread(io.BytesIO(raw))
    if a.shape!=analysis.shape or a.dtype.kind not in "iub" or np.any(a<0):raise ValueError("Invalid tissue reference")
    tissue=a>0
    if not tissue.any() or np.any(tissue&~analysis) or np.any((reference>0)&~tissue):raise ValueError("Reference tissue must be nonempty, within analysis ROI and contain all reference positives")
    return tissue
def histo_scores(assay,reference,prediction,ref_tissue,base):
    t=base.extra["roi"];r=reference>0;p=prediction>0
    na,nb=int(t.sum()),int(ref_tissue.sum())
    out={"tissue_dice":2*int((t&ref_tissue).sum())/(na+nb),
         "absolute_tissue_area_error_px2":abs(na-nb),
         "absolute_positive_area_error_px2":abs(int(p.sum())-int(r.sum())),
         "absolute_positive_fraction_error_pp":abs(100*int(p.sum())/na-100*int(r.sum())/nb)}
    if assay=="ihc":
        d=base.extra["dab_od"]
        out["absolute_dab_iod_error_od_px2"]=abs(float(d[p].sum(dtype=np.float64))-float(d[r].sum(dtype=np.float64)))
    return out
def histo_keys(assay):
    return HISTO_METRICS+(IOD_METRICS if assay=="ihc" else ())

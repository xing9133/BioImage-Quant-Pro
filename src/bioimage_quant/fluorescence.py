"""Native-intensity 2D fluorescence quantification; no display normalization."""
import math
import numpy as np
from .cell_assays import _plane,_region,_metrics,checked_labels,AssayOutput
from .core import Parameters
from .segmentation import separate,nuclear_foreground

def _background(value,arr):
    if not math.isfinite(value) or not 0<=value<=np.iinfo(arr.dtype).max:raise ValueError("Background must be in native raw units")
    return float(value)

def _threshold(value,arr):
    if not math.isfinite(value) or not 0<value<=np.iinfo(arr.dtype).max:raise ValueError("Threshold must be in native raw units")
    return float(value)

def intensity(arr,mask,background=0.):
    arr=_plane(arr);bg=_background(background,arr)
    if mask.shape!=arr.shape or mask.dtype!=bool:raise ValueError("Invalid intensity mask")
    values=arr[mask].astype(np.float64);n=values.size
    total=float(values.sum())
    return {"area_px2":int(n),"mfi_raw":total/n if n else None,"intden_raw":total,
            "ctcf":total-n*bg,"mfi_background_corrected":total/n-bg if n else None,
            "saturated_fraction":float(np.mean(values==np.iinfo(arr.dtype).max)) if n else None}

def immunofluorescence(dapi,signal,nuclear_threshold,positive_threshold,positive_fraction=.5,background=0.,min_area=20,seed_distance=8,watershed=True,roi=None,exclude=None,pixel_size_um=None,corrected_labels=None,nuclear_mode="fixed",nuclear_otsu_factor=.8):
    dapi,signal=_plane(dapi),_plane(signal)
    if dapi.shape!=signal.shape:raise ValueError("Aligned same-shape channels required")
    pt=_threshold(positive_threshold,signal);bg=_background(background,signal)
    if not 0<positive_fraction<=1:raise ValueError("Positive fraction in (0,1]")
    p=Parameters(min_area=min_area,seed_distance=seed_distance,watershed=watershed,pixel_size_um=pixel_size_um)
    region,roi=_region(dapi.shape,roi,exclude)
    fg,nuc_info=nuclear_foreground(dapi,region,nuclear_threshold,nuclear_mode,nuclear_otsu_factor)
    labels=separate(fg,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    n=int(labels.max());positive=np.zeros(n+1,bool)
    count=np.bincount(labels.ravel(),minlength=n+1)
    sums=np.bincount(labels.ravel(),weights=signal.ravel(),minlength=n+1)
    hits=np.bincount(labels.ravel(),weights=(signal>=pt).ravel(),minlength=n+1)
    for row in objects:
        i=row["label"];fraction=float(hits[i]/count[i]);positive[i]=fraction>=positive_fraction
        total=float(sums[i]);area=int(count[i])
        row.update({"mfi_raw":total/area,"intden_raw":total,"ctcf":total-area*bg,"mfi_background_corrected":total/area-bg,"positive_fraction":fraction,"positive":bool(positive[i])})
    pos=int(positive.sum());pm=(signal>=pt)&region
    m.update({"nuclear_count":n,"positive_nuclear_count":pos,"positive_nuclear_percent":100*pos/n if n else None,
              "signal_positive_area_px2":int(pm.sum()),"signal_positive_area_percent":100*pm.sum()/region.sum()})
    m.update({"field_"+k:v for k,v in intensity(signal,region,bg).items()})
    m.update({"nuclear_"+k:v for k,v in intensity(signal,labels>0,bg).items()})
    return AssayOutput(labels,objects,m,{**nuc_info,"signal_threshold_raw":pt,"positive_fraction":positive_fraction,"background_raw":bg,"parameters":p.__dict__,"roi":list(roi),"signal_dtype":str(signal.dtype)},["Nuclear-positive objects are not equivalent to whole-cell positivity for extranuclear markers.","Use identical acquisition settings, registration and negative controls. Saturation invalidates intensity comparisons. Background correction is not clipped."],{"roi":region,"positive_labels":np.where(positive[labels],labels,0).astype(np.int32)})

def colocalization(a,b,threshold_a,threshold_b,background_a=0.,background_b=0.,roi=None,exclude=None,cell_labels=None):
    a,b=_plane(a),_plane(b)
    if a.shape!=b.shape:raise ValueError("Aligned same-shape channels required")
    ta,tb=_threshold(threshold_a,a),_threshold(threshold_b,b)
    ba,bb=_background(background_a,a),_background(background_b,b)
    region,roi=_region(a.shape,roi,exclude)
    x=a[region].astype(float)-ba;y=b[region].astype(float)-bb
    pearson=float(np.corrcoef(x,y)[0,1]) if x.size>1 and np.ptp(x)>0 and np.ptp(y)>0 else None
    # Thresholded Manders: signal above own threshold contributes to denominator;
    # numerator additionally requires the other channel above its threshold.
    pa=(a>=ta)&region;pb=(b>=tb)&region;over=pa&pb
    ax=np.maximum(a.astype(float)-ba,0);by=np.maximum(b.astype(float)-bb,0)
    da=float(ax[pa].sum());db=float(by[pb].sum())
    m={"pearson_r":pearson,"manders_tM1":float(ax[over].sum()/da) if da else None,"manders_tM2":float(by[over].sum()/db) if db else None,
       "roi_area_px2":int(region.sum()),"channel_a_positive_px2":int(pa.sum()),"channel_b_positive_px2":int(pb.sum()),"overlap_px2":int(over.sum()),"overlap_percent_roi":100*over.sum()/region.sum()}
    m.update({"a_"+k:v for k,v in intensity(a,region,ba).items()})
    m.update({"b_"+k:v for k,v in intensity(b,region,bb).items()})
    result=AssayOutput(over.astype(np.int32),[],m,{"threshold_a_raw":ta,"threshold_b_raw":tb,"background_a_raw":ba,"background_b_raw":bb,"roi":list(roi)},["2D pixel overlap does not establish molecular interaction or intracellular uptake. Pearson over full ROI, thresholded Manders after nonnegative background subtraction. Undefined coefficients are blank."],{"roi":region,"channel_a_mask":pa,"channel_b_mask":pb})
    if cell_labels is not None:
        from .cell_marker_quant import marker_rows
        cells,rows,summary=marker_rows(a,b,pa,pb,region,cell_labels,ba,bb)
        result.extra.update(cell_labels=cells,per_cell=rows)
        result.metrics.update(summary)
        result.effective["cell_label_source"]="explicit aligned supplied instance labels"
        result.warnings.append("Cell profiles are supplied by user; boundary-touching profiles excluded from complete-profile means. Signal within a 2D profile does not establish intracellular localization.")
    return result

def nuclear_cytoplasmic(signal,nuclei,cell_labels,background=0.,roi=None,exclude=None):
    signal=_plane(signal);bg=_background(background,signal)
    region,roi=_region(signal.shape,roi,exclude)
    # Explicit registered whole-cell and nuclear label masks, matching IDs required.
    for arr in (nuclei,cell_labels):
        if arr.shape!=signal.shape or arr.dtype.kind not in "iu" or np.any(arr<0) or np.any((arr>0)&~region):raise ValueError("Invalid compartment labels")
    ids=np.unique(cell_labels[cell_labels>0]);nids=np.unique(nuclei[nuclei>0])
    if not np.array_equal(ids,nids) or np.any((nuclei>0)&(nuclei!=cell_labels)):raise ValueError("Each nucleus must belong to a whole-cell label of the same ID")
    rows=[];cyto=np.where(nuclei==0,cell_labels,0)
    for i in ids:
        n=intensity(signal,nuclei==i,bg);c=intensity(signal,cyto==i,bg)
        nm,cm=n["mfi_background_corrected"],c["mfi_background_corrected"]
        ratio=nm/cm if nm is not None and cm is not None and nm>=0 and cm>0 else None
        rows.append({"label":int(i),"nuclear_area_px2":n["area_px2"],"cytoplasmic_area_px2":c["area_px2"],"nuclear_mfi_corrected":nm,"cytoplasmic_mfi_corrected":cm,"nuclear_ctcf":n["ctcf"],"cytoplasmic_ctcf":c["ctcf"],"nc_ratio":ratio})
    valid=[r["nc_ratio"] for r in rows if r["nc_ratio"] is not None]
    return AssayOutput(nuclei.astype(np.int32),rows,{"cell_count":len(rows),"valid_nc_ratio_count":len(valid),"mean_nc_ratio":float(np.mean(valid)) if valid else None},{"background_raw":bg,"roi":list(roi),"compartment_source":"explicit aligned same-ID labels"},["No inferred cytoplasm from nuclear dilation. Requires independently validated whole-cell and nuclear masks; nonpositive cytoplasmic MFI gives undefined ratio."],{"roi":region,"cytoplasmic_labels":cyto.astype(np.int32),"whole_cell_labels":cell_labels.astype(np.int32)})


def multichannel_if(dapi,channels,marker_settings,nuclear_threshold,min_area=20,seed_distance=8,watershed=True,roi=None,exclude=None,pixel_size_um=None,corrected_labels=None,nuclear_mode="fixed",nuclear_otsu_factor=.8):
    """Shared nuclear labels for 1–8 aligned markers, with explicit per-marker thresholds."""
    import re
    from itertools import combinations
    dapi=_plane(dapi)
    if not 1<=len(channels)<=8 or set(channels)!=set(marker_settings):
        raise ValueError("Specify 1–8 matching channels and marker settings")
    if any(not re.fullmatch(r"[A-Za-z][A-Za-z0-9_]{0,31}",k) for k in channels):
        raise ValueError("Marker names must be ASCII identifiers")
    p=Parameters(min_area=min_area,seed_distance=seed_distance,watershed=watershed,pixel_size_um=pixel_size_um)
    region,roi=_region(dapi.shape,roi,exclude)
    fg,nuc_info=nuclear_foreground(dapi,region,nuclear_threshold,nuclear_mode,nuclear_otsu_factor)
    labels=separate(fg,p)
    if corrected_labels is not None:labels=checked_labels(corrected_labels,region)
    objects,m=_metrics(labels,region,p)
    n=int(labels.max());counts=np.bincount(labels.ravel(),minlength=n+1)
    m["nuclear_count"]=n;positive={};effective={}
    for name in sorted(channels):
        signal=_plane(channels[name])
        if signal.shape!=dapi.shape:raise ValueError("All marker channels must share nuclear image shape")
        settings=marker_settings[name]
        if set(settings)-{"threshold","background","positive_fraction"}:raise ValueError("Unknown marker setting")
        t=_threshold(settings["threshold"],signal)
        bg=_background(settings.get("background",0),signal)
        frac=settings.get("positive_fraction",.5)
        if not 0<frac<=1:raise ValueError("Positive fraction in (0,1]")
        sums=np.bincount(labels.ravel(),weights=signal.ravel(),minlength=n+1)
        hits=np.bincount(labels.ravel(),weights=(signal>=t).ravel(),minlength=n+1)
        pos=np.zeros(n+1,bool)
        for row in objects:
            i=row["label"];count=int(counts[i]);total=float(sums[i]);f=float(hits[i]/count)
            pos[i]=f>=frac
            row.update({name+"_mfi_raw":total/count,name+"_intden_raw":total,name+"_ctcf":total-count*bg,name+"_positive_fraction":f,name+"_positive":bool(pos[i])})
        positive[name]=pos
        m.update({name+"_positive_nuclear_count":int(pos.sum()),name+"_positive_nuclear_percent":100*int(pos.sum())/n if n else None})
        m.update({name+"_field_"+k:v for k,v in intensity(signal,region,bg).items()})
        effective[name]={"threshold_raw":t,"background_raw":bg,"positive_fraction":frac,"dtype":str(signal.dtype)}
    for a,b in combinations(sorted(positive),2):
        count=int((positive[a]&positive[b]).sum())
        prefix=f"pair_{len(a)}_{a}_{b}"
        m[prefix+"_double_positive_count"]=count
        m[prefix+"_double_positive_percent"]=100*count/n if n else None
    return AssayOutput(labels,objects,m,{"markers":effective,**nuc_info,"parameters":p.__dict__,"roi":list(roi)},["Shared nuclear masks only; extranuclear and whole-cell marker positivity require whole-cell masks.","Pairwise nuclear co-positivity is not pixel colocalization or molecular interaction.","No automatic registration or background estimation. Verify acquisition and controls."],{"roi":region})


def whole_cell_candidates(dapi,cell_marker,nuclear_threshold,cell_threshold,min_area=20,seed_distance=8,roi=None,exclude=None):
    """Marker-constrained seeded watershed; no fixed nuclear dilation."""
    from scipy import ndimage as ndi
    from skimage.segmentation import watershed
    dapi,cell_marker=_plane(dapi),_plane(cell_marker)
    if dapi.shape!=cell_marker.shape:raise ValueError("Aligned nuclear and cell-marker images required")
    region,roi=_region(dapi.shape,roi,exclude)
    nt=_threshold(nuclear_threshold,dapi);ct=_threshold(cell_threshold,cell_marker)
    nuclei=separate((dapi>=nt)&region,Parameters(min_area=min_area,seed_distance=seed_distance,watershed=True))
    fg=((cell_marker>=ct)|(nuclei>0))&region
    distance=ndi.distance_transform_edt(np.pad(fg,1))[1:-1,1:-1]
    cells=watershed(-distance,nuclei,mask=fg,connectivity=1).astype(np.int32)
    # Preserve matching IDs. Unseeded foreground remains unassigned.
    return nuclei,cells,{"nuclear_threshold_raw":nt,"cell_threshold_raw":ct,"min_area":min_area,"seed_distance":seed_distance,"roi":list(roi),"unassigned_marker_pixels":int(((cell_marker>=ct)&region&(cells==0)).sum())}

def nc_auto(signal,dapi,cell_marker,nuclear_threshold,cell_threshold,background=0.,min_area=20,seed_distance=8,roi=None,exclude=None):
    nuclei,cells,info=whole_cell_candidates(dapi,cell_marker,nuclear_threshold,cell_threshold,min_area,seed_distance,roi,exclude)
    r=nuclear_cytoplasmic(signal,nuclei,cells,background,roi,exclude)
    r.effective.update(info)
    r.effective["compartment_source"]="marker-constrained seeded watershed candidates"
    r.warnings=["Candidate cell boundaries require a suitable contiguous cell-body marker and visual validation. Thin processes, disconnected and multinucleated cells may fail; do not use for membrane-only rings without validation."]+r.warnings[1:]
    return r

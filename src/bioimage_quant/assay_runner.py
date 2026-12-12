"""Versioned local assay jobs, per-case bundles and replicate-aware Excel."""
import argparse,csv,json,io
from pathlib import Path
from dataclasses import asdict
from statistics import mean
from importlib.metadata import version
import numpy as np
from PIL import Image
import tifffile
from openpyxl import Workbook
from . import __version__
from .core import Parameters
from .cell_assays import stained,scratch,closure,edu
from .fluorescence import immunofluorescence,colocalization,nuclear_cytoplasmic,multichannel_if,nc_auto
from .histology import ihc,ihc_hscore,oil_red_o
from .lipid import lipid_fluorescence
from .organelle import organelles,ratio_image,probe_intensity
from .tissue_extra import stain,ttc,ttc_volume
from .tandem import tandem
from .cell_status import live_dead
from .neuro_extra import puncta_pair,neurite
from .microglia import morphology
from .golgi import golgi
from .neuro_spatial import plaques,spatial_amyloid
from .workspace import digest,write_json,now
from .reporting import _table
from .segmentation import boundaries

def _color_component_index(a,channel):
    if a.ndim!=3 or a.shape[-1] not in (3,4):
        raise ValueError("Require an RGB/RGBA image with three color components")
    if channel is None:
        if np.array_equal(a[...,0],a[...,1]) and np.array_equal(a[...,1],a[...,2]):
            active=np.array([0])
        else:
            active=np.flatnonzero(np.any(a[...,:3]!=0,axis=(0,1)))
        if len(active)!=1:
            raise ValueError("Cannot infer one RGB/RGBA component; select R, G, or B for this analysis channel")
        channel=int(active[0])
    if type(channel) is not int or not 0<=channel<3:
        raise ValueError("RGB component index must be 0 (red), 1 (green), or 2 (blue); alpha is not an analysis channel")
    return channel


def _color_plane(a,channel):
    return a[...,_color_component_index(a,channel)].copy()


def load_plane(path,channel=None):
    raw=Path(path).read_bytes()
    if Path(path).suffix.lower() in (".tif",".tiff"):
        with tifffile.TiffFile(io.BytesIO(raw)) as f:
            if len(f.series)!=1:raise ValueError("Require single TIFF series")
            series=f.series[0]
            if series.axes=="YX" and channel is None:a=series.asarray()
            elif series.axes=="CYX" and type(channel) is int and 0<=channel<series.shape[0]:
                # Decode only the selected plane for simple page-per-channel TIFF.
                # Other storage layouts retain tifffile's original series reader.
                if len(series.pages)==series.shape[0] and series.pages[channel] is not None and series.pages[channel].axes=="YX" and tuple(series.pages[channel].shape)==tuple(series.shape[1:]) and series.pages[channel].dtype==series.dtype and getattr(series,"transform",None) is None:
                    a=series.pages[channel].asarray()
                else:a=series.asarray()[channel].copy()
            elif series.axes=="YXS":
                a=_color_plane(series.asarray(),channel)
            else:raise ValueError("Require a YX plane, a CYX TIFF with a selected channel, or an RGB/RGBA image with a selected color component; no Z/T projection")
    else:
        with Image.open(io.BytesIO(raw)) as im:
            if getattr(im,"n_frames",1)!=1:raise ValueError("Require a single image plane")
            if im.mode=="L" and channel is None:a=np.array(im)
            elif im.mode in ("RGB","RGBA"):a=_color_plane(np.array(im),channel)
            else:raise ValueError("Require grayscale or RGB/RGBA image input")
    return a,digest(raw)

def load_rgb_local(path):
    raw=Path(path).read_bytes()
    with Image.open(io.BytesIO(raw)) as im:
        if im.mode not in ("RGB","RGBA") or getattr(im,"n_frames",1)!=1:raise ValueError("Require single RGB/RGBA image")
        a=np.array(im)
        if im.mode=="RGBA":
            if np.any(a[...,3]!=255):raise ValueError("Transparent RGB images are not supported for color analysis")
            a=a[...,:3]
        return a,digest(raw)

def native(value):
    if isinstance(value,np.generic):return value.item()
    if isinstance(value,dict):return {k:native(v) for k,v in value.items()}
    if isinstance(value,(list,tuple)):return [native(v) for v in value]
    return value

def table_csv(path,rows):
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with path.open("x",encoding="utf-8",newline="") as f:
        if keys:
            writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(rows)
        else:f.write("no_objects\n")

def visualize(image,labels,positive=None):
    if image.ndim==2:
        # Display only; native intensities retained in measurement.
        from .display_cache import stretch_uint
        a=stretch_uint(image)
        rgb=np.repeat(a[...,None],3,axis=-1)
    else:rgb=image.copy()
    rgb[boundaries(labels)]=[0,255,0]
    if positive is not None:rgb[boundaries(positive)]=[255,110,0]
    return rgb

def methods(assay,effective):
    descriptions={"puncta_pair":"Two-channel candidate puncta, maximum-cardinality one-to-one centroid proximity pairing.","neurite":"Thresholded 2D fiber candidate skeleton and graph branch measurements.","live_dead":"Live/dead reporter classification in independent supplied cell masks; ambiguous classes retained.","tunel":"Nuclear TUNEL positivity using recorded nuclear and signal thresholds.","masson":"HSV collagen candidate area relative to OD tissue mask.","sirius_red":"Brightfield red collagen candidate area relative to OD tissue mask.","nissl":"Nissl color candidate objects and tissue-normalized density.","sa_beta_gal":"Blue stain candidate area, not a positive-cell rate.","ttc":"Pale TTC candidate area in explicit hemisphere labels, indirect edema correction.","tandem":"Red-anchored reporter puncta classified by overlap with thresholded green candidates.","probe_intensity":"Native signal intensity over identical valid ROI or supplied cell mask; optional positive area threshold independent of MFI.","mitochondria":"Native mitochondrial signal threshold, connected structures, skeleton graph and shape descriptors.","puncta":"Native punctate signal segmentation, candidate area and intensity, optional cell assignment.","ratio_image":"Ratio of background-corrected native channel sums in identical ROI or supplied cell masks, with saturation checks.","golgi":"Dark foreground candidate segmentation, 2D skeleton and explicit soma-centered Sholl.","microglia":"IBA1 foreground and soma-seeded watershed candidates; calibrated pixel-graph skeleton, branch topology, Sholl and finite-scale box descriptors.","abeta":"Thresholded Aβ plaque candidates, area, size and native fluorescence.","amyloid_spatial":"Registered Aβ/IBA1/CD68 positive masks, 2D overlap and nearest-plaque disjoint distance shells.","ihc":"Two-stain nonnegative H/DAB optical-density unmixing and tissue-normalized DAB positive area, integrated and average OD.","ihc_hscore":"Mean DAB OD in supplied cell masks classified into four intensity grades; H-score weighted 0–300.","oil_red_o":"Red HSV and red-excess thresholds in the analysis ROI.","bodipy":"Native fluorescence threshold and candidate droplet measurement, optional cell-label assignment.","filipin":"Native fluorescence intensity and positive area, optional cell-mask measurements.","nc_auto":"Marker-constrained nuclear-seeded watershed candidate cell masks and nuclear/cytoplasmic intensity ratio.","if_multi":"Shared nuclear masks with native-intensity per-marker fluorescence and pairwise nuclear co-positivity.","if":"Nuclear segmentation and native-intensity fluorescence measurements, fixed positive threshold and background correction.","coloc":"Full-ROI Pearson correlation and thresholded Manders fractions on aligned channels.","nc":"Nuclear and cytoplasmic mean intensity from explicit matched compartment masks.","transwell":"Crystal-violet foreground segmentation followed by connected-component or marker-controlled watershed labeling; optional area/circularity exclusions.","colony":"Stained colony candidate segmentation and object-area measurement; no automatic verification of colony cell number.","scratch":"Local intensity standard deviation with morphological closing and central-component selection; width is foreground pixel count per eligible scanline.","scratch_pair":"Identical scratch parameters were applied to paired fields; closure was computed as 100 × (A0 − At)/A0.","edu":"DAPI nuclei were segmented using the recorded native-intensity threshold method, and EdU-positive nuclei were classified using the specified fraction of nuclear pixels above the EdU threshold."}
    if assay=="nc_auto":descriptions[assay]="Smoothed nuclear candidates plus marker-supported bounded perinuclear cytoplasm candidates. Ratios are reported only when minimum cytoplasm area and positive intensity checks pass; these masks do not represent observed complete cell boundaries."
    if assay=="transwell" and effective.get("count_method")=="nuclei_log":descriptions[assay]="Purple RGB stain mask for the auxiliary stained-area metric plus green-channel Laplacian-of-Gaussian dark nuclear-center candidates. Counts are estimated nuclei, not complete cell boundaries; inspect the center overlay and validate against manual counts."
    if assay in ("scratch","scratch_pair") and effective.get("mode")=="robust_texture":descriptions[assay]="ROI-masked robust intensity scaling and multiscale local standard deviation plus gradient texture; Otsu-derived threshold and connected candidate selection. Width uses eligible scanlines; candidate requires visual review."
    if assay=="bodipy" and effective.get("segmentation",{}).get("mode")=="local_contrast":descriptions[assay]="Native fluorescence ROI-masked morphological background correction, residual contrast threshold with MAD noise floor and absolute raw floor, followed by candidate droplet segmentation."
    if assay=="tandem" and any(effective.get(k,{}).get("mode")=="local_contrast" for k in ("red_segmentation","green_segmentation")):descriptions[assay]="Independent native channel foreground modes (fixed or ROI-masked residual contrast), red-anchored green overlap classification; ambiguous objects retained."
    if "custom_source" in effective and assay=="tandem":descriptions[assay]="Independently registered red and green instance segmentation in offline Docker, followed by locked host overlap classification and native intensity measurement."
    elif "custom_source" in effective:descriptions[assay]="Registered user-reviewed candidate segmentation in offline Docker; host-side fixed object filters and native marker measurements where applicable. Built-in segmentation labels replaced."
    return f"Images were analyzed locally using BioImage Quant Pro {__version__} (CPU). {descriptions[assay]} Actual settings: {json.dumps(effective,ensure_ascii=False,sort_keys=True)}. Outputs are unreviewed algorithmic estimates; independent validation and visual review are required."

def analyze_case(assay,case,settings,out,correction=None,allow_custom_source=False,*,preview_only=False):
    if preview_only and correction is not None:raise ValueError("Preview cannot write reviewed results")
    from .label_reuse import verify
    reuse=verify(case,assay,settings)
    config=dict(settings);source={}
    plugin=config.pop("source_plugin",None)
    pair_plugins=config.pop("pair_sources",None)
    if pair_plugins is not None and (assay not in ("puncta_pair","tandem") or not allow_custom_source or plugin is not None):raise ValueError("Explicit paired custom-source authorization required")
    from .source_nuclear import SOURCE_ASSAYS,NUCLEAR_ASSAYS
    if plugin is not None and (not allow_custom_source or assay not in SOURCE_ASSAYS):raise ValueError("Custom source requires explicit authorization and supported assay")
    if "candidate_labels" in config:raise ValueError("Candidate labels must come from registered source")
    if 'corrected_labels' in config or 'corrected_green_labels' in config:raise ValueError('Use verified correction workflow or explicit external green label file')
    overrides={} if correction is None else correction['labels']
    def read(key,rgb=False):
        path=case[key];channel=case.get(key+"_channel")
        if rgb and channel is not None:raise ValueError("RGB input cannot select channel")
        a,h=load_rgb_local(path) if rgb else load_plane(path,channel)
        source[key]={"path":str(Path(path).resolve()),"sha256":h,"shape":list(a.shape),"dtype":str(a.dtype)}
        if channel is not None:source[key]["channel"]=channel
        if not rgb and Path(path).suffix.lower() in (".tif",".tiff"):
            with tifffile.TiffFile(path) as f:
                series=f.series[0] if len(f.series)==1 else None
                if series is not None and series.axes=="YXS":
                    source[key]["channel"]=int(_color_component_index(series.asarray(),channel))
                    source[key]["channel_layout"]="RGB/RGBA component"
                    source[key]["channel_selection"]="explicit" if channel is not None else "automatic single-color component"
        return a
    exclude=None
    if case.get("exclude"):
        e=read("exclude");exclude=e>0
    if "exclude" in config:raise ValueError("Use case.exclude path")
    config["exclude"]=exclude
    if "roi" in case:
        config["roi"]=case["roi"]
    if assay in ("transwell","colony"):
        image=read("image",True)
        p=Parameters(**config.pop("parameters",{}))
        if plugin is None:
            result=stained(image,p,assay=assay,corrected_labels=overrides.get('labels'),**config)
        else:
            from .source_registry import for_job
            from .source_studio import docker_predict
            from .cell_assays import _region
            entry=for_job(assay,settings)
            region,_=_region(image.shape[:2],config.get("roi"),exclude)
            predicted=docker_predict(entry["source"],image,region,entry["image_id"])
            result=stained(image,p,assay=assay,candidate_labels=predicted,corrected_labels=overrides.get("labels"),**config)
            result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"]}
            result.extra["custom_source_snapshot"]=entry
            result.warnings.append("Local user-reviewed custom source; independent applicability to this batch not established. Built-in threshold/morphology ignored; fixed object filters applied.")
    elif assay in ("scratch","scratch_pair"):
        image=read("image")
        result=scratch(image,corrected_labels=overrides.get('labels'),**config)
        if assay=="scratch_pair":
            later=read("later")
            other=scratch(later,corrected_labels=overrides.get('later_labels'),**config)
            result.metrics.update(closure(result,other,float(case["elapsed_hours"])))
            result.extra["later_labels"]=other.labels
            result.extra["later_metrics"]=other.metrics
            result.extra["later_adaptive_info"]=other.extra.get("adaptive_info")
            result.extra["later_overlay"]=visualize(later,other.labels)
            result.warnings.extend(other.warnings)
    elif assay in NUCLEAR_ASSAYS and plugin is not None:
        from .source_registry import for_job
        from .source_studio import docker_predict,validate_labels
        from .source_nuclear import nuclear_filter
        from .cell_assays import _region
        image=read("image");entry=for_job(assay,settings)
        region,_=_region(image.shape,config.get("roi"),exclude)
        predicted=nuclear_filter(validate_labels(docker_predict(entry["source"],image,region,entry["image_id"]),region),settings)
        # Candidate replaces nuclear segmentation only. Native marker intensities and thresholds untouched.
        final=overrides.get("labels",predicted)
        if assay=="if_multi":
            marker_settings=config.pop("marker_settings");channels={name:read("marker_"+name) for name in marker_settings}
            result=multichannel_if(image,channels,marker_settings,corrected_labels=final,**config)
        else:
            signal=read("signal");fn=edu if assay=="edu" else immunofluorescence
            result=fn(image,signal,corrected_labels=final,**config)
        result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"nuclear_segmentation_only"}
        result.extra["custom_source_snapshot"]=entry
        result.warnings.append("Custom source validated for nuclear segmentation only; marker positivity and intensity require separate scientific validation.")
    elif assay=="edu":
        image=read("image")
        signal=read("signal")
        result=edu(image,signal,corrected_labels=overrides.get('labels'),**config)
    elif assay in ("if","tunel"):
        image=read("image");signal=read("signal")
        result=immunofluorescence(image,signal,corrected_labels=overrides.get("labels"),**config)
    elif assay=="if_multi":
        image=read("image")
        marker_settings=config.pop("marker_settings")
        channels={name:read("marker_"+name) for name in marker_settings}
        result=multichannel_if(image,channels,marker_settings,corrected_labels=overrides.get("labels"),**config)
    elif assay=="coloc":
        if correction is not None:raise ValueError("Colocalization review requires ROI/threshold recalibration, not label painting")
        image=read("image");signal=read("signal")
        config.pop("pixel_size_um",None) # used by explicit specimen context, not segmentation
        cells=read("cells") if case.get("cells") else None
        result=colocalization(image,signal,cell_labels=cells,**config)
    elif assay in ("ihc","masson","sirius_red") and plugin is not None:
        from .source_registry import for_job
        from .source_studio import docker_predict,validate_labels
        from .source_histology import histo_run,histo_filter
        entry=for_job(assay,settings);image=read("image",True)
        if case.get("cells"):raise ValueError("Custom stain area mode does not accept cell labels")
        base=histo_run(assay,image,settings,config.get("roi"),exclude);tissue=base.extra["roi"]
        pred=histo_filter(assay,validate_labels(docker_predict(entry["source"],image,tissue,entry["image_id"]),tissue),settings)
        result=histo_run(assay,image,settings,config.get("roi"),exclude,overrides.get("labels",pred))
        result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"positive_stain_fixed_tissue"}
        result.extra["custom_source_snapshot"]=entry
        result.warnings.append("Custom positive stain mask only; fixed tissue denominator and native OD calculation unchanged. Inspect tissue mask independently.")
    elif assay in ("ihc","oil_red_o"):
        image=read("image",True)
        fn=ihc if assay=="ihc" else oil_red_o
        result=fn(image,corrected_labels=overrides.get("labels"),**config)
    elif assay=="ihc_hscore":
        if correction is not None:raise ValueError("Edit supplied cell masks in separate job")
        image=read("image",True);cells=read("cells")
        result=ihc_hscore(image,cells,**config)
    elif assay in ("bodipy","filipin"):
        image=read("image");cells=read("cells") if case.get("cells") else None
        if plugin is not None:
            from .source_registry import for_job
            from .source_studio import docker_predict,validate_labels
            from .source_neuro import puncta_filter
            from .cell_assays import _region
            entry=for_job(assay,settings);region,_=_region(image.shape,config.get("roi"),exclude)
            predicted=puncta_filter(validate_labels(docker_predict(entry["source"],image,region,entry["image_id"]),region),settings)
            result=lipid_fluorescence(image,cell_labels=cells,assay=assay,corrected_labels=overrides.get("labels",predicted),**config)
            result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"droplet_instance_segmentation"}
            result.extra["custom_source_snapshot"]=entry
            result.warnings.append("Custom BODIPY segmentation; native signal quantification unchanged. Independent reference validation is limited to droplet masks.")
        else:result=lipid_fluorescence(image,cell_labels=cells,assay=assay,corrected_labels=overrides.get("labels"),**config)
    elif assay in ("mitochondria","puncta"):
        image=read("image");cells=read("cells") if case.get("cells") else None
        if plugin is not None:
            from .source_registry import for_job
            from .source_studio import docker_predict,validate_labels
            from .source_mito import mito_filter
            from .cell_assays import _region
            entry=for_job(assay,settings);region,_=_region(image.shape,config.get("roi"),exclude)
            from .source_neuro import puncta_filter
            raw=validate_labels(docker_predict(entry["source"],image,region,entry["image_id"]),region)
            predicted=mito_filter(raw,settings) if assay=="mitochondria" else puncta_filter(raw,settings)
            result=organelles(image,cell_labels=cells,assay=assay,corrected_labels=overrides.get("labels",predicted),**config)
            result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"mitochondrial_network_segmentation" if assay=="mitochondria" else "puncta_instance_segmentation"}
            result.extra["custom_source_snapshot"]=entry
            result.warnings.append("Custom candidate validated against reference masks only; native signal preserved. No proof of organelle identity, synaptic contact or dynamic flux.")
        else:result=organelles(image,cell_labels=cells,assay=assay,corrected_labels=overrides.get("labels"),**config)
    elif assay in ("masson","sirius_red","nissl","sa_beta_gal"):
        image=read("image",True);cells=read("cells") if case.get("cells") else None
        result=stain(image,assay=assay,corrected_labels=overrides.get("labels"),cell_labels=cells,**config)
    elif assay=="ttc":
        image=read("image",True);hemi=read("hemispheres");result=ttc(image,hemi,corrected_labels=overrides.get("labels"),**config)
    elif assay=="puncta_pair":
        if correction is not None:raise ValueError("Review both channel thresholds or separate masks")
        if set(config)&{"labels_a","labels_b"}:raise ValueError("Supply label paths in case, not inline settings")
        image=read("image");signal=read("signal")
        la=read("labels_a") if case.get("labels_a") else None;lb=read("labels_b") if case.get("labels_b") else None
        if pair_plugins is not None:
            if la is not None or lb is not None:raise ValueError("Choose registered sources or supplied labels, not both")
            from .pair_sources import predict_pair
            from .cell_assays import _region
            region,_=_region(image.shape,config.get("roi"),exclude)
            la,lb,entries=predict_pair(settings,image,signal,region)
        result=puncta_pair(image,signal,labels_a=la,labels_b=lb,**config)
        if pair_plugins is not None:
            result.effective["custom_source"]={ch:{"id":pair_plugins[ch]["id"],"source_sha256":entries[ch]["source_sha256"],"image_id":entries[ch]["image_id"]} for ch in ("a","b")}
            result.extra["custom_source_snapshot"]=entries
            result.warnings.append("Separate registered puncta sources; pair-level validation is separate and required for scientific use.")
    elif assay=="neurite":
        image=read("image")
        if plugin is not None:
            from .source_registry import for_job
            from .source_studio import docker_predict,validate_labels
            from .source_mito import mito_filter
            from .cell_assays import _region
            entry=for_job(assay,settings);region,_=_region(image.shape,config.get("roi"),exclude)
            pred=mito_filter(validate_labels(docker_predict(entry["source"],image,region,entry["image_id"]),region),settings)
            result=neurite(image,corrected_labels=overrides.get("labels",pred),**config)
            result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"neurite_network_segmentation"}
            result.extra["custom_source_snapshot"]=entry
            result.warnings.append("Custom 2D fiber segmentation; not single-neuron tracing or axon/dendrite identity.")
        else:result=neurite(image,corrected_labels=overrides.get("labels"),**config)
    elif assay=="live_dead":
        if correction is not None:raise ValueError("Edit independent cell masks, not reporter class labels")
        image=read("image");dead=read("signal");cells=read("cells")
        result=live_dead(image,dead,cells,**config)
    elif assay=="tandem":
        image=read("image");green=read("signal");cells=read("cells") if case.get("cells") else None
        green_labels=None
        if case.get("green_labels"):
            if Path(case["green_labels"]).resolve() in {Path(case[k]).resolve() for k in ("image","signal")}:
                raise ValueError("Green label file cannot be the raw signal file")
            green_labels=read("green_labels")
        red_labels=None
        if pair_plugins is not None:
            if green_labels is not None:raise ValueError("Registered tandem sources cannot be mixed with external green labels")
            from .pair_sources import predict_pair
            from .cell_assays import _region
            region,_=_region(image.shape,config.get("roi"),exclude)
            red_labels,green_labels,entries=predict_pair(settings,image,green,region,assay="tandem")
        result=tandem(image,green,cell_labels=cells,corrected_labels=overrides.get("labels",red_labels),corrected_green_labels=overrides.get("green_labels",green_labels),**config)
        if pair_plugins is not None:
            result.effective["custom_source"]={ch:{"id":pair_plugins[ch]["id"],"source_sha256":entries[ch]["source_sha256"],"image_id":entries[ch]["image_id"]} for ch in ("a","b")}
            result.extra["custom_source_snapshot"]=entries
            result.warnings.append("Independent registered red and green segmentation sources; joint class accuracy must be validated separately. Native intensity and host overlap rule unchanged.")
        result.effective["green_label_source"]="reviewed correction" if "green_labels" in overrides else "registered channel source" if pair_plugins is not None else "external supplied mask" if green_labels is not None else "algorithm"
        if green_labels is not None and pair_plugins is None:result.warnings.append("External green labels supplied; independent annotation provenance must be verified. This is not a verified GUI correction.")
    elif assay=="probe_intensity":
        if correction is not None:raise ValueError("Edit ROI or supplied cell masks, not derived intensity labels")
        image=read("image");cells=read("cells") if case.get("cells") else None
        result=probe_intensity(image,cell_labels=cells,**config)
    elif assay=="ratio_image":
        if correction is not None:raise ValueError("Edit ROI or supplied cell masks, not derived ratio labels")
        image=read("image");signal=read("signal");cells=read("cells") if case.get("cells") else None
        result=ratio_image(image,signal,cell_labels=cells,**config)
    elif assay=="golgi":
        image=read("image")
        result=golgi(image,corrected_labels=overrides.get("labels"),**config)
    elif assay=="microglia":
        image=read("image");soma=read("soma") if case.get("soma") else None
        if plugin is not None:
            from .source_registry import for_job
            from .source_studio import docker_predict,validate_labels
            from .source_microglia import micro_run
            from .cell_assays import _region
            if soma is not None:raise ValueError("Source mode does not accept external soma seeds")
            entry=for_job(assay,settings);region,_=_region(image.shape,config.get("roi"),exclude)
            pred=validate_labels(docker_predict(entry["source"],image,region,entry["image_id"]),region)
            result=micro_run(image,settings,config.get("roi"),exclude,candidate=pred,corrected=overrides.get("labels"))
            result.effective["custom_source"]={"id":plugin["id"],"name":entry["name"],"source_sha256":entry["source_sha256"],"image_id":entry["image_id"],"status":entry["status"],"scope":"microglia_whole_cell_instances"}
            result.extra["custom_source_snapshot"]=entry
            result.warnings.append("Candidate whole-cell instances; soma estimated by fixed host algorithm. Verify process ownership and 2D truncation. No activation-state classification.")
        else:
            if set(config)&{"candidate_labels","reference_soma"}:raise ValueError("Internal microglia inputs forbidden")
            result=morphology(image,soma_labels=soma,corrected_labels=overrides.get("labels"),**config)
    elif assay=="abeta":
        image=read("image")
        result=plaques(image,corrected_labels=overrides.get("labels"),**config)
    elif assay=="amyloid_spatial":
        image=read("image");iba1=read("marker_IBA1");cd68=read("marker_CD68")
        cells=read("cells") if case.get("cells") else None
        result=spatial_amyloid(image,iba1,cd68,cell_labels=cells,corrected_labels=overrides.get("labels"),**config)
    elif assay=="nc_auto":
        if correction is not None:raise ValueError("Review paired compartment masks separately")
        image=read("image");dapi=read("nuclei");marker=read("cell_marker")
        result=nc_auto(image,dapi,marker,**config)
    elif assay=="nc":
        if correction is not None:raise ValueError("Compartment review requires paired mask editing")
        image=read("image");nuclei=read("nuclei");cells=read("cells")
        result=nuclear_cytoplasmic(image,nuclei,cells,**config)
    else:raise ValueError("Unknown assay")
    if any(v.get("channel_layout")=="RGB/RGBA component" for v in source.values()):
        result.warnings.append("R/G/B components were extracted from a rendered RGB/RGBA image. Display scaling, clipping, LUT or gamma may alter fluorescence intensities; use native grayscale or CYX planes for quantitative intensity when available.")
    if correction is not None:
        if source!=correction["sources"]:raise ValueError("Source changed since baseline")
        result.warnings.append("Human-corrected labels override automatic segmentation filters; raw channel measurements recomputed.")
    from .specimen_context import add_context
    add_context(result,case,assay,settings)
    if assay in ("bodipy","filipin","mitochondria","puncta","transwell","colony","microglia","abeta"):
        eligible=result.extra.get("roi")
        if isinstance(eligible,np.ndarray) and eligible.any():
            fraction=float(np.count_nonzero((result.labels>0)&eligible.astype(bool))/np.count_nonzero(eligible))
            flag="empty" if fraction==0 else "near_full" if fraction>=.95 else "inspect_overlay"
            result.effective["segmentation_qc"]={"foreground_fraction":fraction,"flag":flag,"near_full_threshold":.95,"automatic_acceptance":False}
            if flag!="inspect_overlay":result.warnings.append("QC: "+flag+" candidate mask; inspect native bit depth, stain, thresholds, ROI and controls before interpreting. This warning does not establish biological absence or failure.")
    if reuse is not None:
        if source.get("cells",{}).get("sha256")!=reuse["labels_sha256"]:raise ValueError("Reused labels changed during analysis")
        for key,locked in reuse["signals"].items():
            actual=source[key]
            if actual["sha256"]!=locked["sha256"] or actual.get("channel")!=locked["channel"]:raise ValueError("Reused field changed during analysis")
        if verify(case,assay,settings)!=reuse:raise ValueError("Reuse provenance changed during analysis")
        result.effective["cell_reuse"]=reuse
        result.warnings.append("Reviewed IBA1 labels reused with explicit user alignment attestation; no automatic image registration or proof of cellular identity.")
    out.mkdir(exist_ok=False)
    if correction is not None:
        for name,array in correction["originals"].items():tifffile.imwrite(out/(name+"_original.tif"),array)
        write_json(out/"review_log.json",correction["audit"])
    tifffile.imwrite(out/"labels.tif",result.labels)
    Image.fromarray(visualize(image,result.labels,result.extra.get("positive_labels"))).save(out/"overlay.png")
    if assay=="nc_auto":
        compartment_overlay=visualize(image,result.extra["candidate_cells"])
        compartment_overlay[boundaries(result.extra["cytoplasmic_labels"])]=[40,220,255]
        compartment_overlay[boundaries(result.labels)]=[255,210,40]
        Image.fromarray(compartment_overlay).save(out/"compartment_overlay.png")
    if assay=="transwell" and isinstance(result.extra.get("stained_mask"),np.ndarray):
        stain_mask=result.extra["stained_mask"].astype(bool)
        tifffile.imwrite(out/"purple_stain_mask.tif",stain_mask.astype(np.uint8))
        stain_overlay=image.copy()
        if stain_mask.any():
            stain_overlay[stain_mask]=np.rint(stain_overlay[stain_mask].astype(np.float32)*.55+np.array([255,190,0],np.float32)*.45).astype(np.uint8)
        stain_overlay[result.labels>0]=[0,255,0]
        Image.fromarray(stain_overlay).save(out/"stained_area_overlay.png")
    if assay in ("golgi","mitochondria","neurite"):
        overlay=visualize(image,result.labels)
        overlay[result.extra["skeleton_labels"]>0]=[70,215,255]
        Image.fromarray(overlay).save(out/"skeleton_overlay.png")
    if assay=="microglia":
        overlay=visualize(image,result.labels)
        overlay[result.extra["soma_labels"]>0]=[240,165,70]
        overlay[result.extra["skeleton_labels"]>0]=[70,215,255]
        Image.fromarray(overlay).save(out/"soma_skeleton_overlay.png")
    if assay=="coloc":
        from .channel_display import composite
        merge=composite([image,signal],colors=[(0,1,0),(1,0,0)])
        Image.fromarray(merge).save(out/"marker_merge_overlay.png")
        if "cell_labels" in result.extra:
            cell_merge=merge.copy();cell_merge[boundaries(result.extra["cell_labels"])]=[255,255,255]
            Image.fromarray(cell_merge).save(out/"cell_marker_overlay.png")
        result.effective["merge_display"]="A/main green; B/signal red; display only"
    if assay=="puncta_pair":
        from .channel_display import composite
        from PIL import ImageDraw
        merge=Image.fromarray(composite([image,signal],colors=[(1,0,0),(0,1,0)]));draw=ImageDraw.Draw(merge)
        for pair in result.extra["pairs"]:draw.line((pair["a_x"],pair["a_y"],pair["b_x"],pair["b_y"]),fill=(80,220,255),width=1)
        merge.save(out/"marker_merge_overlay.png")
    if assay=="live_dead":
        from .channel_display import composite
        overlay=composite([image,dead],colors=[(0,1,0),(1,0,0)])
        cm=result.extra["class_mask"];edge=boundaries(result.labels)
        for k,color in ((1,[70,230,80]),(2,[255,80,80]),(3,[255,230,60]),(4,[180,180,180])):overlay[edge&(cm==k)]=color
        Image.fromarray(overlay).save(out/"marker_merge_overlay.png")
    if assay=="tandem":
        from .channel_display import composite
        overlay=composite([image,green],colors=[(1,0,0),(0,1,0)])
        cm=result.extra["class_mask"];edge=boundaries(result.labels)
        for k,color in ((1,[255,80,80]),(2,[255,230,60]),(3,[90,200,255])):overlay[edge&(cm==k)]=color
        Image.fromarray(overlay).save(out/"marker_merge_overlay.png")
    if assay=="amyloid_spatial":
        from .channel_display import composite
        overlay=composite([image,iba1,cd68],colors=[(1,0,0),(0,1,0),(0,0,1)])
        overlay[boundaries(result.labels)]=[255,255,255]
        Image.fromarray(overlay).save(out/"marker_merge_overlay.png")
    if not preview_only:table_csv(out/"objects.csv",result.objects)
    else:
        from .object_inspector import preview_rows,MAX_TABLE
        rows=preview_rows(assay,result)
        if rows is not None:
            try:raw=json.dumps(native(rows),ensure_ascii=False,allow_nan=False,separators=(",",":")).encode("utf-8")
            except (ValueError,TypeError):raw=None
            if raw is not None and len(raw)<=MAX_TABLE:(out/"preview_objects.json").write_bytes(raw)
            else:result.warnings.append("Object inspection index unavailable or exceeds preview budget; inspect formal table or select smaller ROI.")
    for k,v in result.extra.items():
        if preview_only and k not in ("roi","class_mask","channel_a_mask","channel_b_mask","green_labels","iba1_mask","cd68_mask","triple_overlap_mask","soma_labels","skeleton_labels","cell_labels","later_labels","candidate_cells","cytoplasmic_labels","nuclear_foreground","marker_support"):continue
        if isinstance(v,np.ndarray):
            if k.endswith("overlay"):Image.fromarray(v).save(out/(k+".png"))
            else:tifffile.imwrite(out/(k+".tif"),v.astype(np.uint8) if v.dtype==bool else v)
        elif k in ("per_cell","branches","sholl","sholl_curve","box_metrics","plaque_rings","pairs","channel_b_objects"):table_csv(out/(k+".csv"),v)
        else:write_json(out/(k+".json"),native(v))
    adaptive=assay in ("bodipy","tandem") and any(result.effective.get(k,{}).get("mode")=="local_contrast" for k in ("segmentation","red_segmentation","green_segmentation"))
    report={"schema":1,"assay":assay,"algorithm":("custom-source-"+plugin["id"] if plugin is not None else "paired-custom-source-v1" if pair_plugins is not None else assay+"-local-contrast-v1" if adaptive else assay+"-cpu-v1"),"software_version":__version__,"utc":now(),"reviewed":correction is not None,"group":case["group"],"replicate":case["replicate"],"field":case["field"],"sources":source,"effective":native(result.effective),"metrics":native(result.metrics),"warnings":result.warnings,"dependencies":{x:version(x) for x in ("numpy","scipy","scikit-image","opencv-python-headless","tifffile")},"outputs":{p.name:digest(p.read_bytes()) for p in out.iterdir()}}
    if assay=="nc_auto":report["algorithm"]="nc-auto-marker-supported-shell-v2"
    if preview_only:
        report["preview_only"]=True
        write_json(out/"manifest.json",report)
        return report
    method=methods(assay,result.effective)
    if correction is not None:
        report["baseline_manifest_sha256"]=correction["baseline_sha256"]
        method=method.replace("Outputs are unreviewed algorithmic estimates; independent validation and visual review are required.","Labels were visually reviewed and manually corrected as needed; quantitative measurements were recomputed from final labels. Independent accuracy validation is still required.")
    (out/"methods.txt").write_text(method,encoding="utf-8")
    report["outputs"]["methods.txt"]=digest((out/"methods.txt").read_bytes())
    write_json(out/"manifest.json",report)
    return report

def run_job(config,output,progress=None,review_root=None,allow_custom_source=False,*,preview_only=False,cancelled=None):
    if config.get("schema")!=1:raise ValueError("Unsupported job schema")
    assay=config["assay"];settings=config["settings"];cases=config["cases"]
    if assay not in ("transwell","colony","scratch","scratch_pair","edu","if","coloc","nc","if_multi","ihc","ihc_hscore","oil_red_o","bodipy","filipin","nc_auto","microglia","abeta","amyloid_spatial","golgi","mitochondria","puncta","ratio_image","probe_intensity","masson","sirius_red","nissl","sa_beta_gal","ttc","tandem","live_dead","tunel","puncta_pair","neurite") or not cases:raise ValueError("Unknown assay or empty job")
    if preview_only and (len(cases)!=1 or review_root is not None):raise ValueError("Preview requires a single unreviewed field")
    locked_sources={}
    if config.get("parameter_lock") is not None:
        from .batch_calibration import preflight
        preflight(config)
        locked_sources={r["index"]:r["sources"] for r in config["parameter_lock"]["fields"]}
    if settings.get("source_plugin") is not None:
        if not allow_custom_source:raise ValueError("Explicit custom-source authorization required")
        from .source_registry import for_job
        for_job(assay,settings)
    if settings.get("pair_sources") is not None:
        if assay not in ("puncta_pair","tandem") or settings.get("source_plugin") is not None or not allow_custom_source:raise ValueError("Explicit paired custom-source authorization required")
        from .pair_sources import resolve_sources
        resolve_sources(settings,assay)
    from .specimen_context import validate_contexts
    contexts=validate_contexts(cases,assay)
    keys=set();reps={};paths=set()
    for c in cases:
        for k in ("group","replicate","field","image"):
            if not isinstance(c.get(k),str) or not c[k].strip():raise ValueError(f"Missing {k}")
        k=(c["replicate"],c["field"]);p=str(Path(c["image"]).resolve())
        if k in keys or p in paths or (c["replicate"] in reps and reps[c["replicate"]]!=c["group"]):raise ValueError("Duplicate field/path or inconsistent group")
        keys.add(k);paths.add(p);reps[c["replicate"]]=c["group"]
    if review_root is not None:
        from .assay_review import load_correction
        review_root=Path(review_root)
        if json.loads((review_root/'job.json').read_text(encoding='utf-8'))!=config:raise ValueError('Review job mismatch')
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    write_json(out/"job.json",config)
    records=[];failures=[];cancelled_fields=0
    for i,c in enumerate(cases,1):
        if cancelled is not None and cancelled():
            remaining=cases[i-1:];cancelled_fields=len(remaining)
            failures.extend({**{k:x[k] for k in ("group","replicate","field")},"error":"Cancelled before field started"} for x in remaining)
            break
        folder=out/f"case_{i:05d}"
        try:
            correction=load_correction(review_root/f'case_{i:05d}',assay,c,settings) if review_root is not None else None
            record=analyze_case(assay,c,settings,folder,correction,allow_custom_source=allow_custom_source,preview_only=preview_only)
            if i-1 in locked_sources and {k:v["sha256"] for k,v in record["sources"].items()}!=locked_sources[i-1]:
                import shutil
                shutil.rmtree(folder,ignore_errors=True)
                raise ValueError("Calibration source changed during analysis")
            records.append(record)
        except Exception as exc:failures.append({"group":c["group"],"replicate":c["replicate"],"field":c["field"],"error":f"{type(exc).__name__}: {exc}"})
        if progress:progress(i,len(cases))
    if preview_only:
        write_json(out/"preview_log.json",{"schema":1,"preview_only":True,"successful":len(records),"failures":failures})
        return records,failures
    numeric=sorted({k for r in records for k,v in r["metrics"].items() if type(v) in (int,float) or v is None})
    wb=Workbook();ws=wb.active;ws.title="Fields"
    _table(ws,["group","replicate","field","reviewed"]+numeric,[[r[k] for k in ("group","replicate","field","reviewed")]+[r["metrics"].get(k) for k in numeric] for r in records])
    rows=[]
    for rep,g in sorted(reps.items()):
        expected=sum(c["replicate"]==rep for c in cases);subset=[r for r in records if r["replicate"]==rep]
        complete=len(subset)==expected
        vals=[mean(r["metrics"][k] for r in subset) if complete and all(type(r["metrics"].get(k)) in (int,float) for r in subset) else None for k in numeric]
        rows.append([g,rep,expected,len(subset),complete]+vals)
    _table(wb.create_sheet("Replicates"),["group","replicate","expected","success","complete"]+["field_mean_"+k for k in numeric],rows)
    if any(c["specimen_type"]!="unspecified" or len(c)>1 for c in contexts):
        _table(wb.create_sheet("Specimen_context"),["group","replicate","field","specimen_type","anatomical_region","section_id","marker_a_name","marker_b_name"],[[c[k] for k in ("group","replicate","field")]+[ctx.get(k) for k in ("specimen_type","anatomical_region","section_id","marker_a_name","marker_b_name")] for c,ctx in zip(cases,contexts)])
    if assay=="ttc":
        volume_rows=[]
        for rep,g in sorted(reps.items()):
            expected=sum(c["replicate"]==rep for c in cases);subset=[r for r in records if r["replicate"]==rep]
            volume_rows.append([g,rep,expected,len(subset),*ttc_volume(subset,expected,settings.get("section_interval_mm"))])
        _table(wb.create_sheet("TTC_Volumes"),["group","replicate","planned_sections","successful_sections","ipsilateral_mm3","contralateral_mm3","direct_infarct_mm3","indirect_infarct_mm3","indirect_infarct_percent","swelling_percent"],volume_rows)
    if assay=="microglia":
        from .neuro_reporting import sholl_sheets
        sholl_sheets(wb,out,records,cases,settings)
    if assay=="amyloid_spatial":
        from .neuro_reporting import ring_sheets
        ring_sheets(wb,out,records,cases,settings)
    _table(wb.create_sheet("Failures"),["group","replicate","field","error"],[[f[k] for k in ("group","replicate","field","error")] for f in failures])
    _table(wb.create_sheet("Notes"),["item","value"],[["status","Human-reviewed estimates; not validated." if review_root is not None else "Unreviewed research estimates; not validated."],["replicates","Independent biological repeats only; field means not pooled rates."],["missing","Incomplete repeats have blank means."],["methods","Actual parameters and source hashes in each case manifest."]])
    with (out/"results.xlsx").open("xb") as f:wb.save(f)
    write_json(out/"batch_log.json",{"schema":1,"assay":assay,"expected":len(cases),"successful":len(records),"failures":failures,"cancelled_fields":cancelled_fields,"status":"cancelled_partial" if cancelled_fields else "incomplete" if failures else "completed","reviewed":review_root is not None and not failures,"utc":now()})
    return records,failures

def main():
    p=argparse.ArgumentParser();p.add_argument("job");p.add_argument("--output",required=True);p.add_argument("--review-root");p.add_argument("--allow-custom-source",action="store_true")
    a=p.parse_args();config=json.loads(Path(a.job).read_text(encoding="utf-8"))
    records,failures=run_job(config,a.output,review_root=a.review_root,allow_custom_source=a.allow_custom_source)
    print(json.dumps({"successful":len(records),"failed":len(failures)},indent=2))
    if failures:raise SystemExit(2)
if __name__=="__main__":main()

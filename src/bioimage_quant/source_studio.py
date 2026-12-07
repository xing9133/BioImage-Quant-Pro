"""Candidate source lifecycle. Never import or execute candidate Python on the host."""
import ast,io,json,math,re,struct,subprocess,tempfile,threading,uuid
from pathlib import Path
from statistics import mean
from copy import deepcopy
import numpy as np
import tifffile
from skimage.measure import label,regionprops
from .adaptive import read_split,evaluate_recipe,fingerprint
from .assay_runner import load_rgb_local,load_plane
from .cell_assays import _region
from .core import Parameters
from .segmentation import compact
from .error_analysis import diagnose,save_diagnostics
from .workspace import digest,write_json
from . import __version__

MAX_SOURCE=24000
MAX_PIXELS=4_000_000
MAX_FIELDS=30
IMAGE_ID=re.compile(r"sha256:[0-9a-f]{64}")
CONTRACT="""Implement a single Python function segment(rgb, eligible).
rgb: uint8 H,W,3 RGB; eligible: bool H,W. Return H,W integer instance labels,
zero background, positive distinct connected object IDs, no foreground outside eligible.
NumPy, SciPy, scikit-image, OpenCV available. No file/network access, subprocess,
training, reference masks, group IDs, or metric calculations. Return labels only.
Host applies fixed size/shape filters and computes independent reference metrics.
Candidate source is reviewed and tested inside an offline restricted container.
Do not modify the application or include commands to run on the host."""

EXAMPLE="""import numpy as np
from scipy import ndimage as ndi

def segment(rgb, eligible):
    a = rgb.astype(np.float32) / 255
    score = np.minimum(a[...,0], a[...,2]) - a[...,1]
    return ndi.label((score >= .15) & eligible, structure=np.ones((3,3),bool))[0]
"""

def inspect_source(source):
    if not isinstance(source,str) or not source.strip() or len(source.encode("utf-8"))>MAX_SOURCE:raise ValueError("Source exceeds limit or is empty")
    tree=ast.parse(source)
    funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="segment"]
    if len(funcs)!=1 or [x.arg for x in funcs[0].args.args]!=["rgb","eligible"] or funcs[0].args.vararg or funcs[0].args.kwarg or funcs[0].args.kwonlyargs or funcs[0].args.posonlyargs or funcs[0].args.defaults or funcs[0].decorator_list:raise ValueError("Required plain segment(rgb, eligible) function")
    # Syntax/contract only; AST inspection is NOT a security sandbox.
    return {"source_sha256":digest(source.encode("utf-8")),"bytes":len(source.encode("utf-8")),"status":"syntax_checked_not_trusted"}

def create_workspace(folder,source=EXAMPLE,reason="",assay="transwell"):
    from .source_nuclear import SPECIAL_ASSAYS,source_contract,SOURCE_ASSAYS
    if assay not in SOURCE_ASSAYS:raise ValueError("Unsupported source assay")
    info=inspect_source(source)
    if not isinstance(reason,str) or len(reason)>2000:raise ValueError("Reason too long")
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    (folder/"candidate.py").write_bytes(source.encode("utf-8"))
    (folder/"CONTRACT.txt").write_text(source_contract(assay)[0] if assay in SPECIAL_ASSAYS else CONTRACT,encoding="utf-8")
    write_json(folder/"candidate.json",{**info,"reason":reason,"software_version":__version__})
    return info

def source_from(folder):
    folder=Path(folder);raw=(folder/"candidate.py").read_bytes()
    source=raw.decode("utf-8");info=inspect_source(source)
    if json.loads((folder/"candidate.json").read_text(encoding="utf-8"))["source_sha256"]!=info["source_sha256"]:raise ValueError("Candidate changed: import as a new workspace")
    return source

def validate_labels(labels,eligible):
    a=np.asarray(labels);valid=np.asarray(eligible)
    if a.shape!=valid.shape or a.dtype.kind not in "iu" or np.any(a<0) or a.max(initial=0)>2147483647 or np.any((a>0)&~valid):raise ValueError("Invalid candidate labels or foreground outside eligible region")
    ids=np.unique(a[a>0])
    connected=label(a,background=0,connectivity=2)
    if int(connected.max())!=len(ids):raise ValueError("Disconnected objects share an instance ID")
    return compact(connected)

def docker_predict(source,rgb,eligible,image_id,timeout=45):
    inspect_source(source)
    if not isinstance(image_id,str) or not IMAGE_ID.fullmatch(image_id):raise ValueError("Require locally built immutable Docker image ID sha256:...")
    if rgb.ndim==3 and rgb.shape[2]==3 and rgb.dtype==np.uint8:mode=1
    elif rgb.ndim==2 and rgb.dtype in (np.dtype("uint8"),np.dtype("uint16")):mode=2 if rgb.dtype==np.uint8 else 3
    else:raise ValueError("Require native uint8 RGB or uint8/uint16 nuclear plane")
    if eligible.shape!=rgb.shape[:2] or eligible.dtype!=bool or not 0<eligible.size<=MAX_PIXELS:raise ValueError("Invalid input or exceeds 4M pixel budget")
    if not 1<=timeout<=120:raise ValueError("Invalid timeout")
    h,w=eligible.shape;expected=h*w*4
    data=struct.pack("<IIII",0x42495132,h,w,mode)+(rgb.astype("<u2",copy=False) if mode==3 else rgb).tobytes()+eligible.astype(np.uint8).tobytes()
    name="bioimage-candidate-"+uuid.uuid4().hex
    with tempfile.TemporaryDirectory(prefix="bioimage-source-") as tmp:
        path=Path(tmp)/"candidate.py";path.write_bytes(source.encode("utf-8"));path.chmod(0o644)
        args=["docker","run","--rm","--name",name,"--pull","never","--network","none","--read-only","--cap-drop","ALL","--security-opt","no-new-privileges","--pids-limit","64","--memory","768m","--memory-swap","768m","--cpus","2","--user","65534:65534","--tmpfs","/tmp:rw,noexec,nosuid,nodev,size=64m","--log-driver","none","--mount",f"type=bind,source={path.resolve()},target=/candidate.py,readonly","-i",image_id]
        proc=subprocess.Popen(args,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL)
        chunks=[];size=[0];overflow=threading.Event()
        def send():
            try:proc.stdin.write(data);proc.stdin.close()
            except (BrokenPipeError,OSError):pass
        def receive():
            try:
                while True:
                    part=proc.stdout.read(65536)
                    if not part:break
                    size[0]+=len(part)
                    if size[0]>expected:
                        overflow.set();proc.kill();break
                    chunks.append(part)
            except OSError:pass
        reader=threading.Thread(target=receive,daemon=True);writer=threading.Thread(target=send,daemon=True)
        reader.start();writer.start()
        try:
            try:rc=proc.wait(timeout=timeout)
            except subprocess.TimeoutExpired:raise ValueError("Candidate exceeded time budget") from None
            reader.join(2);writer.join(2)
            if overflow.is_set() or reader.is_alive() or rc!=0 or size[0]!=expected:raise ValueError("Candidate failed or returned invalid output length")
            a=np.frombuffer(b"".join(chunks),dtype="<i4").reshape(h,w)
            return validate_labels(a,eligible)
        finally:
            if proc.poll() is None:proc.kill();proc.wait()
            # Kill named container even if Docker client was interrupted.
            try:subprocess.run(["docker","rm","-f",name],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,timeout=10,check=False)
            except (OSError,subprocess.TimeoutExpired):pass
            proc.stdout.close()
            if not proc.stdin.closed:proc.stdin.close()

def fixed_filters(labels,settings):
    p=Parameters(**settings.get("parameters",{}));drop=[]
    for q in regionprops(labels):
        c=min(1.,4*math.pi*q.area/q.perimeter**2) if q.perimeter>0 else None
        if q.area<p.min_area or (settings.get("max_area") is not None and q.area>settings["max_area"]) or (settings.get("min_circularity") is not None and (c is None or c<settings["min_circularity"])) or (settings.get("max_circularity") is not None and (c is None or c>settings["max_circularity"])):drop.append(q.label)
    return compact(np.where(np.isin(labels,drop),0,labels))

def score_source(job,entries,source,image_id,predict=docker_predict,artifacts=None):
    rows=[]
    if artifacts is not None:artifacts=Path(artifacts);artifacts.mkdir(exist_ok=False)
    for index,ent in enumerate(entries,1):
        c=ent["case"]
        from .source_nuclear import PLANE_ASSAYS,native_plane,nuclear_filter
        nuclear=job["assay"] in PLANE_ASSAYS
        mito=job["assay"] in ("mitochondria","neurite")
        puncta=job["assay"] in ("puncta","bodipy")
        micro=job["assay"]=="microglia"
        from .source_histology import HISTO_ASSAYS,histo_run,histo_filter,reference_tissue,histo_scores,histo_keys
        histo=job["assay"] in HISTO_ASSAYS
        rgb,sha=native_plane(c) if nuclear else load_rgb_local(c["image"])
        if sha!=ent["image_sha256"]:raise ValueError("Source changed")
        if c.get("exclude"):
            exclude,eh=load_plane(c["exclude"],c.get("exclude_channel"))
            if eh!=ent["exclude_sha256"]:raise ValueError("Exclusion changed")
            exclude=exclude>0
        else:exclude=None
        valid,_=_region(rgb.shape[:2],c.get("roi",job["settings"].get("roi")),exclude)
        if valid.size>MAX_PIXELS:raise ValueError("Candidate pixel budget exceeded")
        raw=Path(ent["mask"]).read_bytes()
        if digest(raw)!=ent["mask_sha256"]:raise ValueError("Reference changed")
        ref=tifffile.imread(io.BytesIO(raw))
        if ref.shape!=valid.shape or np.any((ref>0)&~valid):raise ValueError("Reference outside eligible ROI")
        if histo:
            base=histo_run(job["assay"],rgb,job["settings"],c.get("roi",job["settings"].get("roi")),exclude)
            tissue_ref=reference_tissue(ent,ref,valid);valid=base.extra["roi"]
            ref=histo_filter(job["assay"],ref,{"min_area":1})
        # No reference image or experiment metadata is passed into the worker.
        pred=validate_labels(predict(source,rgb,valid,image_id),valid)
        if micro:
            from .source_microglia import micro_run,micro_reference,micro_scores
            roi=c.get("roi",job["settings"].get("roi"))
            ref_result=micro_reference(rgb,job["settings"],roi,exclude,ref,ent)
            pred_result=micro_run(rgb,job["settings"],roi,exclude,candidate=pred)
            ref,pred=ref_result.labels,pred_result.labels
        elif histo:pred=histo_filter(job["assay"],pred,job["settings"])
        elif mito:
            from .source_mito import mito_filter,mito_labels,topology
            pred=mito_filter(pred,job["settings"]);ref=mito_labels(ref)
        elif puncta:
            from .source_neuro import puncta_filter,puncta_scores
            pred=puncta_filter(pred,job["settings"]);ref=validate_labels(ref,valid)
        else:pred=nuclear_filter(pred,job["settings"]) if nuclear else fixed_filters(pred,job["settings"])
        if artifacts is not None:
            folder=artifacts/f"field_{index:03d}"
            m=save_diagnostics(folder,ref,pred)
            tifffile.imwrite(folder/"candidate_labels.tif",pred.astype(np.int32))
            from PIL import Image
            from .assay_runner import visualize
            Image.fromarray(visualize(rgb,pred)).save(folder/"candidate_overlay.png")
            write_json(folder/"source.json",{"image_sha256":sha,"reference_sha256":ent["mask_sha256"],"source_sha256":digest(source.encode("utf-8")),"image_id":image_id,"partition_directory":artifacts.name,"input_kind":"nuclear" if nuclear else "rgb","image_channel":c.get("image_channel")})
        else:m,_,_=diagnose(ref,pred)
        if mito:
            m.update(topology(ref,pred))
            if artifacts is not None:write_json(folder/"network_metrics.json",{k:v for k,v in m.items() if k=="cldice" or k.startswith("absolute_")})
        if puncta:m.update(puncta_scores(rgb,ref,pred))
        if micro:
            m.update(micro_scores(ref_result,pred_result))
            if artifacts is not None:
                from .source_microglia import MICRO_METRICS
                write_json(folder/"microglia_metrics.json",{k:m[k] for k in MICRO_METRICS})
                tifffile.imwrite(folder/"candidate_soma.tif",pred_result.extra["soma_labels"])
                tifffile.imwrite(folder/"candidate_skeleton.tif",pred_result.extra["skeleton_labels"])
        if histo:
            m.update(histo_scores(job["assay"],ref,pred,tissue_ref,base))
            if artifacts is not None:
                tifffile.imwrite(folder/"fixed_tissue.tif",valid.astype(np.uint8))
                write_json(folder/"stain_metrics.json",{k:m[k] for k in histo_keys(job["assay"])})
        rows.append({"replicate":c["replicate"],"field":c["field"],**m})
    units={}
    for r in rows:units.setdefault(r["replicate"],[]).append(r)
    keys=("dice","object_f1","absolute_count_error")
    if job["assay"] in ("mitochondria","neurite"):
        from .source_mito import TOPOLOGY_METRICS
        keys+=TOPOLOGY_METRICS
    if job["assay"] in ("puncta","bodipy"):
        from .source_neuro import PUNCTA_METRICS
        keys+=PUNCTA_METRICS
    if job["assay"] in HISTO_ASSAYS:keys+=histo_keys(job["assay"])
    if job["assay"]=="microglia":
        from .source_microglia import MICRO_METRICS
        keys+=MICRO_METRICS
    return {"metrics":{k:mean(mean(r[k] for r in rr) for rr in units.values()) for k in keys},"fields":rows,"independent_repeats":len(units)}

def studio_fingerprint():
    root=Path(__file__).parent
    return {"baseline":fingerprint(),"studio":{n:digest((root/n).read_bytes()) for n in ("source_studio.py","source_loop.py","source_advisor.py","source_registry.py","visual_feedback.py","source_nuclear.py","fluorescence.py","source_mito.py","organelle.py","microglia.py","soma_adaptive.py","source_histology.py","histology.py","tissue_extra.py","source_microglia.py","source_neuro.py","neuro_extra.py","pair_sources.py","pair_validation.py","lipid.py","tandem.py","punctate_adaptive.py","tandem_validation.py","channel_validation.py","validation_campaign.py")}}

def calibrate_source(job,reference_csv,workspace,output,image_id,predict=docker_predict):
    if len(job["cases"])>MAX_FIELDS:raise ValueError("Source trial limited to 30 fields")
    if not IMAGE_ID.fullmatch(image_id):raise ValueError("Immutable image ID required")
    source=source_from(workspace);split=read_split(job,reference_csv)
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    baseline=evaluate_recipe(job,split["calibration"],job["settings"].get("parameters",{}))
    candidate=score_source(job,split["calibration"],source,image_id,predict,out/"calibration_diagnostics")
    return lock_candidate(out,job,split,source,image_id,baseline,candidate)

def lock_candidate(out,job,split,source,image_id,baseline,candidate):
    out=Path(out)
    with (out/"candidate.py").open("xb") as fp:fp.write(source.encode("utf-8"))
    lock={"job":deepcopy(job),"split":split,"image_id":image_id,"source_sha256":digest(source.encode("utf-8")),"fingerprint":studio_fingerprint(),"baseline":baseline,"candidate":candidate,"status":"locked_not_tested"}
    write_json(out/"source_lock.json",lock)
    write_json(out/"lock_hash.json",{"sha256":digest((out/"source_lock.json").read_bytes())})
    return lock

def test_source(output,predict=docker_predict):
    out=Path(output);raw=(out/"source_lock.json").read_bytes();lock=json.loads(raw)
    if digest(raw)!=json.loads((out/"lock_hash.json").read_text())["sha256"] or lock["fingerprint"]!=studio_fingerprint():raise ValueError("Source trial lock or runtime changed")
    source=(out/"candidate.py").read_bytes()
    if digest(source)!=lock["source_sha256"]:raise ValueError("Candidate source changed")
    write_json(out/"test_started.json",{"status":"holdout_attempted","lock_sha256":digest(raw)})
    job=lock["job"];entries=lock["split"]["test"]
    b=evaluate_recipe(job,entries,job["settings"].get("parameters",{}))
    c=score_source(job,entries,source.decode("utf-8"),lock["image_id"],predict,out/"holdout_diagnostics")
    r={"baseline":b,"candidate":c,"lock_sha256":digest(raw),"source_sha256":lock["source_sha256"],"image_id":lock["image_id"],"status":"review_required","limitations":"No automatic activation. Holdout marker only prevents accidental repetition in this folder. Docker reduces risk but is not a hardened security guarantee."}
    write_json(out/"source_evaluation.json",r);return r

"""Shared-settings representative-field calibration and portable built-in presets."""
import copy,json,hashlib,math
from pathlib import Path
from .workspace import digest,now,write_json
from . import __version__

def canonical(value):
    return json.dumps(value,sort_keys=True,ensure_ascii=False,separators=(",",":"),allow_nan=False).encode("utf-8")

def job_identity(job):
    return digest(canonical({k:job[k] for k in ("assay","settings","cases")}))

def file_hash(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return h.hexdigest()

def header_shape(path,channel,rgb=False):
    from PIL import Image
    import tifffile
    p=Path(path)
    if not rgb and p.suffix.lower() in (".tif",".tiff"):
        with tifffile.TiffFile(p) as t:
            if len(t.series)!=1:raise ValueError("Require single TIFF series")
            s=t.series[0]
            if s.axes=="YX" and channel is None:return tuple(s.shape)
            if s.axes=="CYX" and type(channel) is int and 0<=channel<s.shape[0]:return tuple(s.shape[1:])
            if s.axes=="YXS" and s.shape[-1] in (3,4) and type(channel) is int and 0<=channel<min(3,s.shape[-1]):
                return tuple(s.shape[:2])
            raise ValueError("Require YX or explicit CYX channel")
    if channel is not None:raise ValueError("Unexpected channel index")
    with Image.open(p) as im:
        if getattr(im,"n_frames",1)!=1 or im.mode!=("RGB" if rgb else "L"):raise ValueError("Unexpected image mode or multiple frames")
        return (im.height,im.width)

def preflight(job):
    from .sample_manager import validate
    from .source_studio import studio_fingerprint
    if job.get("schema")!=1 or not job["cases"]:raise ValueError("Empty or invalid job")
    validate(job["cases"],job["assay"],job["settings"])
    from .sample_manager import columns
    req,opt=columns(job["assay"],job["settings"])
    rgb_assays={"masson","sirius_red","nissl","ttc","sa_beta_gal","transwell","colony","ihc","ihc_hscore","oil_red_o"}
    for c in job["cases"]:
        shape=None
        for key in req+opt:
            if not c.get(key):continue
            try:
                actual=header_shape(c[key],c.get(key+"_channel"),job["assay"] in rgb_assays and key=="image")
                if shape is None:shape=actual
                if actual!=shape:raise ValueError("Channel dimensions differ")
            except Exception as e:raise ValueError(f'{c["field"]} / {key}: {e}') from e
    lock=job.get("parameter_lock")
    if lock is not None:
        if lock.get("schema")!=1 or lock.get("confirmed") is not True or lock.get("job_identity")!=job_identity(job):raise ValueError("参数锁定与当前任务不一致，请重新校准或明确解除锁定")
        if lock.get("runtime")!=studio_fingerprint():raise ValueError("运行环境已改变，请重新校准")
        rows=lock.get("fields",[])
        ids=[r["index"] for r in rows]
        if not 2<=len(ids)<=6 or len(set(ids))!=len(ids) or any(type(i) is not int or not 0<=i<len(job["cases"]) for i in ids):raise ValueError("Invalid calibration field list")
        from .sample_manager import columns
        req,opt=columns(job["assay"],job["settings"])
        for row in rows:
            c=job["cases"][row["index"]]
            expected={k for k in req+opt if c.get(k)}
            if set(row["sources"])!=expected:raise ValueError("Calibration sources incomplete")
            for key,h in row["sources"].items():
                if file_hash(c[key])!=h:raise ValueError("校准图像或掩膜已变化，请重新校准")
    return {"fields":len(job["cases"]),"groups":len({c["group"] for c in job["cases"]}),"replicates":len({c["replicate"] for c in job["cases"]}),"locked":lock is not None}

def calibrate(job,indices,output,progress=None):
    from .assay_runner import run_job
    from .source_studio import studio_fingerprint
    from .sample_manager import columns
    d=copy.deepcopy(job);d.pop("parameter_lock",None)
    preflight(d)
    if any(d["settings"].get(k) is not None for k in ("source_plugin","pair_sources")):raise ValueError("Registered source algorithms require their own validation workflow")
    if not 2<=len(indices)<=6 or len(set(indices))!=len(indices) or any(type(i) is not int or not 0<=i<len(d["cases"]) for i in indices):raise ValueError("Select 2–6 distinct representative fields")
    out=Path(output);out.mkdir(parents=True,exist_ok=False)
    req,opt=columns(d["assay"],d["settings"])
    rows=[]
    for j,i in enumerate(indices):
        c=d["cases"][i];folder=out/f"field_{j+1:02d}"
        row={"index":i,"group":c["group"],"replicate":c["replicate"],"field":c["field"]}
        try:
            sub={"schema":1,"assay":d["assay"],"settings":d["settings"],"cases":[c]}
            rr,ff=run_job(sub,folder,preview_only=True)
            if ff or len(rr)!=1:raise ValueError(str(ff))
            m=rr[0];sources={k:v["sha256"] for k,v in m["sources"].items()}
            if set(sources)!={k for k in req+opt if c.get(k)}:raise ValueError("Unexpected source coverage")
            overlay=folder/"case_00001"/"overlay.png"
            row.update(status="computed",sources=sources,metrics=m["metrics"],warnings=m["warnings"],qc=m["effective"].get("segmentation_qc"),overlay=str(overlay),overlay_sha256=m["outputs"]["overlay.png"])
        except Exception as exc:row.update(status="failed",error=str(exc))
        rows.append(row)
        if progress:progress(j+1,len(indices))
    report={"schema":1,"job_identity":job_identity(d),"runtime":studio_fingerprint(),"created":now(),"fields":rows,"complete":all(r["status"]=="computed" for r in rows),"limitations":"Representative calibration only; no independent accuracy reference, no per-group tuning or automatic acceptance."}
    write_json(out/"calibration.json",report)
    return report

def confirm(job,report):
    from .source_studio import studio_fingerprint
    if not report.get("complete") or report["job_identity"]!=job_identity(job) or report["runtime"]!=studio_fingerprint():raise ValueError("Calibration incomplete or stale")
    for r in report["fields"]:
        if file_hash(r["overlay"])!=r["overlay_sha256"]:raise ValueError("Calibration overlay changed")
    lock={"schema":1,"confirmed":True,"utc":now(),"job_identity":report["job_identity"],"runtime":report["runtime"],"fields":[{k:r[k] for k in ("index","sources","metrics","warnings","qc","overlay_sha256")} for r in report["fields"]]}
    d=copy.deepcopy(job);d["parameter_lock"]=lock;preflight(d)
    return lock

def preset(assay,settings,name):
    from .modern_ui import defaults,ENUMS
    if not isinstance(name,str) or not name.strip() or len(name)>100 or any(ord(x)<32 for x in name):raise ValueError("Invalid preset name")
    template=defaults(assay)
    def check(obj,base,path=()):
        if not isinstance(obj,dict) or not set(obj)<=set(base):raise ValueError("Unknown or nonportable preset settings: "+"/".join(path))
        for k,v in obj.items():
            t=base[k];p=path+(k,)
            if isinstance(t,dict):check(v,t,p)
            elif isinstance(t,bool):
                if type(v) is not bool:raise ValueError("Invalid bool")
            elif isinstance(t,str):
                if k not in ENUMS or v not in ENUMS[k]:raise ValueError("Invalid preset choice: "+k)
            elif isinstance(t,list):
                if not isinstance(v,list) or len(v)!=len(t) or any(type(x) not in (int,float) or not math.isfinite(x) for x in v):raise ValueError("Invalid numeric list")
            elif v is not None or t is not None:
                if type(v) not in (int,float) or not math.isfinite(v) or (type(t) is int and type(v) is not int):raise ValueError("Invalid numeric setting")
    check(settings,template)
    # A preset is complete: defaults fill missing keys, no input paths or ROI.
    def merge(base,override):
        for k,v in override.items():
            if isinstance(v,dict):merge(base[k],v)
            else:base[k]=v
    merge(template,settings)
    if assay in ("transwell","colony"):
        from .core import Parameters
        Parameters(**template["parameters"])
    body={"schema":1,"kind":"assay_parameter_preset","name":name.strip(),"assay":assay,"settings":template,"software_version":__version__,"created":now()}
    return {**body,"sha256":digest(canonical(body))}

def load_preset(path,assay):
    p=Path(path)
    if p.stat().st_size>256*1024:raise ValueError("Preset exceeds size budget")
    data=json.loads(p.read_text(encoding="utf-8"))
    body={k:v for k,v in data.items() if k!="sha256"}
    if data.get("sha256")!=digest(canonical(body)) or data.get("kind")!="assay_parameter_preset" or data.get("schema")!=1 or data.get("assay")!=assay:raise ValueError("Preset integrity or assay mismatch")
    if data.get("software_version")!=__version__:raise ValueError("Preset version differs; recalibrate under current software")
    validated=preset(assay,data["settings"],data["name"])
    return validated["settings"]

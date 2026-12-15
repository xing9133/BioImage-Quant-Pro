"""BioSlide handoff v1 receiver. Independent of BioSlide installation."""
import hashlib
import json
import re
from pathlib import Path

LIMIT=32*1024*1024
def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):
            h.update(block)
    return h.hexdigest()

def load_handoff(folder,engine):
    root=Path(folder).resolve()
    if root.is_file():
        if root.name!="handoff.json":raise ValueError("请选择handoff.json")
        root=root.parent
    with (root/"handoff.json").open("rb") as f:raw=f.read(LIMIT+1)
    if len(raw)>LIMIT:raise ValueError("交接清单过大")
    m=json.loads(raw)
    if m.get("format")!="bioslide-analysis-handoff" or m.get("version")!=1 or m.get("engine")!=engine or m.get("analysis_performed") is not False or m.get("display_adjustment_applied") is not False or m.get("resampling")!="none":
        raise ValueError("交接包目标不匹配，或不是未经调色/重采样的原始交接包")
    mode=m.get("input_mode")
    if mode not in ("native-yx","decoded-rgb8"):raise ValueError("未知输入类型")
    if mode=="native-yx" and str(m.get("pixel_semantics","")).startswith("decoded-rgba"):raise ValueError("解码RGB不能作为原始荧光")
    fields=m["fields"]
    if not isinstance(fields,list) or not 1<=len(fields)<=500:raise ValueError("无效视野数")
    seen=set();ids=set();layout=None;out=[]
    import numpy as np
    import tifffile
    from PIL import Image
    for field in fields:
        uid=field["field_id"];roi=field["roi"]
        if not isinstance(uid,str) or not re.fullmatch(r"[0-9a-f]{32}",uid) or uid in ids or roi.get("uid")!=uid or roi.get("legacy_source") or roi.get("angle")!=0:
            raise ValueError("视野身份无效或不是原始矩形ROI")
        ids.add(uid)
        w,h=roi["width"],roi["height"]
        if type(w) is not int or type(h) is not int or min(w,h)<1 or w*h>(4_000_000 if engine=="adaptive-lab" else 16_000_000):
            raise ValueError("视野超出接收预算")
        files=field["files"];channels={}
        if not isinstance(files,list) or not 1<=len(files)<=64:raise ValueError("无效通道列表")
        for record in files:
            rel=Path(record["path"]);p=(root/rel).resolve()
            if rel.is_absolute() or not p.is_relative_to(root) or p in seen or not p.is_file() or p.stat().st_size!=record["bytes"] or digest(p)!=record["sha256"]:raise ValueError("图像缺失、越界、重复或哈希不一致")
            seen.add(p)
            if mode=="native-yx":
                c=record["channel"]
                if type(c) is not int or c<0 or c in channels or record["axes"]!="YX" or record["dtype"] not in ("uint8","uint16"):raise ValueError("无效原始通道")
                with tifffile.TiffFile(p) as f:
                    if len(f.series)!=1 or f.series[0].axes!="YX" or f.series[0].shape!=(h,w) or np.dtype(f.series[0].dtype).name!=record["dtype"]:raise ValueError("TIFF与交接元数据不一致")
                channels[c]={"path":str(p),"alias":str(record["alias"]),"dtype":record["dtype"]}
            else:
                if len(files)!=1 or record["axes"]!="YXS" or record["dtype"]!="uint8" or record["channels"]!=[0,1,2]:raise ValueError("RGB结构不符")
                with Image.open(p) as im:
                    if im.mode!="RGB" or im.size!=(w,h) or getattr(im,"n_frames",1)!=1:raise ValueError("RGB与交接元数据不一致")
                channels[0]={"path":str(p),"alias":"RGB","dtype":"uint8"}
        signature=[(c,v["alias"],v["dtype"]) for c,v in sorted(channels.items())]
        if layout is not None and layout!=signature:raise ValueError("跨视野通道结构不一致")
        layout=signature
        out.append({"uid":uid,"group":str(field.get("group","")),"label":str(field.get("label","")),"channels":channels})
    return {"root":str(root),"mode":mode,"fields":out,"channels":layout,"pixel_size_xy_um":m.get("pixel_size_xy_um"),"source":m.get("source"),"manifest_sha256":hashlib.sha256(raw).hexdigest()}

def select_planes(data,indices):
    if len(set(indices))!=len(indices) or not indices:raise ValueError("通道选择为空或重复")
    return [[f["channels"][i]["path"] for i in indices] for f in data["fields"]]

NATIVE={"probe_intensity":("image",),"bodipy":("image",),"filipin":("image",),"microglia":("image",),"abeta":("image",),"mitochondria":("image",),"puncta":("image",),"coloc":("image","signal"),"if":("image","signal"),"tunel":("image","signal"),"tandem":("image","signal"),"amyloid_spatial":("image","marker_IBA1","marker_CD68"),"nc_auto":("image","nuclei","cell_marker")}
RGB={"ihc":("image",),"masson":("image",),"sirius_red":("image",),"nissl":("image",),"oil_red_o":("image",),"transwell":("image",),"colony":("image",)}

def make_job(data,assay,indices,groups,replicates,settings):
    roles=(NATIVE if data["mode"]=="native-yx" else RGB).get(assay)
    if roles is None or len(indices)!=len(roles):raise ValueError("实验或通道角色不匹配")
    paths=select_planes(data,indices)
    if len(groups)!=len(paths) or len(replicates)!=len(paths):raise ValueError("需要逐视野确认组别和生物学重复")
    cases=[];known={}
    for f,row,g,r in zip(data["fields"],paths,groups,replicates):
        if not g.strip() or not r.strip() or (r in known and known[r]!=g):raise ValueError("组别或重复ID无效")
        known[r]=g
        cases.append({"group":g,"replicate":r,"field":f["uid"],**dict(zip(roles,row))})
    # Traceability lives in a separate mapping in the job; not analysis inputs.
    return {"schema":1,"assay":assay,"settings":settings,"cases":cases}

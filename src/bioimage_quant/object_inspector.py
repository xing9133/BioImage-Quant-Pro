"""Read-only object inspection for explicitly matched instance layers.
Never infer individual cells from a binary foreground or overlap mask.
"""
import csv,json
from pathlib import Path
import numpy as np
import tifffile
from .workspace import digest

PRIMARY={"transwell","colony","bodipy","filipin","mitochondria","puncta","microglia","abeta","amyloid_spatial","tandem","edu","if","if_multi","tunel"}
MAX_ROWS=50000
MAX_TABLE=32*1024*1024
MAX_LABEL_BYTES=128*1024*1024

def table_spec(assay):
    if assay in PRIMARY:return "labels.tif","objects.csv","label","候选对象"
    if assay=="coloc":return "cell_labels.tif","per_cell.csv","cell_label","用户提供的细胞轮廓"
    return None

def preview_rows(assay,result):
    spec=table_spec(assay)
    if spec is None:return None
    rows=result.extra.get("per_cell",[]) if assay=="coloc" else result.objects
    if len(rows)>MAX_ROWS:return None
    return rows

def load_index(folder):
    folder=Path(folder)
    m=json.loads((folder/"manifest.json").read_text(encoding="utf-8"))
    spec=table_spec(m["assay"])
    if spec is None:raise ValueError("该实验主输出不支持独立对象查询")
    layer,table,id_key,kind=spec
    if m.get("preview_only"):table="preview_objects.json"
    def checked(name,limit):
        p=folder/name
        if name not in m["outputs"] or not p.is_file():raise ValueError("此结果没有可查询的实例明细；请重新预览或使用适用的独立细胞标签")
        if p.stat().st_size>limit:raise ValueError("对象查询超过本地内存预算")
        raw=p.read_bytes()
        if digest(raw)!=m["outputs"][name]:raise ValueError("结果文件哈希不匹配")
        return raw
    import io,hashlib
    for src in m["sources"].values():
        h=hashlib.sha256()
        with Path(src["path"]).open("rb") as f:
            for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
        if h.hexdigest()!=src["sha256"]:raise ValueError("Source image changed since measurement")
    raw=checked(layer,MAX_LABEL_BYTES)
    with tifffile.TiffFile(io.BytesIO(raw)) as t:
        if len(t.series)!=1 or len(t.series[0].shape)!=2 or np.prod(t.series[0].shape)>16000000:raise ValueError("Invalid label plane")
        a=t.series[0].asarray()
    if a.dtype.kind not in "iu" or np.any(a<0):raise ValueError("Invalid label IDs")
    raw=checked(table,MAX_TABLE)
    rows=json.loads(raw) if m.get("preview_only") else list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))
    if len(rows)>MAX_ROWS:raise ValueError("Too many objects; choose a smaller diagnostic ROI")
    indexed={}
    for row in rows:
        i=int(row[id_key])
        if i<=0 or i in indexed:raise ValueError("Invalid or duplicate object identity")
        indexed[i]=row
    return {"labels":a,"rows":indexed,"kind":kind,"layer":layer,"assay":m["assay"],"preview":bool(m.get("preview_only")),"reviewed":bool(m.get("reviewed"))}

def query(index,x,y):
    a=index["labels"]
    if not (0<=x<a.shape[1] and 0<=y<a.shape[0]):return None
    ident=int(a[y,x])
    if not ident:return None
    row=index["rows"].get(ident)
    if row is None:raise ValueError("Instance ID has no matching measured row")
    mask=a==ident
    # Bounding box from row/column reductions avoids allocating coordinates for every pixel.
    ys=np.flatnonzero(mask.any(axis=1));xs=np.flatnonzero(mask.any(axis=0));area=int(mask.sum())
    key="cell_area_px2" if index["assay"]=="coloc" else "area_px2"
    if key in row and float(row[key])!=area:raise ValueError("Measured area and instance mask disagree")
    return {"id":ident,"kind":index["kind"],"layer":index["layer"],"bbox":(int(xs.min()),int(ys.min()),int(xs.max())+1,int(ys.max())+1),"click":(x,y),"row":row}

def image_point(px,py,display_size,source_shape,compare=False):
    """Map display coordinates to native pixels; compare supports right panel only."""
    dw,dh=display_size;h,w=source_shape
    if compare:
        panel=(dw-12)//2
        if not panel+12<=px<dw:return None
        px-=panel+12;dw=panel
    if not 0<=px<dw or not 0<=py<dh:return None
    return min(w-1,int(px*w/dw)),min(h-1,int(py*h/dh))

def display_bbox(bbox,display_size,source_shape,compare=False):
    dw,dh=display_size;h,w=source_shape;offset=0
    if compare:
        dw=(dw-12)//2;offset=dw+12
    x0,y0,x1,y1=bbox
    return offset+x0*dw/w,y0*dh/h,offset+x1*dw/w,y1*dh/h

"""Local visual correction of Stage 3 bundles. Separate baseline and reviewed runs."""
import json
from pathlib import Path
from datetime import datetime
import numpy as np
import tifffile
from PIL import Image,ImageTk
from .workspace import digest,write_json,now
from .cell_assays import checked_labels

def baseline(folder):
    folder=Path(folder)
    record=json.loads((folder/"manifest.json").read_text(encoding="utf-8"))
    if record.get("preview_only"):raise ValueError("Temporary preview cannot be used as formal review baseline")
    if record.get("schema")!=1 or record.get("reviewed") is not False:raise ValueError("Expected automatic Stage 3 bundle")
    for name,h in record["outputs"].items():
        if Path(name).name!=name or digest((folder/name).read_bytes())!=h:raise ValueError("Baseline output hash mismatch")
    for src in record["sources"].values():
        if digest(Path(src["path"]).read_bytes())!=src["sha256"]:raise ValueError("Source hash mismatch")
    return record

def label_hash(a):
    return digest(np.ascontiguousarray(a,dtype="<i4").tobytes())

def review_layers(assay):
    if assay=="scratch_pair":return ["labels","later_labels"]
    if assay=="tandem":return ["labels","green_labels"]
    return ["labels"]

def save_correction(folder,labels,reviewer):
    folder=Path(folder);r=baseline(folder)
    if r["assay"] in ("puncta_pair","live_dead","probe_intensity","ratio_image","coloc","nc","nc_auto","ihc_hscore"):raise ValueError("Review ROI or compartment masks in a separate job; painting derived labels is not supported")
    if not isinstance(reviewer,str) or not reviewer.strip():raise ValueError("Reviewer ID required")
    region=tifffile.imread(folder/"roi.tif")>0
    names=review_layers(r["assay"])
    if set(labels)!=set(names):raise ValueError("Both paired timepoints must be reviewed")
    # Validate every layer before creating the immutable confirmation directory.
    prepared=[]
    for name in names:
        original=tifffile.imread(folder/(name+".tif"))
        final=checked_labels(labels[name],region,binary=r["assay"].startswith("scratch"))
        prepared.append((name,original,final))
    dest=folder/"review";dest.mkdir(exist_ok=False)
    try:
        audit=[]
        for name,original,final in prepared:
            tifffile.imwrite(dest/(name+".tif"),final)
            audit.append({"layer":name,"original_label_sha256":label_hash(original),"final_label_sha256":label_hash(final),"changed_pixels":int(np.count_nonzero(original!=final)),"file_sha256":digest((dest/(name+".tif")).read_bytes())})
        doc={"schema":1,"reviewer":reviewer.strip(),"utc":now(),"confirmed":True,"baseline_sha256":digest((folder/"manifest.json").read_bytes()),"layers":audit}
        write_json(dest/"confirmation.json",doc)
        return doc
    except Exception:
        # Only clean the directory exclusively created by this invocation.
        import shutil
        shutil.rmtree(dest,ignore_errors=True)
        raise

def load_correction(folder,assay,case,settings):
    folder=Path(folder);r=baseline(folder)
    if r["assay"]!=assay or any(r[k]!=case[k] for k in ("group","replicate","field")):raise ValueError("Baseline field mismatch")
    # Job JSON binds settings; original images are hash-checked again during recomputation.
    job=json.loads((folder.parent/"job.json").read_text(encoding="utf-8"))
    if job["assay"]!=assay or job["settings"]!=settings or case not in job["cases"]:raise ValueError("Baseline job mismatch")
    for key,src in r["sources"].items():
        if str(Path(case[key]).resolve())!=src["path"]:raise ValueError("Baseline source path mismatch")
    dest=folder/"review";doc=json.loads((dest/"confirmation.json").read_text(encoding="utf-8"))
    if doc.get("schema")!=1 or doc.get("confirmed") is not True or not doc.get("reviewer") or doc["baseline_sha256"]!=digest((folder/"manifest.json").read_bytes()):raise ValueError("Invalid confirmation")
    expected=set(review_layers(assay))
    if {x["layer"] for x in doc["layers"]}!=expected or len(doc["layers"])!=len(expected):raise ValueError("Missing or duplicate reviewed layer")
    region=tifffile.imread(folder/"roi.tif")>0
    labels={};originals={}
    for x in doc["layers"]:
        name=x["layer"];path=dest/(name+".tif");a=tifffile.imread(path)
        original=tifffile.imread(folder/(name+".tif"))
        if digest(path.read_bytes())!=x["file_sha256"] or label_hash(a)!=x["final_label_sha256"] or label_hash(original)!=x["original_label_sha256"]:raise ValueError("Review label hash mismatch")
        if int(np.count_nonzero(original!=a))!=x["changed_pixels"]:raise ValueError("Review edit count mismatch")
        labels[name]=checked_labels(a,region,binary=assay.startswith("scratch"));originals[name]=original
    return {"labels":labels,"originals":originals,"sources":r["sources"],"audit":doc,"baseline_sha256":doc["baseline_sha256"]}

def open_editor(parent,folder):
    import tkinter as tk
    from tkinter import ttk,messagebox,simpledialog
    from .assay_runner import load_plane,load_rgb_local,visualize
    folder=Path(folder);r=baseline(folder)
    if r["assay"] in ("puncta_pair","live_dead","probe_intensity","ratio_image","coloc","nc","nc_auto","ihc_hscore"):raise ValueError("Review ROI or compartment masks in a separate job")
    region=tifffile.imread(folder/"roi.tif")>0
    names=review_layers(r["assay"])
    labels={n:tifffile.imread(folder/(n+".tif")).astype(np.int32) for n in names}
    from .instance_edit import edit_instance,split_instance,EditHistory
    binary=r["assay"].startswith("scratch") or r["assay"] in ("ihc","masson","sirius_red","ttc")
    history=EditHistory()
    rgb=r["assay"] in ("transwell","colony","ihc","oil_red_o","masson","sirius_red","nissl","ttc","sa_beta_gal")
    def source_image(key):
        src=r["sources"][key]
        return (load_rgb_local(src["path"]) if rgb else load_plane(src["path"],src.get("channel")))[0]
    images={n:source_image("later" if n=="later_labels" else "signal" if n=="green_labels" else "image") for n in names}
    signal=source_image("signal") if r["assay"] in ("edu","if","tunel") else None
    markers={k:source_image(k) for k in r["sources"] if k.startswith("marker_")}
    if (folder/"review").exists():raise ValueError("该基线已有复核记录；为保护既有记录，请重新运行原任务后复核")
    win=tk.Toplevel(parent);win.title("人工复核 | "+r["assay"]);win.geometry("1120x760");win.minsize(800,500);win.transient(parent)
    layer=tk.StringVar(value=names[0]);tool=tk.StringVar(value="erase");radius=tk.IntVar(value=5);chosen=tk.IntVar(value=1);status=tk.StringVar();show_signal=tk.BooleanVar(value=False);marker=tk.StringVar(value="Primary")
    bar=ttk.Frame(win);bar.pack(fill="x")
    if r["assay"]=="tandem":ttk.Label(bar,text="labels=红；green_labels=绿").pack(side="left")
    ttk.Combobox(bar,textvariable=layer,values=names,state="readonly",width=15).pack(side="left")
    modes=[("擦除","erase"),("画笔","paint"),("拾取标签","pick")]
    if not binary:modes.insert(2,("删除对象","delete"))
    for name,val in modes:
        ttk.Radiobutton(bar,text=name,variable=tool,value=val).pack(side="left")
    ttk.Label(bar,text="半径").pack(side="left");ttk.Spinbox(bar,from_=1,to=200,textvariable=radius,width=5).pack(side="left")
    ttk.Label(bar,text="标签ID").pack(side="left");ttk.Entry(bar,textvariable=chosen,width=6).pack(side="left")
    if signal is not None:ttk.Checkbutton(bar,text="对应荧光信号",variable=show_signal,command=lambda:render()).pack(side="left")
    if markers:ttk.Combobox(bar,textvariable=marker,values=["Primary","Merge",*markers],state="readonly",width=16).pack(side="left")
    canvas=tk.Canvas(win,bg="#222");canvas.pack(fill="both",expand=True)
    ttk.Label(win,textvariable=status).pack(fill="x")
    state={"photo":None,"transform":None,"saved":False,"stroke":None,"stroke_original":None,"last":None,"zoom":1.,"pan":[0.,0.],"drag":None,"pending":None,"dirty":False}
    from .viewport import viewport
    display=tk.StringVar(value="叠加")
    def render():
        name=layer.get();a=labels[name];im=signal if show_signal.get() and signal is not None else images[name]
        if marker.get() in markers:im=markers[marker.get()]
        elif marker.get()=="Merge" and markers:
            from .channel_display import composite
            im=composite([images[name],*markers.values()])
        rgb=visualize(im,a if display.get()=="叠加" else np.zeros_like(a))
        if display.get()=="掩膜":rgb=np.repeat(((a>0).astype(np.uint8)*255)[...,None],3,axis=2)
        rgb[~region]=(rgb[~region].astype(float)*.3).astype(np.uint8)
        h,w=a.shape;cw,ch=max(1,canvas.winfo_width()),max(1,canvas.winfo_height())
        view=viewport(w,h,cw,ch,state["zoom"],state["pan"]);state["transform"]=view
        crop=view.crop(cw,ch);canvas.delete("all")
        if crop:
            l,t,r,b=crop;size=(max(1,round((r-l)*view.scale)),max(1,round((b-t)*view.scale)))
            state["photo"]=ImageTk.PhotoImage(Image.fromarray(rgb).resize(size,Image.Resampling.NEAREST,box=crop))
            canvas.create_image(view.x+l*view.scale,view.y+t*view.scale,image=state["photo"],anchor="nw")
        pending=state["pending"]
        if pending and pending["layer"]==name and pending["tool"]==tool.get():
            px,py=pending["point"];canvas.create_oval(view.x+px*view.scale-5,view.y+py*view.scale-5,view.x+px*view.scale+5,view.y+py*view.scale+5,outline="#ffd36a",width=2)
            if "start" in pending:
                px,py=pending["start"];canvas.create_oval(view.x+px*view.scale-4,view.y+py*view.scale-4,view.x+px*view.scale+4,view.y+py*view.scale+4,outline="#ff8060",width=2)
        hint=("再点相邻对象完成合并" if pending and tool.get()=="merge" else "选择切割线终点" if pending and "start" in pending else "选择切割线起点" if pending and tool.get()=="split" else "复核后重新计算所有指标")
        status.set(f"{name} | 前景 {int((a>0).sum())} px² | 标签 {len(np.unique(a[a>0]))} | {hint}")
    def commit(name,updated):
        old=labels[name]
        if np.array_equal(old,updated):return
        history.record(name,old);labels[name]=updated;state["dirty"]=True;render()
    def click(ev,continuing=False):
        if state["saved"] or not state["transform"]:return
        name=layer.get();a=labels[name];point=state["transform"].point(ev.x,ev.y)
        if point is None:return
        x,y=point
        if not region[y,x]:return
        try:
            mode=tool.get()
            if continuing and (mode not in ("paint","erase") or state["stroke"]!=(name,mode)):return
            if mode=="pick":chosen.set(int(a[y,x]));return
            if mode in ("merge","split"):
                if binary:raise ValueError("二值区域不支持实例拆分或合并")
                p=state["pending"]
                if p is None or p["layer"]!=name or p["tool"]!=mode:
                    ident=int(a[y,x])
                    if not ident:raise ValueError("请先选中一个前景对象")
                    state["pending"]={"layer":name,"tool":mode,"point":point,"id":ident};render();return
                if mode=="merge":
                    updated=edit_instance(a,region,"merge",p["point"],point)
                elif "start" not in p:
                    p["start"]=point;render();return
                else:updated=split_instance(a,region,p["id"],p["start"],point,min(20,radius.get()))
                state["pending"]=None;commit(name,updated);return
            if mode=="delete":
                if binary:raise ValueError("二值区域请使用局部擦除")
                if int(a[y,x])>0:commit(name,edit_instance(a,region,"delete",point))
                return
            rr=radius.get();val=0 if mode=="erase" else chosen.get()
            if not 1<=rr<=200 or not 0<=val<1000000:raise ValueError("Invalid brush radius/label")
            if binary and val>1:raise ValueError("Binary label must be 0/1")
            if not continuing:
                state["stroke"]=(name,mode);state["stroke_original"]=a;state["last"]=point
            updated=a.copy()
            paint_segment(updated,region,state["last"] or point,point,rr,val)
            state["last"]=point
            if not np.array_equal(a,updated):labels[name]=updated;state["dirty"]=True;render()
        except Exception as ex:messagebox.showerror("校正失败",str(ex),parent=win)
    def end_stroke(ev=None):
        if state["stroke"] is not None:
            name,_=state["stroke"];old=state["stroke_original"]
            if old is not None and not np.array_equal(old,labels[name]):history.record(name,old)
        state.update(stroke=None,stroke_original=None,last=None)
    def undo():
        if state["saved"]:return
        end_stroke();state["pending"]=None
        name=history.undo(labels)
        if name:layer.set(name);state["dirty"]=True;render()
    def redo():
        if state["saved"]:return
        end_stroke();state["pending"]=None
        name=history.redo(labels)
        if name:layer.set(name);state["dirty"]=True;render()
    def confirm():
        if state["saved"]:return
        end_stroke();state["pending"]=None
        reviewer=simpledialog.askstring("确认复核","输入复核者ID；确认已检查所有时间点/通道",parent=win)
        if not reviewer:return
        try:save_correction(folder,labels,reviewer);state["saved"]=True;state["dirty"]=False;status.set("复核已保存；使用汇总复核重新计算 Excel。")
        except Exception as ex:messagebox.showerror("保存失败",str(ex),parent=win)
    ttk.Button(bar,text="撤销",command=undo).pack(side="left");ttk.Button(bar,text="重做",command=redo).pack(side="left");ttk.Button(bar,text="确认保存",command=confirm).pack(side="left")
    def zoom(factor):
        end_stroke();state["zoom"]=max(1.,min(16.,state["zoom"]*factor));render()
    def fit():
        end_stroke();state.update(zoom=1.,pan=[0.,0.]);render()
    def pan_start(ev):end_stroke();state["drag"]=(ev.x,ev.y)
    def pan_move(ev):
        if state["drag"]:
            x,y=state["drag"];state["pan"][0]+=ev.x-x;state["pan"][1]+=ev.y-y;state["drag"]=(ev.x,ev.y);render()
    controls=ttk.Frame(win,padding=6);controls.pack(fill="x",before=canvas)
    ttk.Button(controls,text="放大",command=lambda:zoom(1.25)).pack(side="left")
    ttk.Button(controls,text="缩小",command=lambda:zoom(.8)).pack(side="left")
    ttk.Button(controls,text="适应窗口",command=fit).pack(side="left")
    cb=ttk.Combobox(controls,textvariable=display,values=["叠加","原图","掩膜"],state="readonly",width=9);cb.pack(side="left",padx=8);cb.bind("<<ComboboxSelected>>",lambda ev:render())
    def new_label():
        if state["saved"]:return
        end_stroke();state["pending"]=None;chosen.set(1 if binary else int(labels[layer.get()].max())+1);tool.set("paint")
    ttk.Button(controls,text="新增标签",command=new_label).pack(side="left")
    if not binary:
        ttk.Radiobutton(controls,text="合并相邻对象",variable=tool,value="merge").pack(side="left",padx=3)
        ttk.Radiobutton(controls,text="切线拆分",variable=tool,value="split").pack(side="left",padx=3)
    ttk.Button(controls,text="取消选择",command=lambda:(state.update(pending=None),render())).pack(side="left")
    ttk.Label(controls,text="滚轮缩放 · 右键拖动").pack(side="left",padx=6)
    canvas.bind("<MouseWheel>",lambda ev:zoom(1.25 if ev.delta>0 else .8));canvas.bind("<Button-4>",lambda ev:zoom(1.25));canvas.bind("<Button-5>",lambda ev:zoom(.8));canvas.bind("<ButtonPress-3>",pan_start);canvas.bind("<B3-Motion>",pan_move)
    canvas.bind("<Button-1>",lambda ev:(end_stroke(),click(ev)));canvas.bind("<B1-Motion>",lambda ev:click(ev,True));canvas.bind("<ButtonRelease-1>",end_stroke);canvas.bind("<Configure>",lambda ev:render());layer.trace_add("write",lambda *args:render());marker.trace_add("write",lambda *args:render())
    def reset_pending(*args):
        end_stroke();state["pending"]=None;render()
    tool.trace_add("write",reset_pending);layer.trace_add("write",reset_pending)
    win.bind("<Control-z>",lambda ev:undo());win.bind("<Control-y>",lambda ev:redo());win.bind("<Escape>",lambda ev:(state.update(pending=None),render()))
    def close():
        end_stroke()
        if state["dirty"] and not state["saved"] and not messagebox.askyesno("未保存复核","放弃本次未保存的人工修改？",parent=win):return
        win.destroy()
    win.protocol("WM_DELETE_WINDOW",close)
    render();return win


def paint_segment(labels,region,start,end,radius,value):
    """Interpolate native-coordinate brush disks; clip to eligible analysis pixels."""
    import math
    x0,y0=start;x1,y1=end
    n=max(1,math.ceil(math.hypot(x1-x0,y1-y0)/max(1,radius/2)))
    h,w=labels.shape
    for i in range(n+1):
        x=round(x0+(x1-x0)*i/n);y=round(y0+(y1-y0)*i/n)
        lo,hi=max(0,y-radius),min(h,y+radius+1);left,right=max(0,x-radius),min(w,x+radius+1)
        yy,xx=np.ogrid[lo:hi,left:right];sl=(slice(lo,hi),slice(left,right))
        labels[sl][((xx-x)**2+(yy-y)**2<=radius**2)&region[sl]]=value

"""Editable sample table, explicit channel assignments."""
import copy,math
from .specimen_context import TISSUE_ASSAYS,SPECIMENS,validate_contexts,KEYS
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog

def columns(assay,settings):
    required={"puncta_pair":["signal"],"live_dead":["signal","cells"],"tunel":["signal"],"ttc":["hemispheres"],"tandem":["signal"],"ratio_image":["signal"],"edu":["signal"],"if":["signal"],"coloc":["signal"],"scratch_pair":["later"],"nc":["nuclei","cells"],"nc_auto":["nuclei","cell_marker"],"ihc_hscore":["cells"],"amyloid_spatial":["marker_IBA1","marker_CD68"]}.get(assay,[])
    if assay=="if_multi":required=["marker_"+k for k in settings["marker_settings"]]
    optional={"coloc":["cells"],"puncta_pair":["labels_a","labels_b"],"sa_beta_gal":["cells"],"tandem":["cells","green_labels"],"probe_intensity":["cells"],"mitochondria":["cells"],"puncta":["cells"],"ratio_image":["cells"],"microglia":["soma"],"bodipy":["cells"],"filipin":["cells"],"amyloid_spatial":["cells"]}.get(assay,[])
    return ["image",*required],[*optional,"exclude"]

def validate(cases,assay,settings):
    req,opt=columns(assay,settings);seen=set();paths=set();groups={}
    for c in cases:
        for k in ("group","replicate","field"):
            if not isinstance(c.get(k),str) or not c[k].strip():raise ValueError("分组、重复ID及视野均须填写")
        key=(c["replicate"],c["field"]);path=str(Path(c.get("image","")).resolve())
        if key in seen or path in paths:raise ValueError("重复视野或原图")
        if c["replicate"] in groups and groups[c["replicate"]]!=c["group"]:raise ValueError("重复ID不能跨组")
        seen.add(key);paths.add(path);groups[c["replicate"]]=c["group"]
        for k in req+opt:
            if k not in req and not c.get(k):continue
            if not c.get(k) or not Path(c[k]).is_file():raise ValueError(f"视野 {c['field']} 缺少有效文件：{k}")
            ch=c.get(k+"_channel")
            if ch is not None and (type(ch) is not int or ch<0):raise ValueError("无效通道编号")
        if assay=="scratch_pair":
            h=c.get("elapsed_hours")
            if not isinstance(h,(float,int)) or not math.isfinite(h) or h<=0:raise ValueError("填写正数时间间隔（小时）")
    validate_contexts(cases,assay)
    return cases

def add_rows(cases,paths,group,replicate):
    if not group.strip() or not replicate.strip():raise ValueError("请填写分组和重复ID")
    if any(c["replicate"]==replicate and c["group"]!=group for c in cases):raise ValueError("重复ID不能跨组")
    used={c["field"] for c in cases if c["replicate"]==replicate};result=copy.deepcopy(cases)
    for path in paths:
        p=str(Path(path).resolve())
        if any(str(Path(c["image"]).resolve())==p for c in result):raise ValueError("原图重复导入："+Path(p).name)
        i=1
        while str(i) in used:i+=1
        result.append({"group":group,"replicate":replicate,"field":str(i),"image":p});used.add(str(i))
    return result

def open_manager(parent,assay,settings,initial,source,on_apply):
    win=tk.Toplevel(parent);win.title("样本与通道管理");win.geometry("1120x660");win.minsize(760,460);win.transient(parent);win.grab_set()
    state={"rows":copy.deepcopy(initial)}
    req,opt=columns(assay,settings)
    meta=list(KEYS[:3])+ (list(KEYS[3:]) if assay=="coloc" else []) if assay in TISSUE_ASSAYS else []
    keys=["group","replicate","field",*meta,*req,*opt]+(["elapsed_hours"] if assay=="scratch_pair" else [])
    names={"labels_a":"A通道实例标签","labels_b":"B通道实例标签","hemispheres":"半球标签 (1患侧/2对侧)","group":"分组","replicate":"生物学重复","field":"视野","image":"原图 / 主通道","signal":"对应信号","later":"后续时间点","nuclei":"细胞核","cells":"细胞标签","cell_marker":"细胞体信号","exclude":"排除掩膜","soma":"胞体标签","elapsed_hours":"间隔（h）"}
    names.update(specimen_type="样本类型",anatomical_region="解剖区域",section_id="切片ID",marker_a_name="A标记名称",marker_b_name="B标记名称")
    if assay=="tandem":names.update(image="mCherry 红通道",signal="GFP 绿通道",green_labels="绿色实例标签（可选）")
    header=ttk.Frame(win,padding=14);header.pack(fill="x")
    ttk.Label(header,text="样本与通道配对",style="Title.TLabel").pack(anchor="w")
    ttk.Label(header,text="按独立生物学重复导入。选中行后分配通道，并逐行核对对应关系。").pack(anchor="w",pady=5)
    bar=ttk.Frame(win,padding=(14,0));bar.pack(fill="x")
    group=tk.StringVar(value="G1");rep=tk.StringVar(value="R1");key=tk.StringVar(value=req[1] if len(req)>1 else "exclude")
    for title,var in (("分组",group),("重复ID",rep)):
        ttk.Label(bar,text=title).pack(side="left");ttk.Entry(bar,textvariable=var,width=10).pack(side="left",padx=5)
    panel=ttk.Frame(win,padding=14);panel.pack(fill="both",expand=True);panel.columnconfigure(0,weight=1);panel.rowconfigure(0,weight=1)
    tree=ttk.Treeview(panel,columns=keys,show="headings",selectmode="extended")
    for k in keys:tree.heading(k,text=names.get(k,k));tree.column(k,width=100 if k in ("group","replicate","field","elapsed_hours") else 185,stretch=False)
    tree.grid(row=0,column=0,sticky="nsew");ys=ttk.Scrollbar(panel,orient="vertical",command=tree.yview);ys.grid(row=0,column=1,sticky="ns");xs=ttk.Scrollbar(panel,orient="horizontal",command=tree.xview);xs.grid(row=1,column=0,sticky="ew");tree.configure(xscrollcommand=xs.set,yscrollcommand=ys.set)
    status=tk.StringVar()
    def refresh():
        tree.delete(*tree.get_children())
        for i,c in enumerate(state["rows"]):
            vals=[]
            for k in keys:
                v=c.get(k,"")
                if k in req+opt and v:v=Path(v).name+(" [C"+str(c[k+"_channel"])+"]" if k+"_channel" in c else "")
                vals.append(v)
            tree.insert("","end",iid=str(i),values=vals)
        status.set(f"{len(state['rows'])} 个视野 · 双击编辑单元格 · 文件路径以文件名显示")
    def safe(fn):
        try:fn()
        except Exception as ex:messagebox.showerror("样本管理",str(ex),parent=win)
    def add():
        paths=filedialog.askopenfilenames(parent=win,title="选择同一重复的原图")
        if not paths:return
        rows=add_rows(state["rows"],paths,group.get().strip(),rep.get().strip())
        for c in rows[len(state["rows"]):]:source(c,"image",c["image"])
        state["rows"]=rows;refresh()
    def assign():
        ids=sorted(map(int,tree.selection()))
        if not ids:raise ValueError("先选中需要配对的行")
        k=key.get();paths=filedialog.askopenfilenames(parent=win,title="选择对应文件（文件名排序）")
        if not paths:return
        if len(paths)!=len(ids):raise ValueError("文件数必须等于选中行数")
        paths=sorted(paths,key=lambda p:(Path(p).name.casefold(),str(p)))
        confirm=tk.Toplevel(win);confirm.title("逐行核对配对");confirm.geometry("760x480");confirm.transient(win);confirm.grab_set()
        t=tk.Text(confirm,wrap="word");t.pack(fill="both",expand=True,padx=10,pady=10)
        t.insert("1.0","\n\n".join(state["rows"][i]["image"]+"\n  ← "+p for i,p in zip(ids,paths)));t.configure(state="disabled")
        def apply():
            try:
                rows=copy.deepcopy(state["rows"])
                for i,p in zip(ids,paths):
                    if rows[i].get("cell_reuse"):raise ValueError("请先清除复用细胞标签，再修改通道")
                    rows[i].pop(k+"_channel",None);source(rows[i],k,p)
                state["rows"]=rows;confirm.destroy();win.grab_set();refresh()
            except Exception as ex:messagebox.showerror("配对失败",str(ex),parent=confirm)
        ttk.Button(confirm,text="确认这些配对",style="Accent.TButton",command=apply).pack(pady=8)
        def cancel():confirm.destroy();win.grab_set()
        confirm.protocol("WM_DELETE_WINDOW",cancel)
    def edit(ev):
        row=tree.identify_row(ev.y);col=tree.identify_column(ev.x)
        if not row or not col:return
        k=keys[int(col[1:])-1];i=int(row);c=copy.deepcopy(state["rows"][i])
        if k in req+opt:
            if c.get("cell_reuse"):raise ValueError("请先清除复用细胞标签，再修改文件")
            p=filedialog.askopenfilename(parent=win,title="选择 "+names.get(k,k))
            if not p:return
            c.pop(k+"_channel",None);source(c,k,p)
        else:
            v=simpledialog.askstring("编辑",names.get(k,k),initialvalue=str(c.get(k,"")),parent=win)
            if v is None:return
            c[k]=float(v) if k=="elapsed_hours" else v.strip()
        state["rows"][i]=c;refresh()
    def reuse_iba1():
        from .label_reuse import attach
        ids=list(map(int,tree.selection()))
        if len(ids)!=1:raise ValueError("请选择单个已完成通道配对的视野")
        folder=filedialog.askdirectory(parent=win,title="选择已确认的IBA1形态分析 case 目录")
        if not folder:return
        if not messagebox.askyesno("标签复用确认","确认同一动物、切片、视野、像素标定与ROI，所有通道空间对齐？软件不自动配准或证明细胞身份。",parent=win):return
        i=ids[0];state["rows"][i]=attach(state["rows"][i],assay,settings,folder,confirmed=True);refresh()
    def set_context():
        ids=list(map(int,tree.selection()))
        if not ids:raise ValueError("请先选择需要设置样本类型的行")
        dialog=tk.Toplevel(win);dialog.title("批量设置样本类型及组织区域");dialog.transient(win);dialog.grab_set()
        kind=tk.StringVar(value="tissue_section");region=tk.StringVar();a=tk.StringVar();b=tk.StringVar()
        ttk.Label(dialog,text="组织切片 / 培养细胞 / 未指定",padding=8).pack(anchor="w")
        ttk.Combobox(dialog,textvariable=kind,values=SPECIMENS,state="readonly").pack(fill="x",padx=8)
        for title,var in [("解剖区域（如海马CA1）",region)]+([("A标记名称（主通道）",a),("B标记名称（signal）",b)] if assay=="coloc" else []):
            ttk.Label(dialog,text=title,padding=8).pack(anchor="w");ttk.Entry(dialog,textvariable=var).pack(fill="x",padx=8)
        ttk.Label(dialog,text="一个批次仅分析同一类型和区域；切片ID可逐行编辑。",padding=8).pack()
        def confirm():
            from .specimen_context import specimen_context
            try:
                rows=copy.deepcopy(state["rows"])
                for i in ids:
                    c=rows[i];c["specimen_type"]=kind.get()
                    if kind.get()=="tissue_section":c["anatomical_region"]=region.get().strip()
                    else:c.pop("anatomical_region",None);c.pop("section_id",None)
                    if assay=="coloc":c.update(marker_a_name=a.get().strip(),marker_b_name=b.get().strip())
                    specimen_context(c,assay)
                state["rows"]=rows;dialog.destroy();win.grab_set();refresh()
            except Exception as exc:messagebox.showerror("样本类型",str(exc),parent=dialog)
        ttk.Button(dialog,text="确认",command=confirm).pack(pady=8)
        def cancel():dialog.destroy();win.grab_set()
        dialog.protocol("WM_DELETE_WINDOW",cancel)
    def remove():
        for i in sorted(map(int,tree.selection()),reverse=True):state["rows"].pop(i)
        refresh()
    def clear_optional():
        k=key.get()
        if k not in opt:raise ValueError("仅可清除可选掩膜")
        for i in map(int,tree.selection()):
            c=state["rows"][i]
            if c.get("cell_reuse") and k!="cells":raise ValueError("请先清除复用细胞标签")
            c.pop(k,None);c.pop(k+"_channel",None)
            if k=="cells":c.pop("cell_reuse",None)
        refresh()
    def apply():
        validate(state["rows"],assay,settings);on_apply(state["rows"]);win.destroy()
    ttk.Button(bar,text="批量导入原图",command=lambda:safe(add)).pack(side="left",padx=8)
    ttk.Button(bar,text="移除选中行",command=remove).pack(side="left")
    if meta:ttk.Button(bar,text="批量设置样本类型/区域",command=lambda:safe(set_context)).pack(side="left",padx=5)
    foot=ttk.Frame(win,padding=14);foot.pack(fill="x")
    ttk.Combobox(foot,textvariable=key,values=req[1:]+opt,state="readonly",width=18).pack(side="left")
    ttk.Button(foot,text="配对选中行",command=lambda:safe(assign)).pack(side="left",padx=5)
    ttk.Button(foot,text="清除可选掩膜",command=lambda:safe(clear_optional)).pack(side="left")
    if assay in ("coloc","bodipy","filipin","amyloid_spatial"):ttk.Button(foot,text="复用已审核IBA1标签",command=lambda:safe(reuse_iba1)).pack(side="left",padx=5)
    ttk.Button(foot,text="应用样本表",style="Accent.TButton",command=lambda:safe(apply)).pack(side="right")
    ttk.Label(win,textvariable=status,padding=(14,0,14,12)).pack(fill="x")
    tree.bind("<Double-1>",lambda ev:safe(lambda:edit(ev)));refresh()

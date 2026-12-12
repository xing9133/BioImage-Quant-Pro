"""Editable sample table, explicit channel assignments."""
import copy,math
from .specimen_context import TISSUE_ASSAYS,SPECIMENS,validate_contexts,KEYS
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
import numpy as np
import tifffile
from PIL import Image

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
            if not c.get(k) or not Path(c[k]).is_file():
                if assay=="nc":
                    labels={"image":"原始定量信号","nuclei":"核实例标签","cells":"全细胞标签","exclude":"排除掩膜"}
                    what=labels.get(k,k)
                    hint=("“核质比 · 已有掩膜”需要原始定量信号、核实例标签和全细胞标签文件。"
                          "如果手头是 DAPI/细胞标记原始通道，请切换到“核质比 · 候选分割”并分别配对核通道与细胞标记通道。")
                    raise ValueError(f"视野 {c['field']} 缺少有效文件：{what}（{k}）。{hint}")
                if assay=="nc_auto":
                    labels={"image":"原始定量信号","nuclei":"核信号（如 DAPI）",
                            "cell_marker":"细胞标记信号","exclude":"排除掩膜"}
                    what=labels.get(k,k)
                    hint=("“核质比 · 候选分割”需要原始定量信号、核信号和细胞标记信号。"
                          "请选中该视野，在底部选择对应通道后点击“配对选中行”。")
                    raise ValueError(f"视野 {c['field']} 缺少有效文件：{what}（{k}）。{hint}")
                raise ValueError(f"视野 {c['field']} 缺少有效文件：{k}")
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

def active_rgb_components(path):
    """Return nonempty RGB components for an RGB/RGBA TIFF or raster image."""
    p=Path(path)
    if p.suffix.lower() in (".tif",".tiff"):
        with tifffile.TiffFile(p) as t:
            if len(t.series)!=1 or t.series[0].axes!="YXS":return []
            a=t.series[0].asarray()
    else:
        with Image.open(p) as im:
            if im.mode not in ("RGB","RGBA") or getattr(im,"n_frames",1)!=1:return []
            a=np.asarray(im)
    if a.ndim!=3 or a.shape[-1] not in (3,4):return []
    if np.array_equal(a[...,0],a[...,1]) and np.array_equal(a[...,1],a[...,2]):return [0]
    return [int(i) for i in np.flatnonzero(np.any(a[...,:3]!=0,axis=(0,1)))]

def open_manager(parent,assay,settings,initial,source,on_apply):
    win=tk.Toplevel(parent);win.title("样本与通道管理");win.geometry("1120x660");win.minsize(760,460);win.transient(parent);win.grab_set()
    state={"rows":copy.deepcopy(initial)}
    req,opt=columns(assay,settings)
    meta=list(KEYS[:3])+ (list(KEYS[3:]) if assay=="coloc" else []) if assay in TISSUE_ASSAYS else []
    keys=["group","replicate","field",*meta,*req,*opt]+(["elapsed_hours"] if assay=="scratch_pair" else [])
    names={"labels_a":"A通道实例标签","labels_b":"B通道实例标签","hemispheres":"半球标签 (1患侧/2对侧)","group":"分组","replicate":"生物学重复","field":"视野","image":"原图 / 主通道","signal":"对应信号","later":"后续时间点","nuclei":"细胞核","cells":"细胞标签","cell_marker":"细胞体信号","exclude":"排除掩膜","soma":"胞体标签","elapsed_hours":"间隔（h）"}
    names.update(specimen_type="样本类型",anatomical_region="解剖区域",section_id="切片ID",marker_a_name="A标记名称",marker_b_name="B标记名称")
    if assay=="nc":
        names.update(image="原始定量信号",nuclei="核实例标签（已有掩膜）",cells="全细胞标签（已有掩膜）")
    elif assay=="nc_auto":
        names.update(image="原始定量信号",nuclei="核信号（如 DAPI）",cell_marker="细胞标记信号")
    if assay=="tandem":names.update(image="mCherry 红通道",signal="GFP 绿通道",green_labels="绿色实例标签（可选）")
    header=ttk.Frame(win,padding=14);header.pack(fill="x")
    ttk.Label(header,text="样本与通道配对",style="Title.TLabel").pack(anchor="w")
    ttk.Label(header,text="按独立生物学重复导入。选中行后分配通道，并逐行核对对应关系。").pack(anchor="w",pady=5)
    if assay=="nc":
        ttk.Label(header,text="已有掩膜模式：每个视野需配对原始定量信号、核实例标签和全细胞标签。只有原始染色通道时，请改选“核质比 · 候选分割”。",wraplength=1050).pack(anchor="w",pady=3)
    elif assay=="nc_auto":
        ttk.Label(header,text="候选分割模式：单通道图导入时手动指定目标信号、核通道或细胞标记；合并图会拆出 R/G/B 分量，再由你指定各分量的角色。Alpha 不参与分析。各通道须来自同一视野且尺寸一致。",wraplength=1050).pack(anchor="w",pady=3)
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
    role_labels={"image":"目标蛋白/定量信号","nuclei":"核通道（如 DAPI）","cell_marker":"细胞标记"}
    role_values=["请选择","目标蛋白/定量信号","核通道（DAPI）","细胞标记"]
    role_keys={"目标蛋白/定量信号":"image","核通道（DAPI）":"nuclei","细胞标记":"cell_marker"}
    rgb_names={0:"红色 R",1:"绿色 G",2:"蓝色 B"}
    def add_rgb_merge(path,components):
        dialog=tk.Toplevel(win);dialog.title("拆分合并图并指定通道");dialog.geometry("620x350");dialog.transient(win);dialog.grab_set()
        ttk.Label(dialog,text=f"已识别到 {', '.join(rgb_names[i] for i in components)} 分量。请指定每个分量代表的生物学通道；Alpha 不参与分析。",wraplength=580,padding=14).pack(anchor="w")
        variables={};choices=["不使用",*(rgb_names[i] for i in components)]
        for key_name,label in role_labels.items():
            row=ttk.Frame(dialog,padding=(14,5));row.pack(fill="x")
            ttk.Label(row,text=label,width=24).pack(side="left")
            var=tk.StringVar(value="不使用");variables[key_name]=var
            ttk.Combobox(row,textvariable=var,values=choices,state="readonly",width=20).pack(side="left")
        ttk.Label(dialog,text="按文件名："+Path(path).name,wraplength=580,padding=14).pack(anchor="w")
        def confirm():
            try:
                mapping={k:next((i for i,n in rgb_names.items() if n==v.get()),None) for k,v in variables.items()}
                used=[v for v in mapping.values() if v is not None]
                if mapping["image"] is None:raise ValueError("请至少指定目标蛋白/定量信号分量")
                if len(used)!=len(set(used)):raise ValueError("一个 RGB 分量不能同时分配给多个分析角色")
                rows=add_rows(state["rows"],[path],group.get().strip(),rep.get().strip())
                row=rows.pop()
                for k,component in mapping.items():
                    if component is not None:
                        row[k]=str(Path(path).resolve());row[k+"_channel"]=component
                rows.append(row);state["rows"]=rows
                dialog.destroy();win.grab_set();refresh()
            except Exception as ex:messagebox.showerror("通道分配失败",str(ex),parent=dialog)
        ttk.Button(dialog,text="确认拆分并配对",style="Accent.TButton",command=confirm).pack(pady=8)
        dialog.protocol("WM_DELETE_WINDOW",lambda:(dialog.destroy(),win.grab_set()))
    def assign_files(paths):
        selected=sorted(map(int,tree.selection()))
        default_field=state["rows"][selected[0]]["field"] if len(selected)==1 else "1"
        dialog=tk.Toplevel(win);dialog.title("手动指定通道角色");dialog.geometry("660x560");dialog.minsize(460,360);dialog.transient(win);dialog.grab_set()
        ttk.Label(dialog,text="文件名不会决定分析角色。请为每张图选择角色；同一视野填相同视野号。选择已有视野时，可只导入核通道或细胞标记。",wraplength=600,padding=12).pack(anchor="w",fill="x")
        # Keep selectors below each filename. A wide filename column used to push
        # the role combobox beyond the right edge on high-DPI Windows displays.
        container=ttk.Frame(dialog,padding=(12,0,12,8));container.pack(fill="both",expand=True)
        canvas=tk.Canvas(container,highlightthickness=0,borderwidth=0)
        scrollbar=ttk.Scrollbar(container,orient="vertical",command=canvas.yview)
        canvas.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right",fill="y");canvas.pack(side="left",fill="both",expand=True)
        body=ttk.Frame(canvas)
        body_window=canvas.create_window((0,0),window=body,anchor="nw")
        body.columnconfigure(0,weight=1)
        body.bind("<Configure>",lambda _event:canvas.configure(scrollregion=canvas.bbox("all")))
        canvas.bind("<Configure>",lambda event:canvas.itemconfigure(body_window,width=event.width))
        entries=[]
        for i,path in enumerate(paths):
            card=ttk.LabelFrame(body,text=f"图像 {i+1}",padding=8)
            card.grid(row=i,column=0,sticky="ew",padx=3,pady=4)
            card.columnconfigure(0,weight=1)
            ttk.Label(card,text=Path(path).name,wraplength=560,justify="left").grid(row=0,column=0,sticky="ew",pady=(0,5))
            field_row=ttk.Frame(card);field_row.grid(row=1,column=0,sticky="w",pady=2)
            ttk.Label(field_row,text="视野号").pack(side="left")
            field_var=tk.StringVar(value=default_field);ttk.Entry(field_row,textvariable=field_var,width=9).pack(side="left",padx=(6,14))
            role_row=ttk.Frame(card);role_row.grid(row=2,column=0,sticky="ew",pady=(2,0))
            ttk.Label(role_row,text="分析角色").pack(side="left")
            role_var=tk.StringVar(value="请选择");ttk.Combobox(role_row,textvariable=role_var,values=role_values,state="readonly",width=23).pack(side="left",padx=6)
            entries.append((path,field_var,role_var))
        def confirm():
            try:
                bundles={}
                for path,field_var,role_var in entries:
                    field=field_var.get().strip();role=role_keys.get(role_var.get())
                    if not field or role is None:raise ValueError("请为每个文件填写视野号并指定分析角色")
                    bundle=bundles.setdefault(field,{})
                    if role in bundle:raise ValueError(f"视野 {field} 重复指定了“{role_labels[role]}”")
                    bundle[role]=path
                rows=copy.deepcopy(state["rows"])
                for field,bundle in bundles.items():
                    group_name=group.get().strip();replicate=rep.get().strip()
                    if not group_name or not replicate:raise ValueError("请先填写分组和重复ID")
                    if any(c.get("replicate")==replicate and c.get("group")!=group_name for c in rows):
                        raise ValueError("重复ID不能跨组")
                    matches=[c for c in rows if c.get("group")==group_name and c.get("replicate")==replicate and c.get("field")==field]
                    if len(matches)>1:raise ValueError(f"分组 {group_name}、重复 {replicate} 的视野 {field} 不唯一")
                    row=matches[0] if matches else None
                    if row is None:
                        # Allow single-channel files to be assigned in any order.
                        # Incomplete rows remain visible in the table and cannot be
                        # applied until the target signal and required markers exist.
                        row={"group":group_name,"replicate":replicate,"field":field}
                        rows.append(row)
                    if row.get("cell_reuse"):raise ValueError("请先清除复用细胞标签，再修改通道")
                    if "image" in bundle:
                        image_path=str(Path(bundle["image"]).resolve())
                        if row.get("image"):
                            raise ValueError(f"视野号 {field} 已有目标信号；请选择该行后只导入缺少的通道")
                        if any(c is not row and c.get("image") and str(Path(c["image"]).resolve())==image_path for c in rows):
                            raise ValueError("原图重复导入："+Path(image_path).name)
                    for role,path in bundle.items():
                        if role!="image" and row.get(role):
                            raise ValueError(f"视野 {field} 已有“{role_labels[role]}”；请先移除或编辑该通道")
                        if role=="image":source(row,"image",path)
                        else:source(row,role,path)
                state["rows"]=rows;dialog.destroy();win.grab_set();refresh()
            except Exception as ex:messagebox.showerror("通道分配失败",str(ex),parent=dialog)
        ttk.Button(dialog,text="确认配对",style="Accent.TButton",command=confirm).pack(pady=(0,10))
        dialog.protocol("WM_DELETE_WINDOW",lambda:(dialog.destroy(),win.grab_set()))
    def add():
        title="选择同一视野的通道图（可多选）" if assay=="nc_auto" else "选择同一重复的原图"
        paths=filedialog.askopenfilenames(parent=win,title=title)
        if not paths:return
        if assay=="nc_auto":
            if len(paths)==1:
                components=active_rgb_components(paths[0])
                if len(components)>1:add_rgb_merge(paths[0],components);return
            assign_files(paths);return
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
    ttk.Button(bar,text="指定通道文件" if assay=="nc_auto" else "批量导入原图",command=lambda:safe(add)).pack(side="left",padx=8)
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

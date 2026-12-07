"""Paired-source task export and separately annotated test validation."""
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from pathlib import Path
from datetime import datetime
import threading,queue
from .pair_sources import export_pair_job
from .pair_validation import validate_job
from .workspace import write_json
from copy import deepcopy

def open_pair_studio(parent,job):
    tandem=job["assay"]=="tandem"
    win=tk.Toplevel(parent);win.title("双通道斑点算法与独立配对验证");win.geometry("770x470")
    ttk.Label(win,text="双通道独立算法",style="Title.TLabel",padding=12).pack(anchor="w")
    ttk.Label(win,text=("分别注册单通道 puncta 算法后，选择红/绿版本（固定阈值基线，分水岭关闭）。使用固定重叠规则进行分类；独立测试 mask_a=红，mask_b=绿。" if tandem else "分别注册单通道 puncta 算法后，选择 A/B 版本。配对距离与重叠比例固定。")+" 不发送图像。独立测试 CSV：group,replicate,field,partition=test,mask_a,mask_b",wraplength=730,padding=12).pack(anchor="w")
    state={"job":deepcopy(job),"busy":False};status=tk.StringVar(value="当前任务可直接验证。")
    vars={ch:tk.StringVar(value=job["settings"].get("pair_sources",{}).get(ch,{}).get("path","")) for ch in ("a","b")}
    for ch,v in vars.items():
        r=ttk.Frame(win,padding=8);r.pack(fill="x")
        ttk.Label(r,text=(("红 mCherry" if ch=="a" else "绿 GFP") if tandem else ch.upper())+" 注册源码").pack(side="left")
        ttk.Entry(r,textvariable=v).pack(side="left",fill="x",expand=True,padx=6)
        def select(v=v):
            p=filedialog.askopenfilename(parent=win,filetypes=[("算法 JSON","*.json")])
            if p:v.set(p)
        ttk.Button(r,text="选择",command=select).pack(side="left")
    q=queue.Queue()
    def safe(fn):
        if state["busy"]:return
        try:fn()
        except Exception as ex:messagebox.showerror("双通道算法",str(ex),parent=win)
    def export():
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json")
        if p:
            state["job"]=export_pair_job(job,vars["a"].get(),vars["b"].get(),p)
            status.set("已导出双算法任务；从主工作台打开："+p)
    def rollback():
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json")
        if p:
            d=deepcopy(job);d["settings"].pop("pair_sources",None);write_json(Path(p),d);state["job"]=d
            status.set("已导出无自定义源码任务："+p)
    def verify():
        d=deepcopy(state["job"])
        ref=filedialog.askopenfilename(parent=win,filetypes=[("CSV","*.csv")])
        if not ref:return
        dest=filedialog.askdirectory(parent=win)
        if not dest:return
        if not messagebox.askyesno("独立验证","确认参考标签来自未参与任何算法优化的独立图片；自定义代码将在可信 Docker 中运行。结果不能再用于调参。继续？",parent=win):return
        out=Path(dest)/datetime.now().strftime("pair_test_%Y%m%d_%H%M%S_%f")
        state["busy"]=True;status.set("计算独立配对评价…")
        def work():
            try:
                r=validate_job(d,ref,out,allow_custom_source=True)
                keys=("red_only_class_f1","double_positive_class_f1") if tandem else ("pair_f1",)
                q.put("；".join(f"{k}: {r['aggregate']['baseline'][k]['mean']} → {r['aggregate']['candidate'][k]['mean']}" for k in keys)+"；"+str(out))
            except Exception as ex:q.put("失败："+str(ex))
        threading.Thread(target=work,daemon=True).start()
    for title,fn in (("导出双算法任务",export),("导出原始算法任务",rollback),("独立配对验证（已导出或当前任务）",verify)):
        ttk.Button(win,text=title,command=lambda fn=fn:safe(fn)).pack(anchor="w",padx=12,pady=5)
    ttk.Label(win,textvariable=status,wraplength=730,padding=12).pack(anchor="w")
    def poll():
        try:status.set(q.get_nowait());state["busy"]=False
        except queue.Empty:pass
        win.after(150,poll)
    win.protocol("WM_DELETE_WINDOW",lambda:win.destroy() if not state["busy"] else None);win.after(150,poll)

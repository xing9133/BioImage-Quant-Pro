"""Unified entry to AI source optimization, historical tasks and validation reports."""
import json
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from .optimization_tasks import list_tasks
from .validation_catalog import inspect_run

def open_hub(parent,job):
    from .source_nuclear import SOURCE_ASSAYS
    win=tk.Toplevel(parent);win.title("AI优化与验证中心");win.geometry("1000x680");win.minsize(760,520)
    ttk.Label(win,text="AI 优化与验证中心",style="Title.TLabel",padding=12).pack(anchor="w")
    ttk.Label(win,text="当前实验："+job["assay"]+" · 用户自有额度 · 独立测试不参与优化",padding=(12,0)).pack(anchor="w")
    bar=ttk.Frame(win,padding=12);bar.pack(fill="x")
    notebook=ttk.Notebook(win);notebook.pack(fill="both",expand=True,padx=12,pady=8)
    tasks=ttk.Frame(notebook);validation=ttk.Frame(notebook);notebook.add(tasks,text="优化任务历史");notebook.add(validation,text="验证报告与溯源")
    tree=ttk.Treeview(tasks,columns=("time","assay","operation","provider","status"),show="headings",selectmode="browse")
    for k,label,w in (("time","时间 UTC",175),("assay","实验",100),("operation","任务",160),("provider","AI引擎",90),("status","状态",145)):
        tree.heading(k,text=label);tree.column(k,width=w)
    tree.pack(fill="both",expand=True)
    details=tk.Text(tasks,height=11,wrap="word",state="disabled");details.pack(fill="x")
    report=tk.Text(validation,wrap="word",state="disabled");report.pack(fill="both",expand=True)
    state={"tasks":[]}
    def show(widget,value):
        widget.configure(state="normal");widget.delete("1.0","end");widget.insert("1.0",json.dumps(value,ensure_ascii=False,indent=2));widget.configure(state="disabled")
    def refresh():
        state["tasks"]=list_tasks();tree.delete(*tree.get_children())
        for i,r in enumerate(state["tasks"]):
            tree.insert("","end",iid=str(i),values=(r["utc"][:19],r["assay"],r["operation"],r["provider"] or "local",r["status"]))
    def select(e=None):
        s=tree.selection()
        if s:show(details,state["tasks"][int(s[0])])
    def launch():
        if job["assay"] in ("tandem","puncta_pair"):
            from .pair_ui import open_pair_studio
            open_pair_studio(win,job)
        elif job["assay"] in SOURCE_ASSAYS:
            from .source_studio_ui import open_source_studio
            open_source_studio(win,job)
        else:raise ValueError("当前实验无AI源码优化接口")
    def inspect():
        p=filedialog.askdirectory(parent=win,title="选择独立验证/算法比较/公开基准报告目录")
        if p:show(report,inspect_run(p));notebook.select(validation)
    def safe(fn):
        try:fn()
        except Exception as exc:messagebox.showerror("优化与验证中心",str(exc),parent=win)
    for label,fn in (("进入专项优化工作台",launch),("刷新任务历史",refresh),("打开验证报告",inspect)):
        ttk.Button(bar,text=label,command=lambda fn=fn:safe(fn)).pack(side="left",padx=4)
    tree.bind("<<TreeviewSelect>>",select);refresh();return win

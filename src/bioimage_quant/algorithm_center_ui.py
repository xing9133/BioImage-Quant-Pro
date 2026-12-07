"""Unified read-only algorithm catalog; no automatic application of candidates."""
import json,queue,threading
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from .algorithm_catalog import inventory
from .workspace import write_json

STATUS={"available":"内置可用","user_reviewed_local_candidate":"本地人工审核","candidate_review_required":"候选待审核","invalid":"无效记录"}
RUNTIME={"current":"版本匹配","revalidation_required":"需重新验证","unknown":"未知"}
KINDS={"builtin":"内置算法","source":"源码算法","recipe":"参数版本","unknown":"未知"}
def open_center(parent,job,names):
    win=tk.Toplevel(parent);win.title("BioImage Quant Pro | 算法管理中心");win.geometry("1080x680");win.minsize(850,520)
    top=ttk.Frame(win,padding=16);top.pack(fill="x")
    ttk.Label(top,text="算法管理中心",style="Title.TLabel").pack(anchor="w")
    ttk.Label(top,text="统一查看内置算法、本地源码及参数版本；版本匹配不等于真实图像验证。",wraplength=850).pack(anchor="w",pady=(4,0))
    state={"directories":[],"report":None,"busy":False,"visible":[]}
    q=queue.Queue();status=tk.StringVar(value="正在读取内置算法…")
    search=tk.StringVar();kind=tk.StringVar(value="全部");scope=tk.StringVar(value="全部实验")
    bar=ttk.Frame(win,padding=(16,0,16,8));bar.pack(fill="x")
    ttk.Label(bar,text="搜索").pack(side="left");ttk.Entry(bar,textvariable=search,width=22).pack(side="left",padx=6)
    ttk.Combobox(bar,textvariable=kind,values=["全部",*KINDS.values()],state="readonly",width=12).pack(side="left",padx=5)
    ttk.Combobox(bar,textvariable=scope,values=["全部实验","当前实验"],state="readonly",width=12).pack(side="left",padx=5)
    panel=ttk.Panedwindow(win,orient="horizontal");panel.pack(fill="both",expand=True,padx=16,pady=5)
    left=ttk.Frame(panel);right=ttk.Frame(panel);panel.add(left,weight=3);panel.add(right,weight=2)
    left.columnconfigure(0,weight=1);left.rowconfigure(0,weight=1)
    tree=ttk.Treeview(left,columns=("name","kind","status","runtime"),show="headings",selectmode="browse")
    for k,label,w in (("name","实验 / 算法",210),("kind","类型",85),("status","审核状态",110),("runtime","兼容性",105)):
        tree.heading(k,text=label);tree.column(k,width=w,stretch=k=="name")
    tree.grid(row=0,column=0,sticky="nsew");scroll=ttk.Scrollbar(left,orient="vertical",command=tree.yview);scroll.grid(row=0,column=1,sticky="ns");tree.configure(yscrollcommand=scroll.set)
    ttk.Label(right,text="版本详情 / 验证记录",style="Section.TLabel").pack(anchor="w",pady=(0,6))
    details=tk.Text(right,wrap="word",width=38,state="disabled");details.pack(fill="both",expand=True)
    def detail(value):
        details.configure(state="normal");details.delete("1.0","end");details.insert("1.0",value);details.configure(state="disabled")
    def render(*args):
        if state["report"] is None:return
        tree.delete(*tree.get_children());state["visible"]=[]
        term=search.get().casefold().strip()
        for row in state["report"]["rows"]:
            assay=names.get(row.get("assay"),row.get("assay") or "")
            label=assay+" · "+row["name"]
            if kind.get()!="全部" and KINDS[row["kind"]]!=kind.get():continue
            if scope.get()=="当前实验" and row.get("assay")!=job["assay"]:continue
            if term and term not in (label+" "+row["id"]).casefold():continue
            i=len(state["visible"]);state["visible"].append(row)
            tree.insert("","end",iid=str(i),values=(label,KINDS[row["kind"]],STATUS[row["status"]],RUNTIME[row["runtime"]]))
        detail("选择一项算法查看详细信息。未执行候选代码。")
        status.set(f"显示 {len(state['visible'])} / {len(state['report']['rows'])} 项 · 已选 {len(state['directories'])} 个目录"+(" · 达到扫描上限" if state["report"]["truncated"] else ""))
    def select(*args):
        sel=tree.selection()
        if not sel:return
        row=state["visible"][int(sel[0])]
        detail(json.dumps(row,ensure_ascii=False,indent=2))
    def refresh():
        if state["busy"]:return
        state["busy"]=True;status.set("正在核对版本及内容哈希…")
        dirs=tuple(state["directories"])
        def worker():
            try:q.put((inventory(dirs,job),None))
            except Exception as exc:q.put((None,str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def add():
        if state["busy"]:return
        p=filedialog.askdirectory(parent=win,title="选择本地源码或参数版本目录")
        if p and p not in state["directories"]:state["directories"].append(p);refresh()
    def clear():
        if not state["busy"]:state["directories"].clear();refresh()
    def export():
        if state["busy"] or state["report"] is None:return
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json",filetypes=[("JSON","*.json")])
        if p:
            try:write_json(Path(p),state["report"]);status.set("已导出算法目录；不含源码正文或API密钥。")
            except Exception as exc:messagebox.showerror("导出失败",str(exc),parent=win)
    for title,fn in (("添加算法库",add),("清空目录",clear),("刷新",refresh),("导出目录",export)):
        ttk.Button(bar,text=title,command=fn).pack(side="left",padx=3)
    ttk.Label(win,textvariable=status,padding=12).pack(fill="x")
    tree.bind("<<TreeviewSelect>>",select)
    for var in (search,kind,scope):var.trace_add("write",render)
    def poll():
        try:
            report,err=q.get_nowait();state["busy"]=False
            if err:status.set("读取失败："+err)
            else:state["report"]=report;render()
        except queue.Empty:pass
        win.after(150,poll)
    refresh();win.after(150,poll)
    return win

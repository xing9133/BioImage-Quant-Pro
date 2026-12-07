"""Unified algorithm catalog and explicit new-job version export."""
import json,queue,threading
from datetime import datetime
from pathlib import Path
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from .algorithm_catalog import inventory
from .workspace import write_json
from .algorithm_versions import load_directories,save_directories,copy_snapshot,export_selection,export_rollback,read_snapshot,select_version

STATUS={"available":"内置可用","user_reviewed_local_candidate":"本地人工审核","candidate_review_required":"候选待审核","invalid":"无效记录"}
RUNTIME={"current":"版本匹配","revalidation_required":"需重新验证","unknown":"未知"}
KINDS={"builtin":"内置算法","source":"源码算法","recipe":"参数版本","unknown":"未知"}
def open_center(parent,job,names,on_switch=None):
    win=tk.Toplevel(parent);win.title("BioImage Quant Pro | 算法管理中心");win.geometry("1080x680");win.minsize(850,520)
    top=ttk.Frame(win,padding=16);top.pack(fill="x")
    ttk.Label(top,text="算法管理中心",style="Title.TLabel").pack(anchor="w")
    ttk.Label(top,text="统一查看内置算法、本地源码及参数版本；版本匹配不等于真实图像验证。",wraplength=850).pack(anchor="w",pady=(4,0))
    state={"directories":[],"report":None,"busy":False,"visible":[]}
    try:state["directories"]=load_directories()
    except Exception as exc:messagebox.showwarning("算法库配置","无法读取保存目录："+str(exc),parent=win)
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
        status.set(f"显示 {len(state['visible'])} / {len(state['report']['rows'])} 项 · 已选 {len(state['directories'])} 个目录"+(" · 达到扫描上限" if state["report"]["truncated"] else "")+f" · 不可用目录 {len(state['report'].get('directory_errors',[]))}")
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
        if p and p not in state["directories"]:state["directories"]=save_directories([*state["directories"],p]);refresh()
    def clear():
        if not state["busy"] and messagebox.askyesno("清空目录","仅移除保存的目录引用，不删除任何算法文件。继续？",parent=win):state["directories"]=save_directories([]);refresh()
    def export():
        if state["busy"] or state["report"] is None:return
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json",filetypes=[("JSON","*.json")])
        if p:
            try:write_json(Path(p),state["report"]);status.set("已导出算法目录；不含源码正文或API密钥。")
            except Exception as exc:messagebox.showerror("导出失败",str(exc),parent=win)
    def safe(fn):
        if state["busy"]:return
        try:fn()
        except Exception as exc:messagebox.showerror("算法管理",str(exc),parent=win)
    def selected():
        sel=tree.selection()
        if not sel:raise ValueError("请先选择算法")
        return state["visible"][int(sel[0])]
    def import_version():
        p=filedialog.askopenfilename(parent=win,title="选择内容寻址算法 JSON",filetypes=[("JSON","*.json")])
        if not p:return
        kind,entry=read_snapshot(p)
        if not messagebox.askyesno("导入算法","导入仅复制完整快照，不证明来源可信或通过科研验证。候选仍需人工审查。继续？",parent=win):return
        dest=filedialog.askdirectory(parent=win,title="选择本地算法库")
        if not dest:return
        copy_snapshot(p,dest);state["directories"]=save_directories([*state["directories"],dest]);refresh()
    def export_version():
        row=selected()
        if row["kind"] not in ("source","recipe") or row["status"]=="invalid":raise ValueError("仅完整的源码或参数快照可导出")
        dest=filedialog.askdirectory(parent=win,title="选择算法快照导出目录")
        if dest:copy_snapshot(row["path"],dest);status.set("已导出完整版本快照；含原有审核信息，请核查后分享。")
    def save_task(choice):
        row=selected()
        if row["status"]=="invalid":raise ValueError("无效算法不可选用")
        if row["kind"]=="recipe":
            message="参数版本缺少完整验证上下文；确认已检查参数、原图及独立测试结果。"
        else:message="保留当前样本与分析设置，切换指定算法；源码仅在另行授权运行时执行。"
        if not messagebox.askyesno("另存算法任务",message+" 原任务和既有结果不覆盖。继续？",parent=win):return
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json",filetypes=[("JSON","*.json")])
        if p:export_selection(job,row,p,choice,confirmed=True);status.set("已另存任务；请从主工作台打开："+p)
    def rollback():
        if not messagebox.askyesno("恢复内置运行","移除自定义源码引用，保留当前参数与样本。参数版本的精确回退请使用原任务快照。继续？",parent=win):return
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json")
        if p:export_rollback(job,p);status.set("已另存内置运行任务："+p)
    def switch_current():
        if on_switch is None:raise ValueError("当前窗口不支持直接切换")
        row=selected()
        if row["status"]=="invalid":raise ValueError("无效算法不可选用")
        if not messagebox.askyesno("切换当前任务","将备份当前任务并保存新任务，再加载新任务。参数候选需确认完整验证上下文；源码只在分析时另行授权运行。继续？",parent=win):return
        dest=filedialog.askdirectory(parent=win,title="选择切换前后任务保存目录")
        if not dest:return
        folder=Path(dest)/datetime.now().strftime("algorithm_switch_%Y%m%d_%H%M%S_%f")
        folder.mkdir(exist_ok=False)
        write_json(folder/"before.json",job)
        new=export_selection(job,row,folder/"after.json",confirmed=True)
        on_switch(job,new);win.destroy()
    def restore_backup():
        if on_switch is None:raise ValueError("当前窗口不支持直接回滚")
        p=filedialog.askopenfilename(parent=win,title="选择切换前的 before.json",filetypes=[("JSON","*.json")])
        if not p:return
        path=Path(p)
        if path.stat().st_size>16*1024*1024:raise ValueError("任务快照过大")
        old=json.loads(path.read_text(encoding="utf-8"))
        if old.get("schema")!=1 or old.get("assay")!=job["assay"] or old.get("cases")!=job["cases"] or not isinstance(old.get("settings"),dict):raise ValueError("回滚快照必须匹配当前实验与样本")
        if not messagebox.askyesno("回滚确认","恢复备份的完整参数与算法引用；运行时仍执行兼容性和授权检查。先另存当前任务。继续？",parent=win):return
        dest=filedialog.askdirectory(parent=win,title="选择回滚前后任务保存目录")
        if not dest:return
        folder=Path(dest)/datetime.now().strftime("algorithm_rollback_%Y%m%d_%H%M%S_%f");folder.mkdir(exist_ok=False)
        write_json(folder/"before.json",job);write_json(folder/"after.json",old)
        on_switch(job,old);win.destroy()
    def compare_selected():
        row=selected()
        if row["status"]=="invalid":raise ValueError("无效算法不可比较")
        if not messagebox.askyesno("比较候选","使用当前任务作为 A，所选算法作为 B；独立参考可选。不会改变当前任务。继续？",parent=win):return
        candidate=select_version(job,row,confirmed=True)
        from .algorithm_compare_ui import open_comparison
        open_comparison(win,job,candidate)
    def backup():
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".json")
        if p:write_json(Path(p),job);status.set("已备份当前任务："+p)
    for title,fn in (("添加算法库",add),("清空目录",clear),("刷新",refresh),("导出目录",export)):
        ttk.Button(bar,text=title,command=lambda fn=fn:safe(fn)).pack(side="left",padx=3)
    actions=ttk.Frame(win,padding=(16,4));actions.pack(fill="x")
    for title,fn in (("导入版本",import_version),("导出版本",export_version),("备份当前任务",backup),("另存候选任务",lambda:save_task("candidate")),("另存基线任务",lambda:save_task("baseline")),("恢复内置运行",rollback)):
        ttk.Button(actions,text=title,command=lambda fn=fn:safe(fn)).pack(side="left",padx=3)
    ttk.Button(actions,text="比较所选算法",command=lambda:safe(compare_selected)).pack(side="left",padx=3)
    if on_switch is not None:
        switches=ttk.Frame(win,padding=(16,4));switches.pack(fill="x")
        ttk.Button(switches,text="备份并切换",style="Accent.TButton",command=lambda:safe(switch_current)).pack(side="left",padx=3)
        ttk.Button(switches,text="从备份回滚",command=lambda:safe(restore_backup)).pack(side="left",padx=3)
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

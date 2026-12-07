"""Explicit candidate preview, workspace export, sandboxed calibration and holdout."""
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
import queue,threading
from datetime import datetime
from pathlib import Path
from .source_studio import EXAMPLE,create_workspace,calibrate_source,test_source
from .source_advisor import suggest_source,source_prompt
from .source_loop import run_loop

def open_source_studio(parent,job):
    if job["assay"] not in ("transwell","colony"):raise ValueError("源码试验仅支持Transwell和克隆形成")
    win=tk.Toplevel(parent);win.title("AI Algorithm Studio · 候选源码");win.geometry("1000x780");win.minsize(760,580)
    ttk.Label(win,text="AI Algorithm Studio",style="Title.TLabel",padding=12).pack(anchor="w")
    ttk.Label(win,text="候选源码只在独立 Docker Linux 容器运行；需要用户自行安装 Docker 并构建可信镜像。容器不是绝对安全隔离。",wraplength=930,padding=(12,0,12,6)).pack(anchor="w")
    ttk.Label(win,text="识别问题（仅校准数据，不含身份信息、组间预期或测试答案）",padding=(12,3)).pack(anchor="w")
    problem=tk.Text(win,height=3,wrap="word");problem.pack(fill="x",padx=12)
    ttk.Label(win,text="候选源码 · 审阅后保存为独立工作区",padding=(12,5)).pack(anchor="w")
    editor=tk.Text(win,wrap="none",height=16,font=("Consolas",10));editor.pack(fill="both",expand=True,padx=12);editor.insert("1.0",EXAMPLE)
    image=tk.StringVar();row=ttk.Frame(win,padding=12);row.pack(fill="x")
    ttk.Label(row,text="本地可信镜像 ID (sha256:...)").pack(side="left");ttk.Entry(row,textvariable=image).pack(side="left",fill="x",expand=True,padx=5)
    status=tk.StringVar(value="源码尚未验证，示例不是新AI算法。");ttk.Label(win,textvariable=status,wraplength=930,padding=10).pack(fill="x")
    q=queue.Queue();state={"busy":False,"reason":"","cancel":threading.Event()}
    def work(fn,kind):
        if state["busy"]:return
        state["busy"]=True;status.set("执行："+kind)
        def target():
            try:q.put((kind,fn(),None))
            except Exception as ex:q.put((kind,None,str(ex)))
        threading.Thread(target=target,daemon=True).start()
    def ask():
        if state["busy"]:return
        images=filedialog.askopenfilenames(parent=win,title="最多两张去标识化校准预览",filetypes=[("PNG/JPEG","*.png *.jpg *.jpeg")])
        if len(images)>2:raise ValueError("最多两张")
        if not messagebox.askyesno("Codex源码建议","调用已登录的本机Codex CLI，将发送说明及选定校准预览。可能消耗额度；只读CLI不是完整安全隔离。确认内容获准外发且无敏感数据？",parent=win):return
        desc=problem.get("1.0","end").strip()
        work(lambda:suggest_source(desc,images,consent=True),"Codex源码建议")
    def export_prompt():
        path=filedialog.asksaveasfilename(parent=win,defaultextension=".txt")
        if path:
            with Path(path).open("x",encoding="utf-8") as fp:fp.write(source_prompt(problem.get("1.0","end").strip()))
            status.set("已导出提示词，可交给其他AI；返回代码仅作为候选。")
    def import_source():
        path=filedialog.askopenfilename(parent=win,filetypes=[("Python source","*.py")])
        if path:
            from .source_studio import inspect_source
            if Path(path).stat().st_size>24000:raise ValueError("源码超限")
            s=Path(path).read_text(encoding="utf-8");inspect_source(s)
            editor.delete("1.0","end");editor.insert("1.0",s);state["reason"]="Imported candidate";status.set("已载入待审查源码，未执行。")
    def save():
        folder=filedialog.askdirectory(parent=win,title="选择候选工作区父目录")
        if folder:
            dest=Path(folder)/datetime.now().strftime("candidate_%Y%m%d_%H%M%S_%f")
            create_workspace(dest,editor.get("1.0","end-1c"),state["reason"]);status.set("已保存源码快照："+str(dest))
    def calibration():
        if state["busy"]:return
        folder=filedialog.askdirectory(parent=win,title="选择已保存、人工审阅的候选工作区")
        if not folder:return
        ref=filedialog.askopenfilename(parent=win,title="校准/独立测试参考CSV",filetypes=[("CSV","*.csv")])
        if not ref:return
        dest=filedialog.askdirectory(parent=win,title="选择试验输出父目录")
        if not dest:return
        if not messagebox.askyesno("执行候选源码","仅在你信任的隔离环境、可信本地镜像中运行已审阅代码。当前阶段最多30个视野、单图4M像素。继续？",parent=win):return
        out=Path(dest)/datetime.now().strftime("source_trial_%Y%m%d_%H%M%S_%f");ident=image.get().strip()
        work(lambda:(calibrate_source(job,ref,folder,out,ident),str(out)),"源码校准")
    def iterate():
        if state["busy"]:return
        ref=filedialog.askopenfilename(parent=win,title="校准/独立测试参考CSV",filetypes=[("CSV","*.csv")])
        if not ref:return
        dest=filedialog.askdirectory(parent=win,title="选择迭代输出父目录")
        if not dest:return
        if not messagebox.askyesno("高级自动源码迭代","执行编辑区初始源码，最多请求Codex两次修订。仅发送候选源码、问题说明及校准集汇总误差；不自动发送图像。确认源码和描述可外发。后续AI源码未经逐轮人工审阅，将在可信Docker环境运行；不是绝对安全。仅在隔离测试电脑启用。可能消耗订阅额度。继续？",parent=win):return
        s=editor.get("1.0","end-1c");desc=problem.get("1.0","end").strip();ident=image.get().strip()
        out=Path(dest)/datetime.now().strftime("source_loop_%Y%m%d_%H%M%S_%f");state["cancel"].clear()
        work(lambda:(run_loop(job,ref,s,out,ident,desc,rounds=3,consent=True,cancel=state["cancel"],progress=lambda m:q.put(("进度",m,None))),str(out)),"自动源码迭代")
    def holdout():
        if state["busy"]:return
        path=filedialog.askdirectory(parent=win,title="选择锁定的源码试验目录")
        if path and messagebox.askyesno("独立测试","使用锁定源码与镜像，仅一次尝试。不要用测试结果继续调参。确认运行？",parent=win):
            work(lambda:(test_source(path),path),"源码独立测试")
    def safe(fn):
        if state["busy"]:return
        try:fn()
        except Exception as ex:messagebox.showerror("源码实验室",str(ex),parent=win)
    buttons=ttk.Frame(win,padding=10);buttons.pack(fill="x")
    for title,fn in (("Codex生成候选",ask),("导出提示词",export_prompt),("导入源码",import_source),("保存候选工作区",save),("容器校准",calibration),("独立测试",holdout)):
        ttk.Button(buttons,text=title,command=lambda fn=fn:safe(fn)).pack(side="left",padx=3)
    more=ttk.Frame(win,padding=(10,0,10,8));more.pack(fill="x")
    ttk.Button(more,text="自动源码迭代（最多3候选）",command=lambda:safe(iterate)).pack(side="left",padx=3)
    ttk.Button(more,text="停止后续迭代",command=lambda:state["cancel"].set()).pack(side="left",padx=3)
    def poll():
        try:
            kind,r,err=q.get_nowait()
            if kind=="进度":status.set(r);win.after(100,poll);return
            state["busy"]=False
            if err:status.set("失败："+err)
            elif kind=="Codex源码建议":
                editor.delete("1.0","end");editor.insert("1.0",r["source"]);state["reason"]=r["reason"];status.set("待审查候选："+r["reason"])
            elif kind=="自动源码迭代":
                m,out=r;status.set("迭代结束：%s；Codex调用 %d 次；%s"%(m["status"],m["remote_calls"],out))
                if m["status"]=="locked_not_tested":
                    editor.delete("1.0","end");editor.insert("1.0",(Path(out)/"candidate.py").read_text(encoding="utf-8"))
                    state["reason"]="Locked candidate; independent test and review required"
            else:
                m,out=r;status.set("F1 基线 %.3f → 候选 %.3f；%s；%s"%(m["baseline"]["metrics"]["object_f1"],m["candidate"]["metrics"]["object_f1"],m["status"],out))
        except queue.Empty:pass
        win.after(100,poll)
    def close():
        if not state["busy"]:win.destroy()
        else:messagebox.showinfo("任务运行中","任务结束后关闭",parent=win)
    win.protocol("WM_DELETE_WINDOW",close);win.after(100,poll)

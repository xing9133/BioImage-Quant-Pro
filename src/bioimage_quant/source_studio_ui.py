"""Explicit candidate preview, workspace export, sandboxed calibration and holdout."""
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
import queue,threading
from datetime import datetime
from pathlib import Path
from .source_studio import EXAMPLE,create_workspace,calibrate_source,test_source
from .source_advisor import suggest_source,source_prompt,api_source
from .source_loop import run_loop

def open_source_studio(parent,job):
    from .source_nuclear import SOURCE_ASSAYS,SPECIAL_ASSAYS,source_contract
    if job["assay"] not in SOURCE_ASSAYS:raise ValueError("当前实验暂不支持源码优化")
    from .usage_history import UsageHistory
    history=UsageHistory()
    win=tk.Toplevel(parent);win.title("AI Algorithm Studio · 候选源码");win.geometry("1000x780");win.minsize(760,580)
    ttk.Label(win,text="AI Algorithm Studio",style="Title.TLabel",padding=12).pack(anchor="w")
    ttk.Label(win,text="候选源码只在独立 Docker Linux 容器运行；需要用户自行安装 Docker 并构建可信镜像。容器不是绝对安全隔离。",wraplength=930,padding=(12,0,12,6)).pack(anchor="w")
    ttk.Label(win,text="识别问题（仅校准数据，不含身份信息、组间预期或测试答案）",padding=(12,3)).pack(anchor="w")
    problem=tk.Text(win,height=3,wrap="word");problem.pack(fill="x",padx=12)
    ttk.Label(win,text="候选源码 · 审阅后保存为独立工作区",padding=(12,5)).pack(anchor="w")
    editor=tk.Text(win,wrap="none",height=16,font=("Consolas",10));editor.pack(fill="both",expand=True,padx=12);editor.insert("1.0",source_contract(job["assay"])[1] if job["assay"] in SPECIAL_ASSAYS else EXAMPLE)
    image=tk.StringVar();row=ttk.Frame(win,padding=12);row.pack(fill="x")
    ttk.Label(row,text="本地可信镜像 ID (sha256:...)").pack(side="left");ttk.Entry(row,textvariable=image).pack(side="left",fill="x",expand=True,padx=5)
    provider=tk.StringVar(value="codex");model=tk.StringVar(value="deepseek-flash");base_url=tk.StringVar();visual=tk.BooleanVar(value=False)
    rounds=tk.StringVar(value="5");minutes=tk.StringVar(value="20");timeout=tk.StringVar(value="180");early=tk.BooleanVar(value=True);f1=tk.StringVar(value=".90");dice=tk.StringVar(value=".90")
    settings=ttk.LabelFrame(win,text="AI 引擎与用户预算",padding=6);settings.pack(fill="x",padx=12)
    for label,var,col in (("模型",model,2),("候选总数",rounds,4),("总预算分钟（0不限）",minutes,6)):
        ttk.Label(settings,text=label).grid(row=0,column=col,sticky="w");ttk.Entry(settings,textvariable=var,width=17 if col==2 else 6).grid(row=0,column=col+1,padx=4)
    ttk.Label(settings,text="引擎").grid(row=0,column=0);ttk.Combobox(settings,textvariable=provider,values=["codex","openai","deepseek","compatible"],state="readonly",width=10).grid(row=0,column=1,padx=4)
    for label,var,col in (("请求超时秒",timeout,0),("目标组织Dice" if job["assay"] in ("ihc","masson","sirius_red") else "目标F1",f1,2),("目标Dice",dice,4)):
        ttk.Label(settings,text=label).grid(row=1,column=col,sticky="w");ttk.Entry(settings,textvariable=var,width=6).grid(row=1,column=col+1,padx=4)
    ttk.Checkbutton(settings,text="达标提前停止",variable=early).grid(row=1,column=6,columnspan=2,sticky="w")
    ttk.Label(settings,text="兼容API Base URL").grid(row=2,column=0,columnspan=2,sticky="w")
    ttk.Entry(settings,textvariable=base_url).grid(row=2,column=2,columnspan=4,sticky="ew",padx=4)
    ttk.Checkbutton(settings,text="自动视觉反馈（校准集）",variable=visual).grid(row=2,column=6,columnspan=2,sticky="w")
    def options():
        n=int(rounds.get());m=int(minutes.get());t=int(timeout.get());a=float(f1.get());b=float(dice.get())
        if n<1 or m<0 or not 1<=t<=1800 or not 0<a<=1 or not 0<b<=1:raise ValueError("请检查预算和目标")
        return dict(rounds=n,budget_seconds=m*60 if m else None,request_timeout=t,target_f1=a,target_dice=b,early_stop=early.get())
    def advisor():
        p,m=provider.get(),model.get().strip()
        if p=="codex":return lambda problem,**kw:history.call(p,None,lambda desc,**args:suggest_source(desc,assay=job["assay"],**args),problem,**kw)
        url=base_url.get().strip() if p=="compatible" else None
        if p=="compatible":
            from .source_advisor import compatible_endpoint
            endpoint=compatible_endpoint(url)
            if not messagebox.askyesno("第三方服务",f"API Key及授权数据将发送至 {endpoint}。请确认你信任该服务商。继续？",parent=win):return None
        key=simpledialog.askstring("用户API Key",f"{p} API Key，仅本次操作使用",show="*",parent=win)
        if not key:return None
        return lambda problem,**kw:history.call(p,m,lambda desc,**args:api_source(p,m,key,desc,base_url=url,assay=job["assay"],**args),problem,reports_usage=True,**kw)
    status=tk.StringVar(value="源码尚未验证，示例不是新AI算法。");ttk.Label(win,textvariable=status,wraplength=930,padding=10).pack(fill="x")
    usage=tk.StringVar(value="本次窗口 AI 请求：0 · Token：暂无")
    ttk.Label(win,textvariable=usage,padding=(12,0,12,4)).pack(anchor="w")
    q=queue.Queue();state={"busy":False,"reason":"","cancel":threading.Event()}
    def work(fn,kind):
        if state["busy"]:return
        from .optimization_tasks import begin,finish
        remote=kind in ("AI源码建议","自动源码迭代")
        journal=begin(job["assay"],kind,provider.get() if remote else None,options() if remote else None)
        before=history.snapshot()["attempts"]
        state["busy"]=True;status.set("执行："+kind)
        def task_usage():
            rows=history.snapshot()["rows"][before:]
            tokens=[r["total_tokens"] for r in rows if r["total_tokens"] is not None]
            return {"attempts":len(rows),"successful":sum(r["status"]=="success" for r in rows),
                    "known_total_tokens":sum(tokens) if tokens else None,"unknown_usage_calls":len(rows)-len(tokens)}
        def target():
            try:
                result=fn();summary=result[0] if isinstance(result,tuple) else result
                finish(journal,summary,usage=task_usage())
                q.put((kind,result,None))
            except Exception as ex:
                try:finish(journal,failed=True,usage=task_usage())
                except Exception:pass
                q.put((kind,None,str(ex)))
        threading.Thread(target=target,daemon=True).start()
    def ask():
        if state["busy"]:return
        images=filedialog.askopenfilenames(parent=win,title="最多两张去标识化校准预览",filetypes=[("PNG/JPEG","*.png *.jpg *.jpeg")])
        if len(images)>2:raise ValueError("最多两张")
        if not messagebox.askyesno("AI源码建议",f"调用 {provider.get()}，发送说明及选定校准预览，使用你自己的API或订阅额度。确认内容可外发？",parent=win):return
        desc=problem.get("1.0","end").strip()
        fn=advisor();t=options()["request_timeout"]
        if fn:work(lambda:fn(desc,images=images,consent=True,timeout=t),"AI源码建议")
    def export_prompt():
        path=filedialog.asksaveasfilename(parent=win,defaultextension=".txt")
        if path:
            with Path(path).open("x",encoding="utf-8") as fp:fp.write(source_prompt(problem.get("1.0","end").strip(),job["assay"]))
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
            create_workspace(dest,editor.get("1.0","end-1c"),state["reason"],job["assay"]);status.set("已保存源码快照："+str(dest))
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
        opt=options();n=opt["rounds"]
        if not messagebox.askyesno("高级自动源码迭代",f"执行初始源码，最多 {n-1} 次 {provider.get()} 修订，使用你自己的额度。仅发送源码、说明、校准汇总误差。后续源码未经逐轮审核，仅在可信隔离环境运行。确认继续？",parent=win):return
        vis=visual.get() and n>1
        if vis and not messagebox.askyesno("自动视觉反馈授权","每轮可能自动发送最差校准视野的原图、叠加图及误差图组合。请确认本次全部校准图像均已去标识化、允许外发；独立测试图像不会发送。文字可能印在像素中，软件不能自动识别全部敏感信息。继续？",parent=win):return
        fn=advisor() if n>1 else None
        if n>1 and fn is None:return
        s=editor.get("1.0","end-1c");desc=problem.get("1.0","end").strip();ident=image.get().strip()
        out=Path(dest)/datetime.now().strftime("source_loop_%Y%m%d_%H%M%S_%f");state["cancel"].clear()
        def revise(src,feedback,t):return fn(desc,consent=True,previous=src,feedback=feedback,timeout=t)
        def revise_visual(src,feedback,t,images):return fn(desc,consent=True,previous=src,feedback=feedback,timeout=t,images=images)
        work(lambda:(run_loop(job,ref,s,out,ident,desc,consent=True,revise=revise,visual_consent=vis,revise_visual=revise_visual,cancel=state["cancel"],progress=lambda m:q.put(("进度",m,None)),**opt),str(out)),"自动源码迭代")
    def holdout():
        if state["busy"]:return
        path=filedialog.askdirectory(parent=win,title="选择锁定的源码试验目录")
        if path and messagebox.askyesno("独立测试","使用锁定源码与镜像，仅一次尝试。不要用测试结果继续调参。确认运行？",parent=win):
            work(lambda:(test_source(path),path),"源码独立测试")
    def feedback_csv():
        from .feedback_library import export_reference
        lib=filedialog.askdirectory(parent=win,title="选择人工校正校准库")
        if not lib:return
        test=filedialog.askopenfilename(parent=win,title="选择独立人工参考CSV（仅test行）",filetypes=[("CSV","*.csv")])
        if not test:return
        out=filedialog.asksaveasfilename(parent=win,defaultextension=".csv")
        if out:status.set("已生成校准/独立测试CSV，共 %d 个视野：%s"%(export_reference(job,lib,test,out),out))
    def register():
        from .source_registry import register_source
        trial=filedialog.askdirectory(parent=win,title="选择完成独立测试的源码目录")
        if not trial:return
        registry=filedialog.askdirectory(parent=win,title="选择本地源码算法库")
        if not registry:return
        name=simpledialog.askstring("算法名称","名称（最多120字符）",parent=win)
        reviewer=simpledialog.askstring("审核人","审核人（仅本地记录）",parent=win)
        if not name or not reviewer:return
        if not messagebox.askyesno("注册候选","确认已经人工审查锁定源码、独立测试报告和逐图误差？注册不等于通用准确性或安全认证。",parent=win):return
        status.set("已注册本地候选："+str(register_source(trial,registry,name,reviewer,confirmed=True)))
    def export_version(choice):
        from .source_registry import export_source_job
        path=filedialog.askopenfilename(parent=win,title="选择注册源码 JSON",filetypes=[("JSON","*.json")])
        if not path:return
        out=filedialog.asksaveasfilename(parent=win,title="另存任务",defaultextension=".json")
        if out:export_source_job(path,job,out,choice);status.set("已另存任务，请从主工作台打开："+out)
    def safe(fn):
        if state["busy"]:return
        try:fn()
        except Exception as ex:messagebox.showerror("源码实验室",str(ex),parent=win)
    buttons=ttk.Frame(win,padding=10);buttons.pack(fill="x")
    for title,fn in (("AI生成候选",ask),("导出提示词",export_prompt),("导入源码",import_source),("保存候选工作区",save),("容器校准",calibration),("独立测试",holdout)):
        ttk.Button(buttons,text=title,command=lambda fn=fn:safe(fn)).pack(side="left",padx=3)
    more=ttk.Frame(win,padding=(10,0,10,8));more.pack(fill="x")
    ttk.Button(more,text="自动源码迭代（用户预算）",command=lambda:safe(iterate)).pack(side="left",padx=3)
    ttk.Button(more,text="停止后续迭代",command=lambda:state["cancel"].set()).pack(side="left",padx=3)
    registry_bar=ttk.Frame(win,padding=(10,0,10,8));registry_bar.pack(fill="x")
    for title,fn in (("生成反馈校准CSV",feedback_csv),("注册审核后源码",register),("导出自定义算法任务",lambda:export_version("candidate")),("回滚原始算法任务",lambda:export_version("baseline"))):
        ttk.Button(registry_bar,text=title,command=lambda f=fn:safe(f)).pack(side="left",padx=3)
    def export_usage():
        out=filedialog.asksaveasfilename(parent=win,defaultextension=".json",title="另存本窗口AI调用历史")
        if out:history.export(out);status.set("已导出调用历史："+out)
    ttk.Button(more,text="导出AI用量",command=lambda:safe(export_usage)).pack(side="left",padx=3)
    def poll():
        report=history.snapshot();known=report["known_total_tokens"]
        usage.set("本次窗口 AI 请求：%d · 已报告 Token：%s · 未报告用量请求：%d"%(report["attempts"],known if known is not None else "未知",report["unknown_usage_calls"]))
        try:
            kind,r,err=q.get_nowait()
            if kind=="进度":status.set(r);win.after(100,poll);return
            state["busy"]=False
            if err:status.set("失败："+err)
            elif kind=="AI源码建议":
                editor.delete("1.0","end");editor.insert("1.0",r["source"]);state["reason"]=r["reason"];status.set("待审查候选："+r["reason"])
            elif kind=="自动源码迭代":
                m,out=r;status.set("迭代结束：%s；AI调用 %d 次；%s"%(m["status"],m["remote_calls"],out))
                if m["status"]=="locked_not_tested":
                    editor.delete("1.0","end");editor.insert("1.0",(Path(out)/"candidate.py").read_text(encoding="utf-8"))
                    state["reason"]="Locked candidate; independent test and review required"
            else:
                m,out=r;b=m["baseline"]["metrics"];c=m["candidate"]["metrics"]
                msg="F1 基线 %.3f → 候选 %.3f"%(b["object_f1"],c["object_f1"])
                if "tissue_dice" in c:msg="阳性Dice %.3f → %.3f；固定组织Dice %.3f；阳性面积比例误差 %.2f → %.2f 百分点"%(b["dice"],c["dice"],c["tissue_dice"],b["absolute_positive_fraction_error_pp"],c["absolute_positive_fraction_error_pp"])
                if "absolute_puncta_area_error_px2" in c:msg+="；斑点面积误差 %.2f → %.2f px²"%(b["absolute_puncta_area_error_px2"],c["absolute_puncta_area_error_px2"])
                if "instance_cldice" in c:msg+="；实例clDice %.3f → %.3f；胞体Dice %.3f → %.3f"%(b["instance_cldice"],c["instance_cldice"],b["instance_soma_dice"],c["instance_soma_dice"])
                if "cldice" in c:msg+="；clDice %.3f → %.3f；长度绝对误差 %.2f → %.2f px"%(b["cldice"],c["cldice"],b["absolute_skeleton_length_error_px"],c["absolute_skeleton_length_error_px"])
                status.set(msg+"；"+m["status"]+"；"+out)
        except queue.Empty:pass
        win.after(100,poll)
    def close():
        if not state["busy"]:win.destroy()
        else:messagebox.showinfo("任务运行中","任务结束后关闭",parent=win)
    win.protocol("WM_DELETE_WINDOW",close);win.after(100,poll)

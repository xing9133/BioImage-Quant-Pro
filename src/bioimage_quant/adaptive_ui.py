"""Local calibration plus explicitly authorized remote visual advice."""
import json,queue,threading
from pathlib import Path
from datetime import datetime
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
from .adaptive import calibrate_only,test_locked,default_proposals,parse_proposals
from .recipe_registry import save_version,export_job
from .ai_advisor import request_proposals,prompt_for
from . import codex_bridge

def open_adaptive(parent,job):
    if job["assay"] not in ("transwell","colony"):raise ValueError("当前自适应校准支持Transwell和克隆形成")
    win=tk.Toplevel(parent);win.title("AI 自适应算法实验室");win.geometry("900x720")
    base=job["settings"].get("parameters",{});q=queue.Queue();state={"busy":False}
    top=ttk.Frame(win,padding=14);top.pack(fill="x")
    ttk.Label(top,text="算法候选 → 校准 → 独立测试",style="Title.TLabel").pack(anchor="w")
    ttk.Label(top,text="首轮可用AI候选，后续最多两轮本地搜索；仅校准集评分，不执行源码。",wraplength=820).pack(anchor="w")
    provider=tk.StringVar(value="codex");model=tk.StringVar(value="deepseek-flash")
    bar=ttk.Frame(win,padding=10);bar.pack(fill="x")
    ttk.Combobox(bar,textvariable=provider,values=["deepseek","openai","codex"],state="readonly",width=12).pack(side="left")
    ttk.Label(bar,text="模型").pack(side="left",padx=6);ttk.Entry(bar,textvariable=model,width=24).pack(side="left")
    rounds=tk.StringVar(value="2");ttk.Label(bar,text="本地搜索轮数").pack(side="left",padx=6);ttk.Combobox(bar,textvariable=rounds,values=["1","2","3"],state="readonly",width=3).pack(side="left")
    ttk.Label(win,text="识别问题（不要填写患者信息或期望组间趋势）",padding=(12,5)).pack(anchor="w")
    problem=tk.Text(win,height=3,wrap="word");problem.pack(fill="x",padx=12)
    ttk.Label(win,text="候选配置（可编辑JSON，也可导入其他AI生成的配置）",padding=(12,5)).pack(anchor="w")
    editor=tk.Text(win,height=15,wrap="none");editor.pack(fill="both",expand=True,padx=12)
    status=tk.StringVar(value="默认离线候选；外部请求须明确同意。")
    ttk.Label(win,textvariable=status,wraplength=840,padding=10).pack(fill="x")
    buttons=ttk.Frame(win,padding=10);buttons.pack(fill="x")
    def set_recipes(x):editor.delete("1.0","end");editor.insert("1.0",json.dumps(x,ensure_ascii=False,indent=2))
    def run_worker(fn,kind):
        if state["busy"]:return
        state["busy"]=True;status.set("正在执行 "+kind)
        def work():
            try:q.put((kind,fn(),None))
            except Exception as ex:q.put((kind,None,str(ex)))
        threading.Thread(target=work,daemon=True).start()
    def ai():
        if state["busy"]:return
        images=filedialog.askopenfilenames(parent=win,title="选择最多两张已去标识化校准预览（取消=仅文本）",filetypes=[("PNG/JPEG","*.png *.jpg *.jpeg")])
        if len(images)>2:raise ValueError("最多两张")
        if not messagebox.askyesno("外部AI传输授权",f"将向 {provider.get()} 官方API发送问题说明、允许的参数和 {len(images)} 张所选预览。请确认无患者信息、无未获授权实验数据、无测试集图片。可能产生API费用。继续？",parent=win):return
        if provider.get()=="codex":
            if not messagebox.askyesno("Codex 本地代理","调用本机已安装的官方 Codex CLI，以只读模式运行；此模式不是完整安全隔离。请勿在含敏感信息的用户环境使用。登录请先在终端运行 codex login。继续？",parent=win):return
            desc=problem.get("1.0","end").strip()
            run_worker(lambda:codex_bridge.advise(base,desc,images,consent=True),"AI候选");return
        key=simpledialog.askstring("API Key","仅本次使用，不保存",show="*",parent=win)
        if not key:return
        p,m,desc=provider.get(),model.get(),problem.get("1.0","end").strip()
        run_worker(lambda:request_proposals(p,m,key,base,desc,images,consent=True),"AI候选")
    def check_codex():
        run_worker(codex_bridge.status,"Codex登录状态")
    def export_prompt():
        if state["busy"]:return
        p=filedialog.asksaveasfilename(parent=win,defaultextension=".txt")
        if p:
            with Path(p).open("x",encoding="utf-8") as fp:fp.write(prompt_for(base,problem.get("1.0","end").strip()))
            status.set("已导出提示词，可自行交给Codex或ChatGPT；软件不会自动执行代码。")
    def local():
        if state["busy"]:return
        recipes=json.loads(editor.get("1.0","end"));parse_proposals(recipes,base)
        ref=filedialog.askopenfilename(parent=win,title="选择校准/独立测试参考CSV",filetypes=[("CSV","*.csv")])
        if not ref:return
        dest=filedialog.askdirectory(parent=win,title="选择校准记录输出目录")
        if not dest:return
        out=Path(dest)/datetime.now().strftime("calibration_%Y%m%d_%H%M%S_%f")
        n=int(rounds.get());run_worker(lambda:(calibrate_only(job,ref,recipes,out,rounds=n),str(out)),"本地校准")
    def independent_test():
        if state["busy"]:return
        folder=filedialog.askdirectory(parent=win,title="选择已锁定校准目录")
        if folder and messagebox.askyesno("独立测试","本目录只允许尝试一次独立测试；后续优化需新的未使用测试集。继续？",parent=win):
            run_worker(lambda:(test_locked(folder),folder),"独立测试")
    def archive():
        if state["busy"]:return
        folder=filedialog.askdirectory(parent=win,title="选择已完成独立测试的目录")
        if not folder:return
        registry=filedialog.askdirectory(parent=win,title="选择算法版本库目录")
        if registry:status.set("已保存待审核候选："+str(save_version(folder,registry)))
    def restore(choice):
        if state["busy"]:return
        path=filedialog.askopenfilename(parent=win,title="选择版本 JSON",filetypes=[("JSON","*.json")])
        if not path:return
        out=filedialog.asksaveasfilename(parent=win,title="另存任务",defaultextension=".json")
        if out:export_job(path,job,out,choice);status.set("已另存任务；请在主工作台打开并复核："+out)
    def safe(fn):
        try:fn()
        except Exception as ex:messagebox.showerror("算法实验室",str(ex),parent=win)
    for title,fn in (("离线候选",lambda:set_recipes(default_proposals(base))),("导出Codex/ChatGPT提示词",export_prompt),("AI视觉建议",ai),("Codex登录状态",check_codex),("校准并锁定",local),("独立测试",independent_test)):
        ttk.Button(buttons,text=title,command=lambda f=fn:safe(f)).pack(side="left",padx=3)
    def open_studio():
        if state["busy"]:return
        from .source_studio_ui import open_source_studio
        open_source_studio(win,job)
    versions=ttk.Frame(win,padding=(10,0,10,8));versions.pack(fill="x")
    for title,fn in (("保存候选版本",archive),("导出候选任务",lambda:restore("candidate")),("回滚基线任务",lambda:restore("baseline")),("高级源码开发",lambda:open_studio())):
        ttk.Button(versions,text=title,command=lambda f=fn:safe(f)).pack(side="left",padx=3)
    def poll():
        try:
            kind,res,err=q.get_nowait();state["busy"]=False
            if err:status.set("失败："+err)
            elif kind=="AI候选":set_recipes(res);status.set("候选已通过结构检查；尚未验证准确性。")
            elif kind=="Codex登录状态":status.set({"chatgpt":"Codex报告已通过ChatGPT登录；实际推理额度仍需验证。","other_auth":"Codex已登录其他认证方式；请在终端切换ChatGPT登录。","not_logged_in":"未登录；请在终端运行 codex login。"}[res])
            elif kind=="本地校准":
                r,out=res;k=r["objective"];winner=next(x for x in r["candidates"] if x["id"]==r["selected_id"])
                status.set(f"锁定候选 {r['selected_id']}：校准 {r['candidates'][0]['metrics'][k]:.3f} → {winner['metrics'][k]:.3f}；尚未测试。目录：{out}")
            else:
                r,out=res;k=r["objective"];status.set(f"候选 {r['selected_id']}：校准 {r['calibration_baseline'][k]:.3f} → {r['calibration_candidate'][k]:.3f}；测试 {r['test_baseline']['metrics'][k]:.3f} → {r['test_candidate']['metrics'][k]:.3f}。需人工审查。输出：{out}")
        except queue.Empty:pass
        win.after(100,poll)
    def close():
        if not state["busy"]:win.destroy()
        else:messagebox.showinfo("任务运行中","当前任务结束后关闭。",parent=win)
    win.protocol("WM_DELETE_WINDOW",close);set_recipes(default_proposals(base));win.after(100,poll)

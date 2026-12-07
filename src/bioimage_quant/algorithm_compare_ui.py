"""Synchronized local comparison viewer, using separate immutable output bundles."""
import json,queue,threading
from pathlib import Path
from datetime import datetime
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from PIL import Image,ImageTk
from .algorithm_compare import compare_jobs,SUPPORTED
from .viewport import viewport

def open_comparison(parent,job,candidate):
    if job["assay"] not in SUPPORTED:raise ValueError("该实验暂不支持分割对照")
    win=tk.Toplevel(parent);win.title("算法效果对比工作台");win.geometry("1280x780");win.minsize(950,600)
    ttk.Label(win,text="算法效果对比 · 同一原图 / A / B",style="Title.TLabel",padding=12).pack(anchor="w")
    bar=ttk.Frame(win,padding=8);bar.pack(fill="x")
    status=tk.StringVar(value="A 为当前算法；B 为所选版本。未运行。")
    field=tk.StringVar();mode=tk.StringVar(value="分割叠加")
    q=queue.Queue();state={"busy":False,"out":None,"rows":[],"images":[],"photos":[],"zoom":1.,"pan":[0.,0.],"drag":None}
    chooser=ttk.Combobox(bar,textvariable=field,state="readonly",width=18);chooser.pack(side="left",padx=4)
    view=ttk.Combobox(bar,textvariable=mode,values=["分割叠加","差异图","参考误差图","双通道合并"],state="readonly",width=14);view.pack(side="left",padx=4)
    panel=ttk.Frame(win,padding=8);panel.pack(fill="both",expand=True)
    panel.rowconfigure(1,weight=1);canvases=[];titles=[]
    for i,name in enumerate(("原始主通道","算法 A","算法 B")):
        panel.columnconfigure(i,weight=1,uniform="comparison")
        title=ttk.Label(panel,text=name);title.grid(row=0,column=i,pady=4);titles.append(title)
        c=tk.Canvas(panel,bg="#182431",highlightthickness=0);c.grid(row=1,column=i,sticky="nsew",padx=3);canvases.append(c)
    text=tk.Text(win,height=8,wrap="word",state="disabled");text.pack(fill="x",padx=10,pady=4)
    ttk.Label(win,textvariable=status,padding=8,wraplength=1100).pack(fill="x")
    def info(s):
        text.configure(state="normal");text.delete("1.0","end");text.insert("1.0",s);text.configure(state="disabled")
    def render(*args):
        state["photos"]=[]
        for c,img in zip(canvases,state["images"]):
            c.delete("all")
            w,h=img.size;cw,ch=max(1,c.winfo_width()),max(1,c.winfo_height())
            v=viewport(w,h,cw,ch,state["zoom"],state["pan"])
            crop=v.crop(cw,ch)
            if not crop:continue
            l,t,r,b=crop;size=(max(1,round((r-l)*v.scale)),max(1,round((b-t)*v.scale)))
            photo=ImageTk.PhotoImage(img.resize(size,Image.Resampling.NEAREST,box=crop))
            state["photos"].append(photo);c.create_image(v.x+l*v.scale,v.y+t*v.scale,image=photo,anchor="nw")
    def fit():
        state.update(zoom=1.,pan=[0.,0.]);render()
    def zoom(f):
        state["zoom"]=max(1.,min(16.,state["zoom"]*f));render()
    def start_drag(e):state["drag"]=(e.x,e.y)
    def move(e):
        if state["drag"] is None:return
        x,y=state["drag"];state["pan"][0]+=e.x-x;state["pan"][1]+=e.y-y;state["drag"]=(e.x,e.y);render()
    for c in canvases:
        c.bind("<Configure>",render);c.bind("<MouseWheel>",lambda e:zoom(1.25 if e.delta>0 else .8))
        c.bind("<Button-4>",lambda e:zoom(1.25));c.bind("<Button-5>",lambda e:zoom(.8))
        c.bind("<ButtonPress-1>",start_drag);c.bind("<B1-Motion>",move);c.bind("<ButtonRelease-1>",lambda e:state.update(drag=None))
    def display(*args):
        if not state["rows"] or chooser.current()<0:return
        row=state["rows"][chooser.current()];case=f"case_{row['case']:05d}";out=state["out"];folder=out/case
        paths=[folder/"original.png",out/"a"/case/"overlay.png",out/"b"/case/"overlay.png"]
        names=["原始主通道","算法 A","算法 B"]
        if mode.get()=="差异图":
            paths[2]=folder/"difference.png";names[2]="绿=共同 · 橙=A独有 · 红=B独有"
        elif mode.get()=="参考误差图":
            if "reference" not in row:status.set("未提供独立参考；不能显示真实误差");return
            paths[1:]=[folder/"a_reference_errors.png",folder/"b_reference_errors.png"]
            names[1:]=["A参考误差","B参考误差"]
        elif mode.get()=="双通道合并":
            paths[1:]=[out/"a"/case/"marker_merge_overlay.png",out/"b"/case/"marker_merge_overlay.png"]
            if not all(p.is_file() for p in paths):status.set("该实验无双通道合并图");return
        state["images"]=[]
        for p in paths:
            with Image.open(p) as im:state["images"].append(im.convert("RGB"))
        for t,n in zip(titles,names):t.configure(text=n)
        m=row["agreement"]
        lines=["A/B一致性（非准确率）：Dice %.4f | IoU %.4f"%(m["dice_agreement"],m["iou_agreement"])]
        if "object_f1_agreement" in m:lines.append("对象F1一致性 %.4f | B-A对象数 %s"%(m["object_f1_agreement"],m["count_delta"]))
        if "reference" in row:lines.append("独立主标签参考 Dice A %.4f / B %.4f；F1 A %.4f / B %.4f"%(row["reference"]["a"]["dice"],row["reference"]["b"]["dice"],row["reference"]["a"]["object_f1"],row["reference"]["b"]["object_f1"]))
        lines.extend(f"{r['metric']}: A={r['a']} | B={r['b']} | Δ={r['delta']}" for r in row["metrics"])
        info("\n".join(lines));fit()
    def run():
        if state["busy"]:return
        ref=None
        if messagebox.askyesno("独立参考","是否提供未参与算法优化的独立主实例标签CSV？无参考时只报告算法一致性。",parent=win):
            ref=filedialog.askopenfilename(parent=win,filetypes=[("CSV","*.csv")])
            if not ref:return
            if not messagebox.askyesno("参考确认","确认参考来自独立人工标注，未参与两算法的校准或优化？",parent=win):return
        custom=any(d["settings"].get(k) is not None for d in (job,candidate) for k in ("source_plugin","pair_sources"))
        if custom and not messagebox.askyesno("源码授权","允许在可信Docker中运行已注册源码？不会调用远程AI。",parent=win):return
        dest=filedialog.askdirectory(parent=win,title="选择比较输出目录")
        if not dest:return
        out=Path(dest)/datetime.now().strftime("algorithm_compare_%Y%m%d_%H%M%S_%f")
        state["busy"]=True;status.set("开始比较…")
        def worker():
            try:q.put(("done",out,compare_jobs(job,candidate,out,ref,ref is not None,custom,lambda m,i,n:q.put(("progress",f"{m.upper()} {i}/{n}")))))
            except Exception as exc:q.put(("error",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def poll():
        try:
            while True:
                event=q.get_nowait()
                if event[0]=="progress":status.set(event[1])
                elif event[0]=="error":state["busy"]=False;status.set("失败："+event[1])
                else:
                    state["busy"]=False;state["out"]=event[1];report=event[2];state["rows"]=report["rows"]
                    chooser.configure(values=[f"{r['case']} · {r['replicate']}/{r['field']}" for r in state["rows"]])
                    if state["rows"]:chooser.current(0);display()
                    status.set(f"成功配对 {len(state['rows'])}，失败 {len(report['failures'])}；{state['out']}")
        except queue.Empty:pass
        win.after(150,poll)
    for label,fn in (("开始比较",run),("放大",lambda:zoom(1.25)),("缩小",lambda:zoom(.8)),("适应窗口",fit)):
        ttk.Button(bar,text=label,command=fn).pack(side="left",padx=4)
    chooser.bind("<<ComboboxSelected>>",display);view.bind("<<ComboboxSelected>>",display)
    win.protocol("WM_DELETE_WINDOW",lambda:win.destroy() if not state["busy"] else None)
    win.after(150,poll);return win

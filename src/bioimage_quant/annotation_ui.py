"""Mouse-driven WB rectangles and manual spine polylines / points."""
from pathlib import Path
from datetime import datetime
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
import numpy as np
from PIL import Image,ImageTk,ImageDraw
from .assay_runner import load_plane,visualize
from .western_runner import run

def open_annotation(parent,assay):
    win=tk.Toplevel(parent);win.title("Western blot 定量" if assay=="western" else "树突棘人工标注");win.geometry("1080x760")
    state={"image":None,"path":None,"photo":None,"transform":None,"start":None,"pending":None,"bands":[],"ratios":[],"traces":[],"current":None}
    tool=tk.StringVar(value="band" if assay=="western" else "trace");status=tk.StringVar(value="导入原始单通道 TIFF 或灰度 PNG")
    polarity=tk.StringVar(value="dark");cal=tk.StringVar(value="0.1");kind=tk.StringVar(value="unclassified")
    bar=ttk.Frame(win,padding=8);bar.pack(fill="x")
    canvas=tk.Canvas(win,bg="#182431",highlightthickness=0);canvas.pack(fill="both",expand=True,padx=8)
    ttk.Label(win,textvariable=status,wraplength=1000,padding=8).pack(fill="x")
    def render():
        canvas.delete("all")
        a=state["image"]
        if a is None:return
        im=Image.fromarray(visualize(a,np.zeros(a.shape,np.int32)));draw=ImageDraw.Draw(im)
        for b in state["bands"]:
            draw.rectangle(b["roi"],outline="#5fdf99",width=2);draw.rectangle(b["background_roi"],outline="#efad4b",width=2);draw.text(tuple(b["roi"][:2]),b["band_id"],fill="white")
        if state["pending"]:draw.rectangle(state["pending"],outline="#5fdf99",width=2)
        for t in state["traces"]+([state["current"]] if state["current"] else []):
            pts=[tuple(p) for p in t["polyline"]]
            if len(pts)>1:draw.line(pts,fill="#5fdf99",width=2)
            for sp in t["spines"]:
                x,y=sp["point"];draw.ellipse((x-2,y-2,x+2,y+2),outline="#efad4b",width=2)
        h,w=a.shape;cw,ch=max(1,canvas.winfo_width()),max(1,canvas.winfo_height());scale=min(cw/w,ch/h);dw,dh=max(1,round(w*scale)),max(1,round(h*scale));ox,oy=(cw-dw)//2,(ch-dh)//2
        state["transform"]=(ox,oy,dw,dh,w,h);state["photo"]=ImageTk.PhotoImage(im.resize((dw,dh),Image.Resampling.NEAREST));canvas.create_image(ox,oy,image=state["photo"],anchor="nw")
    def point(e):
        if not state["transform"]:return None
        ox,oy,dw,dh,w,h=state["transform"]
        if not ox<=e.x<ox+dw or not oy<=e.y<oy+dh:return None
        return min(w-1,int((e.x-ox)*w/dw)),min(h-1,int((e.y-oy)*h/dh))
    def load():
        p=filedialog.askopenfilename(parent=win,title="原始单通道图像")
        if not p:return
        if state["path"] and not messagebox.askyesno("替换图片","将清空当前标注，继续？",parent=win):return
        a,_=load_plane(p);state.update(image=a,path=str(Path(p).resolve()),pending=None,bands=[],ratios=[],traces=[],current=None);render()
    def press(e):
        p=point(e)
        if p is None:return
        state["start"]=p
        if assay=="spines":
            if state["current"] is None:state["current"]={"segment_id":str(len(state["traces"])+1),"polyline":[],"spines":[]}
            t=state["current"]
            if tool.get()=="trace":t["polyline"].append(list(p))
            else:t["spines"].append({"point":list(p),"class":kind.get()})
            render()
    def release(e):
        if assay!="western":return
        p=point(e);q=state["start"];state["start"]=None
        if p is None or q is None:return
        box=[min(p[0],q[0]),min(p[1],q[1]),max(p[0],q[0])+1,max(p[1],q[1])+1]
        if tool.get()=="band":state["pending"]=box;tool.set("background");status.set("拖出该条带附近的背景矩形");render();return
        if state["pending"] is None:raise ValueError("请先框选条带")
        b={"roi":state["pending"],"background_roi":box}
        for k,label in [("band_id","条带唯一ID"),("lane","泳道ID"),("protein","蛋白名称"),("sample_id","生物学样本ID"),("group","实验分组")]:
            v=simpledialog.askstring("条带信息",label,parent=win)
            if not v:return
            b[k]=v
        state["bands"].append(b);state["pending"]=None;tool.set("band");status.set(f"已标注 {len(state['bands'])} 个条带");render()
    def ratio():
        ids=", ".join(b["band_id"] for b in state["bands"])
        a=simpledialog.askstring("归一化","分子条带ID（"+ids+"）",parent=win)
        if not a:return
        b=simpledialog.askstring("归一化","分母条带ID",parent=win)
        if not b:return
        state["ratios"].append({"ratio_id":str(len(state["ratios"])+1),"numerator":a,"denominator":b});status.set(f"已设置 {len(state['ratios'])} 组比值")
    def finish():
        t=state["current"]
        if not t or len(t["polyline"])<2:raise ValueError("请至少标注两个树突追踪点")
        state["traces"].append(t);state["current"]=None;tool.set("trace");status.set(f"已完成 {len(state['traces'])} 个树突段");render()
    def undo():
        if assay=="western":
            if state["pending"]:state["pending"]=None
            elif state["bands"]:
                b=state["bands"].pop();state["ratios"]=[r for r in state["ratios"] if b["band_id"] not in (r["numerator"],r["denominator"])]
            tool.set("band")
        elif state["current"]:
            t=state["current"];k="spines" if tool.get()=="spine" else "polyline"
            if t[k]:t[k].pop()
        elif state["traces"]:state["current"]=state["traces"].pop()
        render()
    def export():
        if state["path"] is None:raise ValueError("请先导入图片")
        d={"schema":1,"assay":assay,"image":state["path"]}
        if assay=="western":
            if not state["bands"] or state["pending"]:raise ValueError("请完成条带及背景框")
            d.update(bands=state["bands"],ratios=state["ratios"],polarity=polarity.get())
        else:
            if state["current"]:raise ValueError("请先完成当前树突段")
            if not state["traces"]:raise ValueError("无树突段")
            d.update(traces=state["traces"],pixel_size_um=float(cal.get()))
        p=filedialog.askdirectory(parent=win)
        if p:
            target=Path(p)/datetime.now().strftime("annotation_%Y%m%d_%H%M%S_%f")
            run(d,target);status.set("已导出 Excel、标注图及原图校验："+str(target))
    def safe(fn):
        try:fn()
        except Exception as ex:messagebox.showerror("操作失败",str(ex),parent=win)
    def button(label,fn):ttk.Button(bar,text=label,command=lambda:safe(fn)).pack(side="left",padx=3)
    button("导入原图",load)
    if assay=="western":
        ttk.Combobox(bar,textvariable=polarity,values=["dark","bright"],state="readonly",width=7).pack(side="left")
        ttk.Radiobutton(bar,text="条带框",variable=tool,value="band").pack(side="left");ttk.Radiobutton(bar,text="背景框",variable=tool,value="background").pack(side="left");button("添加归一化比值",ratio)
    else:
        ttk.Label(bar,text="μm/px").pack(side="left");ttk.Entry(bar,textvariable=cal,width=7).pack(side="left")
        ttk.Radiobutton(bar,text="树突追踪",variable=tool,value="trace").pack(side="left");ttk.Radiobutton(bar,text="树突棘标点",variable=tool,value="spine").pack(side="left")
        ttk.Combobox(bar,textvariable=kind,values=["unclassified","thin","stubby","mushroom","filopodia"],state="readonly",width=12).pack(side="left");button("完成树突段",finish)
    button("撤销",undo);button("导出结果",export)
    canvas.bind("<Configure>",lambda e:render());canvas.bind("<ButtonPress-1>",lambda e:safe(lambda:press(e)));canvas.bind("<ButtonRelease-1>",lambda e:safe(lambda:release(e)))

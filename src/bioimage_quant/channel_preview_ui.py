"""Tk multichannel display inspector. Only explicit threshold apply changes a job."""
import tkinter as tk
from tkinter import ttk,messagebox
import numpy as np
from PIL import Image,ImageTk
from .channel_preview import PALETTE,render

def open_inspector(parent,data,on_threshold=None):
    channels=data["channels"]
    win=tk.Toplevel(parent);win.title("多通道荧光预览 · 独立通道 / Merge");win.geometry("1050x720");win.minsize(760,500);win.transient(parent);win.grab_set()
    win.columnconfigure(0,weight=3);win.columnconfigure(1,weight=2);win.rowconfigure(1,weight=1)
    ttk.Label(win,text="显示范围与伪彩色仅影响观察，不改变原始强度或定量结果。通道需已空间对齐。",padding=10,wraplength=950).grid(row=0,column=0,columnspan=2,sticky="ew")
    left=ttk.Frame(win,padding=8);left.grid(row=1,column=0,sticky="nsew");left.rowconfigure(1,weight=1);left.columnconfigure(0,weight=1)
    toolbar=ttk.Frame(left);toolbar.grid(row=0,column=0,sticky="ew")
    canvas=tk.Canvas(left,bg="#101c25",highlightthickness=0);canvas.grid(row=1,column=0,sticky="nsew")
    caption=tk.StringVar();ttk.Label(left,textvariable=caption,wraplength=550).grid(row=2,column=0,sticky="ew")
    right=ttk.Frame(win,padding=10);right.grid(row=1,column=1,sticky="nsew");right.columnconfigure(0,weight=1)
    names=[str(i+1)+" · "+c["name"] for i,c in enumerate(channels)]
    selected=tk.StringVar(value=names[0]);mode=tk.StringVar(value="Merge")
    state=[{"visible":True,"color":c["color"],"lo":c["lo"],"hi":c["hi"]} for c in channels]
    photo=[None];image=[None];timer=[None]
    color=tk.StringVar();low=tk.StringVar();high=tk.StringVar();visible=tk.BooleanVar();threshold=tk.StringVar();status=tk.StringVar()
    def index():return names.index(selected.get())
    def draw_image(event=None):
        if image[0] is None:return
        w,h=max(1,canvas.winfo_width()),max(1,canvas.winfo_height())
        im=image[0];ratio=min(w/im.width,h/im.height)
        photo[0]=ImageTk.PhotoImage(im.resize((max(1,int(im.width*ratio)),max(1,int(im.height*ratio))),Image.Resampling.NEAREST))
        canvas.delete("all");canvas.create_image(w//2,h//2,image=photo[0])
    def display():
        timer[0]=None
        cfg=[dict(s) for s in state]
        if mode.get()=="单通道":
            for i,s in enumerate(cfg):s["visible"]=i==index()
        image[0]=Image.fromarray(render(channels,cfg))
        draw_image()
        caption.set("原始尺寸 "+str(data["shape"][1])+" × "+str(data["shape"][0])+" · 显示采样图；直方图使用完整有效ROI")
    def schedule():
        if timer[0] is not None:win.after_cancel(timer[0])
        timer[0]=win.after(80,display)
    def change_mode(m):mode.set(m);schedule()
    ttk.Button(toolbar,text="单通道",command=lambda:change_mode("单通道")).pack(side="left")
    ttk.Button(toolbar,text="Merge 合并",command=lambda:change_mode("Merge")).pack(side="left",padx=4)
    ttk.Label(right,text="当前通道").grid(row=0,column=0,sticky="w")
    chooser=ttk.Combobox(right,textvariable=selected,values=names,state="readonly");chooser.grid(row=1,column=0,sticky="ew",pady=5)
    ttk.Checkbutton(right,text="在合并图中显示此通道",variable=visible,command=lambda:save_display()).grid(row=2,column=0,sticky="w")
    colorbox=ttk.Combobox(right,textvariable=color,values=list(PALETTE),state="readonly");colorbox.grid(row=3,column=0,sticky="ew",pady=4)
    range_row=ttk.Frame(right);range_row.grid(row=4,column=0,sticky="ew")
    ttk.Label(range_row,text="显示下限").pack(side="left");ttk.Entry(range_row,textvariable=low,width=9).pack(side="left",padx=2)
    ttk.Label(range_row,text="上限").pack(side="left");ttk.Entry(range_row,textvariable=high,width=9).pack(side="left",padx=2)
    def save_display():
        try:
            i=index();lo,hi=float(low.get()),float(high.get())
            if not np.isfinite([lo,hi]).all() or not 0<=lo<hi<=channels[i]["limit"]:raise ValueError("显示范围超出原始位深或上下限无效")
            state[i].update(visible=visible.get(),color=color.get(),lo=lo,hi=hi);schedule()
        except Exception as exc:messagebox.showerror("显示设置",str(exc),parent=win)
    ttk.Button(right,text="应用显示设置",command=save_display).grid(row=5,column=0,sticky="ew",pady=4)
    hist=tk.Canvas(right,bg="#182431",height=190,highlightthickness=0);hist.grid(row=6,column=0,sticky="ew",pady=(12,3))
    ttk.Label(right,textvariable=status,wraplength=400).grid(row=7,column=0,sticky="ew")
    threshold_row=ttk.Frame(right);threshold_row.grid(row=8,column=0,sticky="ew",pady=8)
    ttk.Label(threshold_row,text="实际分析阈值").pack(side="left")
    threshold_entry=ttk.Entry(threshold_row,textvariable=threshold,width=10);threshold_entry.pack(side="left",padx=3)
    def apply_threshold():
        try:
            c=channels[index()]
            if on_threshold is None or not c.get("editable"):raise ValueError("该通道当前不可调整阈值")
            t=float(threshold.get())
            if not np.isfinite(t) or not 0<t<=c["limit"]:raise ValueError("阈值超出原始位深")
            on_threshold(c,t);close()
        except Exception as exc:messagebox.showerror("阈值设置",str(exc),parent=win)
    apply_btn=ttk.Button(right,text="应用实际阈值并重新预览",command=apply_threshold);apply_btn.grid(row=9,column=0,sticky="ew")
    def draw_hist(*args):
        c=channels[index()];counts=np.log1p(np.asarray(c["counts"]));upper=c["edges"][-1]
        w,h=max(100,hist.winfo_width()),max(80,hist.winfo_height());left,rightx,top,bottom=28,w-12,10,h-24
        hist.delete("all");peak=max(1.,float(counts.max()))
        for j,n in enumerate(counts):
            x=left+(rightx-left)*j/len(counts);xx=left+(rightx-left)*(j+1)/len(counts)
            hist.create_rectangle(x,bottom-float(n)/peak*(bottom-top),xx,bottom,fill="#6ba7b5",outline="")
        hist.create_text(left,bottom+12,text="0",fill="white",anchor="w")
        hist.create_text(rightx,bottom+12,text=str(int(upper)),fill="white",anchor="e")
        try:t=float(threshold.get())
        except ValueError:return
        if np.isfinite(t) and 0<=t<=upper:
            x=left+(rightx-left)*t/upper;hist.create_line(x,top,x,bottom,fill="#f5ba6b",width=2)
    def choose_threshold(event):
        c=channels[index()]
        if not c.get("editable"):return
        t=c["edges"][-1]*max(0,min(1,(event.x-28)/max(1,hist.winfo_width()-40)))
        threshold.set(str(max(1,int(round(t)))))
    def sync(*args):
        i=index();s=state[i];c=channels[i]
        color.set(s["color"]);low.set(f'{s["lo"]:g}');high.set(f'{s["hi"]:g}');visible.set(s["visible"])
        threshold.set("" if c["threshold"] is None else f'{c["threshold"]:g}')
        enabled=bool(on_threshold and c.get("editable"));threshold_entry.configure(state="normal" if enabled else "disabled");apply_btn.state(["!disabled"] if enabled else ["disabled"])
        status.set(c["dtype"]+" · ROI "+str(c["pixels"])+" 像素 · "+str(c["minimum"])+"–"+str(c["maximum"])+" · 纵轴 log(1+像素数)"+("" if enabled else " · 阈值仅供查看"))
        draw_hist();schedule()
    def reset_display():
        i=index();c=channels[i];state[i]={"visible":True,"color":c["color"],"lo":c["lo"],"hi":c["hi"]};sync()
    ttk.Button(right,text="恢复该通道显示默认值",command=reset_display).grid(row=10,column=0,sticky="ew",pady=5)
    def close():
        if timer[0] is not None:win.after_cancel(timer[0]);timer[0]=None
        win.destroy()
    chooser.bind("<<ComboboxSelected>>",sync);colorbox.bind("<<ComboboxSelected>>",lambda e:save_display())
    canvas.bind("<Configure>",draw_image);hist.bind("<Configure>",draw_hist);hist.bind("<Button-1>",choose_threshold);hist.bind("<B1-Motion>",choose_threshold)
    threshold.trace_add("write",draw_hist);win.protocol("WM_DELETE_WINDOW",close)
    sync();return win

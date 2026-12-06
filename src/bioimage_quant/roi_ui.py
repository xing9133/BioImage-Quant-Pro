"""Draw a source-coordinate rectangular analysis ROI; never changes source pixels."""
import tkinter as tk
from tkinter import ttk,messagebox
from PIL import ImageTk
from .viewport import viewport

def rectangle(a,b,shape):
    h,w=shape
    x0,x1=sorted((a[0],b[0]));y0,y1=sorted((a[1],b[1]))
    box=[max(0,x0),max(0,y0),min(w,x1+1),min(h,y1+1)]
    if box[2]-box[0]<2 or box[3]-box[1]<2:raise ValueError("ROI 至少 2×2 像素")
    return box

def open_roi(parent,image,initial,on_apply):
    win=tk.Toplevel(parent);win.title("分析区域 ROI");win.geometry("950x720");win.transient(parent);win.grab_set()
    bar=ttk.Frame(win,padding=10);bar.pack(fill="x")
    ttk.Label(bar,text="拖动矩形选择分析区域；应用后必须重新运行分析。").pack(side="left")
    canvas=tk.Canvas(win,bg="#182431",highlightthickness=0);canvas.pack(fill="both",expand=True,padx=10,pady=5)
    status=tk.StringVar();ttk.Label(win,textvariable=status,padding=8).pack(fill="x")
    s={"box":initial,"start":None,"view":None,"photo":None}
    def render():
        cw,ch=max(1,canvas.winfo_width()),max(1,canvas.winfo_height())
        v=viewport(image.width,image.height,cw,ch);s["view"]=v;canvas.delete("all")
        size=(max(1,round(v.width*v.scale)),max(1,round(v.height*v.scale)))
        s["photo"]=ImageTk.PhotoImage(image.resize(size));canvas.create_image(v.x,v.y,image=s["photo"],anchor="nw")
        if s["box"]:
            x0,y0,x1,y1=s["box"];canvas.create_rectangle(v.x+x0*v.scale,v.y+y0*v.scale,v.x+x1*v.scale,v.y+y1*v.scale,outline="#55e0c4",width=2)
            status.set(f"ROI：{x0}, {y0} — {x1}, {y1}（{(x1-x0)*(y1-y0)} px²）")
        else:status.set("整张图像（仍应用已有排除掩膜）")
    def press(ev):s["start"]=s["view"].point(ev.x,ev.y) if s["view"] else None
    def move(ev):
        if s["start"] is None:return
        p=s["view"].point(ev.x,ev.y)
        if p is None:return
        try:s["box"]=rectangle(s["start"],p,(image.height,image.width));render()
        except ValueError:pass
    def release(ev):move(ev);s["start"]=None
    def apply():
        try:on_apply(s["box"]);win.destroy()
        except Exception as ex:messagebox.showerror("ROI设置失败",str(ex),parent=win)
    def clear():s["box"]=None;render()
    ttk.Button(bar,text="清除矩形",command=clear).pack(side="right")
    ttk.Button(bar,text="应用区域",style="Accent.TButton",command=apply).pack(side="right",padx=6)
    canvas.bind("<Configure>",lambda ev:render());canvas.bind("<ButtonPress-1>",press);canvas.bind("<B1-Motion>",move);canvas.bind("<ButtonRelease-1>",release)

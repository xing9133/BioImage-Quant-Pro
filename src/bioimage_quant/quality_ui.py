"""Local reference mask comparison; read-only baseline and explicit output."""
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from pathlib import Path
from datetime import datetime
import threading,queue
from PIL import Image,ImageTk
import tifffile
from .assay_review import baseline
from .error_analysis import save_diagnostics
from .workspace import digest,write_json

def open_diagnostics(parent,folder):
    folder=Path(folder);win=tk.Toplevel(parent);win.title("参考掩膜误差分析");win.geometry("820x650")
    ttk.Label(win,text="独立参考掩膜 · 误差诊断",style="Title.TLabel",padding=12).pack(anchor="w")
    ttk.Label(win,text="绿：共同前景　橙：漏检像素　红：多检像素；分裂/合并为候选诊断。",wraplength=750).pack(anchor="w",padx=12)
    status=tk.StringVar(value="请选择与原图对齐的独立人工实例标签 TIFF")
    ttk.Label(win,textvariable=status,wraplength=750,padding=10).pack(fill="x")
    canvas=tk.Label(win,bg="#182431");canvas.pack(fill="both",expand=True,padx=12,pady=8)
    q=queue.Queue();state={"photo":None,"running":False}
    def start():
        ref=filedialog.askopenfilename(parent=win,filetypes=[("TIFF labels","*.tif *.tiff")])
        if not ref:return
        dest=filedialog.askdirectory(parent=win,title="选择独立诊断输出目录")
        if not dest:return
        target=Path(dest)/datetime.now().strftime("diagnostics_%Y%m%d_%H%M%S_%f")
        state["running"]=True;button.state(["disabled"]);status.set("正在比较独立参考与自动分割…")
        def work():
            try:
                baseline(folder)
                a=tifffile.imread(ref);b=tifffile.imread(folder/"labels.tif")
                m=save_diagnostics(target,a,b)
                write_json(target/"provenance.json",{"reference_path":str(Path(ref).resolve()),"reference_sha256":digest(Path(ref).read_bytes()),"prediction_manifest_sha256":digest((folder/"manifest.json").read_bytes())})
                q.put(("ok",m,target))
            except Exception as ex:q.put(("error",str(ex),None))
        threading.Thread(target=work,daemon=True).start()
    def poll():
        if not win.winfo_exists():return
        try:
            kind,value,target=q.get_nowait();state["running"]=False;button.state(["!disabled"])
            if kind=="error":status.set("比较失败："+value)
            else:
                m=value;status.set(f"Dice {m['dice']:.3f} | F1 {m['object_f1']:.3f} | 漏检对象 FN {m['fn']} | 多检对象 FP {m['fp']} | 分裂候选 {m['split_reference_candidates']} | 合并候选 {m['merge_prediction_candidates']}\n{target}")
                with Image.open(target/"error_map.png") as im:
                    im.thumbnail((760,400));state["photo"]=ImageTk.PhotoImage(im)
                canvas.configure(image=state["photo"])
        except queue.Empty:pass
        win.after(100,poll)
    button=ttk.Button(win,text="选择参考掩膜并输出诊断",style="Accent.TButton",command=start);button.pack(pady=10)
    def close():
        if state["running"]:messagebox.showinfo("分析中","诊断结束后关闭窗口。",parent=win)
        else:win.destroy()
    win.protocol("WM_DELETE_WINDOW",close);win.after(100,poll)

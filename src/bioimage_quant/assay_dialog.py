"""CPU assay-specific job editor; JSON remains the reproducible source of truth."""
import json,queue,threading
import tkinter as tk
from tkinter import ttk,filedialog,messagebox
from pathlib import Path
from datetime import datetime
from .assay_runner import run_job

DEFAULTS={
"transwell":{"parameters":{"threshold":.15,"min_area":20,"watershed":True,"seed_distance":8},"max_area":None,"min_circularity":None,"max_circularity":None},
"colony":{"parameters":{"threshold":.15,"min_area":100,"watershed":False},"plated_cells":None},
"scratch":{"threshold":.03,"window":15,"closing":3,"orientation":"vertical","pixel_size_um":None},
"scratch_pair":{"threshold":.03,"window":15,"closing":3,"orientation":"vertical","pixel_size_um":None},
"edu":{"nuclear_threshold":100,"positive_threshold":100,"positive_fraction":.5,"min_area":20,"seed_distance":8,"watershed":True,"pixel_size_um":None}}

def open_dialog(parent):
    win=tk.Toplevel(parent);win.title("Stage 3 常规实验 | CPU")
    win.geometry("900x650")
    assay=tk.StringVar(value="transwell");status=tk.StringVar(value="选择实验，填写设置和样本配对。所有结果未复核。")
    bar=ttk.Frame(win);bar.pack(fill="x")
    ttk.Combobox(bar,textvariable=assay,values=list(DEFAULTS),state="readonly").pack(side="left")
    text=tk.Text(win,wrap="none");text.pack(fill="both",expand=True)
    events=queue.Queue();busy=[False]
    def template():
        case={"group":"G1","replicate":"R1","field":"1","image":"REPLACE_WITH_LOCAL_PATH"}
        if assay.get()=="edu":case["signal"]="REPLACE_WITH_EDU_CHANNEL"
        if assay.get()=="scratch_pair":case.update(later="REPLACE_WITH_LATER_IMAGE",elapsed_hours=24)
        text.delete("1.0","end");text.insert("1.0",json.dumps({"schema":1,"assay":assay.get(),"settings":DEFAULTS[assay.get()],"cases":[case]},indent=2,ensure_ascii=False))
    def load():
        p=filedialog.askopenfilename(parent=win,filetypes=[("JSON","*.json")])
        if p:
            text.delete("1.0","end");text.insert("1.0",Path(p).read_text(encoding="utf-8"))
    def save():
        try:
            data=json.loads(text.get("1.0","end"));p=filedialog.asksaveasfilename(parent=win,defaultextension=".json")
            if p:
                with Path(p).open("x",encoding="utf-8") as f:json.dump(data,f,indent=2,ensure_ascii=False)
        except Exception as exc:messagebox.showerror("保存失败",str(exc),parent=win)
    def run():
        if busy[0]:return
        try:data=json.loads(text.get("1.0","end"))
        except Exception as exc:messagebox.showerror("JSON错误",str(exc),parent=win);return
        p=filedialog.askdirectory(parent=win)
        if not p:return
        target=Path(p)/datetime.now().strftime("assay_%Y%m%d_%H%M%S_%f")
        busy[0]=True;status.set("正在运行")
        def worker():
            try:
                r,f=run_job(data,target,lambda i,n:events.put(("progress",f"{i}/{n}")))
                events.put(("done",f"成功{len(r)}，失败{len(f)}；{target}"))
            except Exception as exc:events.put(("done",str(exc)))
        threading.Thread(target=worker,daemon=True).start()
    def poll():
        try:
            while True:
                k,v=events.get_nowait();status.set(v)
                if k=="done":busy[0]=False
        except queue.Empty:pass
        win.after(100,poll)
    def close():
        if not busy[0]:win.destroy()
    for name,action in [("生成模板",template),("载入任务",load),("保存任务",save),("批量运行",run)]:ttk.Button(bar,text=name,command=action).pack(side="left")
    ttk.Label(win,textvariable=status,wraplength=850).pack(fill="x")
    win.protocol("WM_DELETE_WINDOW",close);template();win.after(100,poll)

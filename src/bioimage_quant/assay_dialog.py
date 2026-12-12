"""CPU assay-specific job editor; JSON remains the reproducible source of truth."""
import json,queue,threading
import tkinter as tk
from tkinter import ttk,filedialog,messagebox,simpledialog
from pathlib import Path
from datetime import datetime
from .assay_runner import run_job
from .assay_review import open_editor

DEFAULTS={
"puncta_pair":{"threshold_a":100,"threshold_b":100,"max_distance_px":5.,"min_overlap_fraction":.1,"min_area":3,"pixel_size_um":None},
"neurite":{"threshold":100,"min_area":5,"pixel_size_um":None},
"tunel":{"nuclear_threshold":100,"positive_threshold":100,"positive_fraction":.5,"background":0.,"min_area":20,"pixel_size_um":None},
"live_dead":{"live_threshold":100,"dead_threshold":100,"positive_fraction":.2},
"masson":{"hue_low":90,"hue_high":135,"saturation_min":.25,"tissue_od_threshold":.12,"min_area":5,"pixel_size_um":None},
"sirius_red":{"hue_low":165,"hue_high":12,"saturation_min":.25,"tissue_od_threshold":.12,"min_area":5,"pixel_size_um":None},
"nissl":{"hue_low":120,"hue_high":165,"saturation_min":.25,"tissue_od_threshold":.12,"min_area":20,"watershed":True,"seed_distance":8,"pixel_size_um":None},
"sa_beta_gal":{"hue_low":80,"hue_high":135,"saturation_min":.25,"tissue_od_threshold":.12,"min_area":5,"pixel_size_um":None,"cell_positive_fraction":.2},
"ttc":{"pale_red_excess_max":.12,"min_brightness":.45,"pixel_size_um":None,"section_interval_mm":None},
"tandem":{"red_threshold":100,"green_threshold":100,"min_overlap_fraction":.3,"min_area":3,"pixel_size_um":None,"red_mode":"fixed","green_mode":"fixed","background_window":31,"red_contrast_floor":5.,"green_contrast_floor":5.,"noise_sigma":3.,"watershed":False,"seed_distance":4,"red_background":0.,"green_background":0.},
"mitochondria":{"threshold":100,"background":0.,"min_area":5,"pixel_size_um":None},
"puncta":{"threshold":100,"background":0.,"min_area":5,"watershed":False,"seed_distance":4,"pixel_size_um":None},
"probe_intensity":{"background":0.,"threshold":None,"pixel_size_um":None},
"ratio_image":{"probe":"jc1","background_numerator":0.,"background_denominator":0.,"saturation_limit":.01},
"golgi":{"threshold":100,"min_area":20,"pixel_size_um":None,"soma_x":None,"soma_y":None,"sholl_step_px":10,"sholl_max_px":100},
"microglia":{"threshold":100,"soma_mode":"fixed","soma_radius":3,"min_area":20,"seed_distance":12,"sholl_step_px":5,"sholl_max_px":50,"pixel_size_um":None},
"abeta":{"threshold":100,"min_area":20,"background":0,"pixel_size_um":None},
"amyloid_spatial":{"abeta_threshold":100,"iba1_threshold":100,"cd68_threshold":100,"ring_width_px":10,"ring_count":3,"min_plaque_area":20,"pixel_size_um":None},
"ihc":{"dab_threshold":.2,"tissue_od_threshold":.12},
"ihc_hscore":{"thresholds":[.1,.3,.6]},
"oil_red_o":{"hue_high":12,"hue_low":165,"saturation_min":.25,"red_excess_min":.08,"min_area":10},
"bodipy":{"threshold":100,"background":0.,"min_area":5,"watershed":False,"seed_distance":4,"pixel_size_um":None,"threshold_mode":"fixed","background_window":31,"contrast_floor":5.,"noise_sigma":3.,"positive_cell_min_droplets":1},
"filipin":{"threshold":100,"background":0,"min_area":1,"pixel_size_um":None},
"nc_auto":{"nuclear_threshold":25,"cell_threshold":8,"background":0,"min_area":500,"seed_distance":23,"nuclear_smoothing_sigma":3.0,"marker_smoothing_sigma":7.0,"cytoplasm_inner_distance":5.0,"cytoplasm_outer_distance":35.0,"border_margin":5,"min_cytoplasmic_area":200},
"transwell":{"count_method":"nuclei_log","purple_threshold":20,"log_threshold":.085,"center_intensity_max":125,"local_contrast_min":18,"parameters":{"threshold":.15,"min_area":350,"watershed":False,"seed_distance":8},"max_area":None,"min_circularity":None,"max_circularity":None},
"colony":{"parameters":{"threshold":.15,"min_area":100,"watershed":False},"plated_cells":None},
"scratch":{"threshold":.03,"window":15,"closing":3,"orientation":"vertical","pixel_size_um":None},
"scratch_pair":{"threshold":.03,"window":15,"closing":3,"orientation":"vertical","pixel_size_um":None},
"if_multi":{"nuclear_threshold":100,"min_area":20,"marker_settings":{"MarkerA":{"threshold":100,"background":0},"MarkerB":{"threshold":100,"background":0}}},
"if":{"nuclear_threshold":100,"positive_threshold":100,"positive_fraction":.5,"background":0,"min_area":20},
"coloc":{"threshold_a":100,"threshold_b":100,"background_a":0,"background_b":0,"pixel_size_um":None},
"nc":{"background":0},
"edu":{"nuclear_threshold":100,"positive_threshold":100,"positive_fraction":.5,"min_area":20,"seed_distance":8,"watershed":True,"pixel_size_um":None}}

def open_dialog(parent):
    win=tk.Toplevel(parent);win.title("Stage 3–7 科研图像定量 | CPU")
    win.geometry("900x650")
    assay=tk.StringVar(value="transwell");status=tk.StringVar(value="选择实验，填写设置和样本配对。所有结果未复核。")
    bar=ttk.Frame(win);bar.pack(fill="x")
    ttk.Combobox(bar,textvariable=assay,values=list(DEFAULTS),state="readonly").pack(side="left")
    text=tk.Text(win,wrap="none");text.pack(fill="both",expand=True)
    events=queue.Queue();busy=[False]
    def template():
        case={"group":"G1","replicate":"R1","field":"1","image":"REPLACE_WITH_LOCAL_PATH"}
        if assay.get() in ("edu","if","coloc","ratio_image","tandem","tunel","live_dead","puncta_pair"):case["signal"]="REPLACE_WITH_SIGNAL_CHANNEL"
        if assay.get()=="live_dead":case["cells"]="REPLACE_WITH_INDEPENDENT_CELL_LABELS"
        if assay.get()=="ttc":case["hemispheres"]="REPLACE_WITH_HEMISPHERE_MASK_0_1_2"
        if assay.get()=="if_multi":case.update(marker_MarkerA="REPLACE_WITH_MARKER_A",marker_MarkerB="REPLACE_WITH_MARKER_B")
        if assay.get()=="amyloid_spatial":case.update(marker_IBA1="REPLACE_WITH_IBA1",marker_CD68="REPLACE_WITH_CD68")
        if assay.get()=="ihc_hscore":case["cells"]="REPLACE_WITH_CELL_LABELS"
        if assay.get()=="nc_auto":case.update(nuclei="REPLACE_WITH_DAPI",cell_marker="REPLACE_WITH_CELL_MARKER")
        if assay.get()=="nc":case.update(nuclei="REPLACE_WITH_NUCLEAR_LABELS",cells="REPLACE_WITH_CELL_LABELS")
        if assay.get()=="scratch_pair":case.update(later="REPLACE_WITH_LATER_IMAGE",elapsed_hours=24)
        text.delete("1.0","end");text.insert("1.0",json.dumps({"schema":1,"assay":assay.get(),"settings":DEFAULTS[assay.get()],"cases":[case]},indent=2,ensure_ascii=False))
    def add_samples():
        if busy[0]:return
        try:
            data=json.loads(text.get("1.0","end"))
            if data["schema"]!=1 or data["assay"] not in DEFAULTS:raise ValueError("Invalid job")
            group=simpledialog.askstring("分组","输入分组（推荐盲法编号）",parent=win)
            if not group:return
            rep=simpledialog.askstring("重复ID","输入同一生物学重复编号",parent=win)
            if not rep:return
            paths=filedialog.askopenfilenames(parent=win,title="选择同一重复的原图/DAPI")
            if not paths:return
            cases=[c for c in data["cases"] if c.get("image")!="REPLACE_WITH_LOCAL_PATH"]
            used={c["field"] for c in cases if c["replicate"]==rep}
            for path in paths:
                idx=1
                while str(idx) in used:idx+=1
                c={"group":group,"replicate":rep,"field":str(idx),"image":str(Path(path).resolve())}
                if data["assay"] in ("edu","if","coloc"):
                    q=filedialog.askopenfilename(parent=win,title="配对 EdU: "+Path(path).name)
                    if not q:return
                    c["signal"]=str(Path(q).resolve())
                if data["assay"]=="microglia" and messagebox.askyesno("胞体标签","是否提供已标注的独立胞体标签？",parent=win):
                    q=filedialog.askopenfilename(parent=win,title="选择胞体标签TIFF")
                    if not q:return
                    c["soma"]=str(Path(q).resolve())
                if data["assay"]=="amyloid_spatial":
                    for key in ("marker_IBA1","marker_CD68"):
                        q=filedialog.askopenfilename(parent=win,title="选择 "+key)
                        if not q:return
                        c[key]=str(Path(q).resolve())
                    if messagebox.askyesno("细胞标签","是否提供已验证的独立细胞标签？",parent=win):
                        q=filedialog.askopenfilename(parent=win,title="选择细胞标签TIFF")
                        if not q:return
                        c["cells"]=str(Path(q).resolve())
                if data["assay"]=="if_multi":
                    for name in data["settings"]["marker_settings"]:
                        q=filedialog.askopenfilename(parent=win,title="选择 "+name+": "+Path(path).name)
                        if not q:return
                        c["marker_"+name]=str(Path(q).resolve())
                if data["assay"] in ("ihc_hscore","bodipy","filipin"):
                    if data["assay"]=="ihc_hscore" or messagebox.askyesno("细胞掩膜","是否提供同尺寸独立细胞标签？",parent=win):
                        q=filedialog.askopenfilename(parent=win,title="选择细胞标签 TIFF")
                        if not q:return
                        c["cells"]=str(Path(q).resolve())
                if data["assay"]=="nc_auto":
                    for key in ("nuclei","cell_marker"):
                        q=filedialog.askopenfilename(parent=win,title="选择 "+key)
                        if not q:return
                        c[key]=str(Path(q).resolve())
                if data["assay"]=="nc":
                    for key in ("nuclei","cells"):
                        q=filedialog.askopenfilename(parent=win,title="选择 "+key+" 标签TIFF: "+Path(path).name)
                        if not q:return
                        c[key]=str(Path(q).resolve())
                if data["assay"]=="scratch_pair":
                    q=filedialog.askopenfilename(parent=win,title="配对后续时间点: "+Path(path).name)
                    if not q:return
                    h=simpledialog.askfloat("时间","距基线小时数",minvalue=.000001,parent=win)
                    if h is None:return
                    c.update(later=str(Path(q).resolve()),elapsed_hours=h)
                if messagebox.askyesno("排除区域","是否为该视野选择排除掩膜？",parent=win):
                    q=filedialog.askopenfilename(parent=win,title="同尺寸掩膜，非零像素排除")
                    if not q:return
                    c["exclude"]=str(Path(q).resolve())
                cases.append(c);used.add(str(idx))
            data["cases"]=cases
            text.delete("1.0","end");text.insert("1.0",json.dumps(data,indent=2,ensure_ascii=False))
            status.set(f"已添加；当前任务 {len(cases)} 个视野。")
        except Exception as exc:messagebox.showerror("导入失败",str(exc),parent=win)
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
    def review():
        if busy[0]:return
        path=filedialog.askdirectory(parent=win,title="选择 case_000xx 自动分析结果目录")
        if path:
            try:open_editor(win,path)
            except Exception as exc:messagebox.showerror("复核失败",str(exc),parent=win)
    def consolidate():
        if busy[0]:return
        path=filedialog.askdirectory(parent=win,title="选择包含 job.json 和 case 子目录的原始批次")
        if not path:return
        try:data=json.loads((Path(path)/"job.json").read_text(encoding="utf-8"))
        except Exception as exc:messagebox.showerror("任务错误",str(exc),parent=win);return
        dest=filedialog.askdirectory(parent=win,title="选择新的复核汇总输出父目录")
        if not dest:return
        target=Path(dest)/datetime.now().strftime("reviewed_%Y%m%d_%H%M%S_%f")
        busy[0]=True
        def worker():
            try:
                r,f=run_job(data,target,lambda i,n:events.put(("progress",f"{i}/{n}")),review_root=path)
                events.put(("done",f"已复核 {len(r)}；缺失/失败 {len(f)}；{target}"))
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
    for name,action in [("生成模板",template),("添加样本/配对",add_samples),("载入任务",load),("保存任务",save),("批量运行",run),("打开复核",review),("汇总复核",consolidate)]:ttk.Button(bar,text=name,command=action).pack(side="left")
    ttk.Label(win,textvariable=status,wraplength=850).pack(fill="x")
    win.protocol("WM_DELETE_WINDOW",close);template();win.after(100,poll)

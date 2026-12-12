import os
import pytest
from bioimage_quant.modern_ui import defaults,flatten,put,parse_value,NAMES

def test_form_defaults():
    for assay in NAMES:
        d=defaults(assay);out={}
        for path,v in flatten(d):
            raw=v if isinstance(v,bool) else "" if v is None else ", ".join(map(str,v)) if isinstance(v,list) else str(v)
            put(out,path,parse_value(raw,v,path))
        assert out==d

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_modern_start(tmp_path):
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from PIL import Image
    import numpy as np
    root=tk.Tk()
    try:
        app=Workbench(root);root.update_idletasks();root.update()
        assert len(app.nav_buttons)==33
        assert app.adaptive_lab_button.cget("text")=="AI自适应校准实验室"
        p=tmp_path/"demo.png";Image.fromarray(np.full((80,80,3),235,np.uint8)).save(p)
        app.cases=[{"group":"G1","replicate":"R1","field":"1","image":str(p)}];app.refresh();root.update()
        assert app.config()["cases"][0]["image"]==str(p)
        assert app.preview_image is not None
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_preview_workflow(tmp_path):
    import time
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.demo_tasks import create_demo
    root=tk.Tk()
    try:
        app=Workbench(root);app.apply_job(create_demo(tmp_path/"demo","transwell"))
        root.update_idletasks();root.update()
        app.preview()
        deadline=time.monotonic()+30
        while app.busy and time.monotonic()<deadline:
            root.update();time.sleep(.02)
        assert not app.busy and app.preview_dir is not None
        assert app.view.get()=="双图对照" and app.preview_image is not None
        assert app.center_tabs.select()==str(app.results_tab)
        assert app.analysis_results_tree.get_children()
        assert "单视野预览候选结果" in app.analysis_results_summary.get()
        assert "disabled" in app.export_analysis_button.state()
        app.view.set("结果摘要");app.show_view()
        assert "object_count" in app.summary_text and "\n" in app.summary_text
        app.fields[("parameters","threshold")][0].set(".25")
        assert app.preview_dir is None
        app.home();root.update()
        assert any(isinstance(w,tk.Toplevel) for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_sample_review_and_dashboard_windows(tmp_path):
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.demo_tasks import create_demo
    from bioimage_quant.assay_runner import run_job
    root=tk.Tk()
    try:
        app=Workbench(root);job=create_demo(tmp_path/"demo","transwell")
        app.apply_job(job);root.update()
        app.add();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="样本与通道管理";win.destroy()
        app.set_roi();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="分析区域 ROI";win.destroy()
        out=tmp_path/"result";run_job(job,out);app.bind_results(out);root.update()
        assert "disabled" not in app.ai_review_button.state()
        app.review();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert "人工复核" in win.title();win.destroy()
        app.dashboard();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        assert win.title()=="定量结果预览";win.destroy()
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_compact_window_and_help():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.help_center import open_help
    root=tk.Tk()
    try:
        app=Workbench(root);root.geometry("1240x650");root.update_idletasks();root.update()
        assert app.canvas.winfo_width()>180 and app.canvas.winfo_height()>120
        assert app.tree.winfo_height()>60
        open_help(root);root.update()
        assert any(isinstance(w,tk.Toplevel) and "中文帮助" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_adaptive_lab_window():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root);root.update();app.adaptive_lab();root.update()
        assert any(isinstance(w,tk.Toplevel) and "算法实验室" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_nc_auto_adaptive_lab_explains_limit(monkeypatch):
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from tkinter import messagebox
    seen=[]
    monkeypatch.setattr(messagebox,"showinfo",lambda title,message,**kwargs:seen.append((title,message)))
    root=tk.Tk()
    try:
        app=Workbench(root);app.assay="nc_auto";app.adaptive_lab()
        assert seen and "仅支持 Transwell 和克隆形成" in seen[0][1]
        assert not any(isinstance(w,tk.Toplevel) for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_source_studio_window():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant.source_studio_ui import open_source_studio
    root=tk.Tk()
    try:
        app=Workbench(root);root.update();open_source_studio(root,app.config());root.update()
        assert any(isinstance(w,tk.Toplevel) and "Algorithm Studio" in w.title() for w in root.winfo_children())
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_reviewed_iba1_reuse_gui(tmp_path,monkeypatch):
    import tkinter as tk
    from tkinter import ttk
    import numpy as np
    import tifffile
    from bioimage_quant.assay_runner import run_job
    from bioimage_quant.assay_review import save_correction
    from bioimage_quant import sample_manager as sm
    a=np.zeros((32,32),np.uint16);a[8:16,8:16]=500
    p=tmp_path/"iba1.tif";q=tmp_path/"lipid.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,a)
    case={"group":"G","replicate":"M1","field":"F1","specimen_type":"tissue_section","anatomical_region":"CA1","section_id":"S1","image":str(p)}
    s={"threshold":100,"min_area":3,"soma_radius":2}
    r,f=run_job({"schema":1,"assay":"microglia","settings":s,"cases":[case]},tmp_path/"source");assert not f
    folder=tmp_path/"source"/"case_00001"
    save_correction(folder,{"labels":tifffile.imread(folder/"labels.tif")},"reviewer")
    monkeypatch.setattr(sm.filedialog,"askdirectory",lambda **kw:str(folder))
    monkeypatch.setattr(sm.messagebox,"askyesno",lambda *a,**kw:True)
    monkeypatch.setattr(sm.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    root=tk.Tk();applied=[]
    def walk(w):
        yield w
        for x in w.winfo_children():yield from walk(x)
    try:
        sm.open_manager(root,"bodipy",{"threshold":100,"min_area":3},[{**case,"image":str(q)}],lambda *a:None,applied.extend)
        root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel))
        tree=next(w for w in walk(win) if isinstance(w,ttk.Treeview));tree.selection_set("0")
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="复用已审核IBA1标签").invoke()
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="应用样本表").invoke()
        assert applied[0]["cells"]==str(folder/"review"/"labels.tif")
        assert applied[0]["cell_reuse"]["alignment_confirmed"]
    finally:root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_microglia_candidate_mode_gui():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root)
        app.apply_job({"schema":1,"assay":"microglia","settings":defaults("microglia"),"cases":[]})
        root.update()
        var=app.fields[("soma_mode",)][0]
        assert var.get()=="fixed"
        var.set("distance_peaks");root.update()
        assert app.config()["settings"]["soma_mode"]=="distance_peaks"
        var.set("adaptive_peaks");root.update()
        assert app.config()["settings"]["soma_mode"]=="adaptive_peaks"
    finally:
        app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_live_preview_debounce_and_same_batch_result(tmp_path,monkeypatch):
    import time,json
    import tkinter as tk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui
    from bioimage_quant.demo_tasks import create_demo
    from bioimage_quant.assay_runner import run_job
    root=tk.Tk()
    calls=[]
    def tracked(d,*args,**kwargs):
        calls.append(d)
        return run_job(d,*args,**kwargs)
    monkeypatch.setattr(ui,"run_job",tracked)
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    try:
        app=ui.Workbench(root);app.apply_job(create_demo(tmp_path/"demo","transwell"));root.update()
        app.auto_delay_ms=80;app.auto_preview.set(True);app.toggle_auto_preview()
        var=app.fields[("parameters","threshold")][0]
        var.set(".19");var.set(".22");var.set(".25")
        def pump_until(pred):
            deadline=time.monotonic()+30
            while not pred() and time.monotonic()<deadline:root.update();time.sleep(.02)
            assert pred()
        pump_until(lambda:app.preview_dir is not None and not app.busy)
        assert len(calls)==1 and calls[0]["settings"]["parameters"]["threshold"]==.25
        assert app.current_preview_valid()
        folder=app.preview_dir;app.view.set("二值掩膜");app.show_view()
        assert app.preview_image is not None
        d=app.config();records,failures=run_job(d,tmp_path/"batch")
        assert not failures
        assert np.array_equal(tifffile.imread(folder/"labels.tif"),tifffile.imread(tmp_path/"batch"/"case_00001"/"labels.tif"))
        assert json.loads((folder/"manifest.json").read_text(encoding="utf-8"))["metrics"]==records[0]["metrics"]
        var.set("-")
        root.update();assert app.preview_dir is None and app.preview_timer is None
        var.set(".28");pump_until(lambda:app.preview_dir is not None and not app.busy)
        assert len(calls)==2 and not folder.exists()
        app.auto_preview.set(False);app.toggle_auto_preview()
        var.set(".3");root.update();assert app.preview_dir is None
        messages=[]
        monkeypatch.setattr(ui.messagebox,"askyesno",lambda *a,**kw:messages.append(a[1]) or False)
        monkeypatch.setattr(ui.filedialog,"askdirectory",lambda **kw:pytest.fail("Cancelled run must not open output picker"))
        app.run();assert "没有" in messages[0] and len(calls)==2
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_live_preview_discards_stale_worker(tmp_path,monkeypatch):
    import time,threading
    import tkinter as tk
    from bioimage_quant import modern_ui as ui
    from bioimage_quant.demo_tasks import create_demo
    from bioimage_quant.assay_runner import run_job
    started=threading.Event();release=threading.Event();calls=[]
    def tracked(d,*args,**kwargs):
        calls.append(d)
        if len(calls)==1:
            started.set()
            if not release.wait(10):raise ValueError("Test timeout")
        return run_job(d,*args,**kwargs)
    monkeypatch.setattr(ui,"run_job",tracked)
    root=tk.Tk()
    try:
        app=ui.Workbench(root);app.apply_job(create_demo(tmp_path/"demo","transwell"));root.update()
        app.auto_delay_ms=50;app.auto_preview.set(True);app.toggle_auto_preview()
        deadline=time.monotonic()+10
        while not started.is_set() and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert started.is_set() and app.busy
        app.fields[("parameters","threshold")][0].set(".32")
        assert app.preview_dir is None
        release.set()
        deadline=time.monotonic()+30
        while (app.preview_dir is None or app.busy) and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert app.preview_dir is not None and not app.busy and len(calls)==2
        assert calls[-1]["settings"]["parameters"]["threshold"]==.32
        assert app.current_preview_valid()
    finally:
        release.set();app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_native_threshold_slider_and_exact_entry(tmp_path):
    import tkinter as tk
    import numpy as np
    import tifffile
    from bioimage_quant.modern_ui import Workbench
    a=np.full((48,48),250,np.uint16);a[10:20,10:20]=4095
    p=tmp_path/"native16.tif";tifffile.imwrite(p,a)
    root=tk.Tk()
    try:
        app=Workbench(root)
        app.apply_job({"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]})
        root.update()
        assert float(app.threshold_slider.cget("to"))==4095
        app.threshold_slider.set(600);root.update()
        assert app.config()["settings"]["threshold"]==600
        app.fields[("threshold",)][0].set("777");root.update()
        assert float(app.threshold_slider.get())==777
        assert app.config()["settings"]["threshold"]==777
        assert app.preview_dir is None and app.preview_timer is None
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_recommendation_preview_and_folded_expert_settings(tmp_path,monkeypatch):
    import time,json
    import tkinter as tk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui
    a=np.full((48,48),250,np.uint16);a[10:20,10:20]=900
    p=tmp_path/"lipid.tif";tifffile.imwrite(p,a)
    root=tk.Tk()
    monkeypatch.setattr(ui.messagebox,"askyesno",lambda *a,**kw:True)
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    try:
        app=ui.Workbench(root)
        d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
        app.apply_job(d);root.update()
        assert not app.advanced_frame.winfo_ismapped()
        assert app.config()["settings"]==d["settings"]
        app.show_advanced.set(True);app.toggle_advanced();root.update()
        assert app.advanced_frame.winfo_ismapped()
        app.fields[("seed_distance",)][0].set("9")
        app.show_advanced.set(False);app.toggle_advanced()
        app.recommend_parameters()
        deadline=time.monotonic()+30
        while (app.busy or app.preview_dir is None) and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert not app.busy and app.preview_dir is not None
        result=app.config()
        assert result["settings"]["threshold"]==251 and result["settings"]["seed_distance"]==9
        assert result["initial_parameter_suggestion"]["sources"]["image"]["dtype"]=="uint16"
        assert app.current_preview_valid()
        m=json.loads((app.preview_dir/"manifest.json").read_text(encoding="utf-8"))
        assert m["metrics"]["droplet_candidate_count"]==1
        app.fields[("threshold",)][0].set("300")
        assert "initial_parameter_suggestion" not in app.config()
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_local_preview_and_histogram_gui(tmp_path,monkeypatch):
    import time
    import tkinter as tk
    from tkinter import ttk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui,roi_ui
    a=np.full((64,64),250,np.uint16);a[8:18,8:18]=800;a[32:42,32:42]=1200
    p=tmp_path/"lipid.tif";tifffile.imwrite(p,a)
    root=tk.Tk()
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    monkeypatch.setattr(roi_ui,"open_roi",lambda parent,image,initial,on_apply:on_apply([0,0,24,24]))
    def pump(pred):
        deadline=time.monotonic()+30
        while not pred() and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert pred()
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        app=ui.Workbench(root)
        app.apply_job({"schema":1,"assay":"bodipy","settings":{**defaults("bodipy"),"threshold":400},"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]});root.update()
        app.local_preview();pump(lambda:app.preview_dir is not None and not app.busy)
        assert "局部预览" in app.status.get()
        assert not app.current_preview_valid() and "roi" not in app.config()["cases"][0]
        app.open_histogram();pump(lambda:any(isinstance(w,tk.Toplevel) and "直方图" in w.title() for w in root.winfo_children()))
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel) and "直方图" in w.title())
        entry=next(w for w in walk(win) if isinstance(w,ttk.Entry))
        entry.delete(0,"end");entry.insert(0,"500")
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="应用并预览").invoke()
        pump(lambda:app.preview_dir is not None and not app.busy)
        assert app.config()["settings"]["threshold"]==500
        assert app.current_preview_valid()
        assert not (app.preview_dir.parent/"results.xlsx").exists()
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_multichannel_inspector_threshold_and_display_isolation(tmp_path,monkeypatch):
    import time
    import tkinter as tk
    from tkinter import ttk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui
    a=np.full((64,64),200,np.uint16);a[8:16,8:16]=800
    b=np.full((64,64),100,np.uint16);b[8:16,8:16]=900
    p=tmp_path/"r.tif";q=tmp_path/"g.tif";tifffile.imwrite(p,a);tifffile.imwrite(q,b)
    root=tk.Tk()
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    def pump(pred):
        deadline=time.monotonic()+30
        while not pred() and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert pred()
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        app=ui.Workbench(root)
        app.apply_job({"schema":1,"assay":"tandem","settings":defaults("tandem"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p),"signal":str(q)}]});root.update()
        original=app.config()
        app.open_channel_inspector()
        pump(lambda:any(isinstance(w,tk.Toplevel) and "多通道荧光预览" in w.title() for w in root.winfo_children()))
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel) and "多通道荧光预览" in w.title())
        widgets=list(walk(win))
        next(w for w in widgets if isinstance(w,ttk.Button) and w.cget("text")=="单通道").invoke()
        chooser=next(w for w in widgets if isinstance(w,ttk.Combobox) and "GFP" in str(w.cget("values")))
        chooser.current(1);chooser.event_generate("<<ComboboxSelected>>");root.update()
        color=next(w for w in widgets if isinstance(w,ttk.Combobox) and "magenta" in w.cget("values"))
        color.set("magenta");color.event_generate("<<ComboboxSelected>>");root.update()
        assert app.config()==original
        row=next(w.master for w in widgets if isinstance(w,ttk.Label) and w.cget("text")=="实际分析阈值")
        entry=next(w for w in row.winfo_children() if isinstance(w,ttk.Entry))
        entry.delete(0,"end");entry.insert(0,"500")
        next(w for w in widgets if isinstance(w,ttk.Button) and w.cget("text")=="应用实际阈值并重新预览").invoke()
        pump(lambda:app.preview_dir is not None and not app.busy)
        assert app.config()["settings"]=={**original["settings"],"green_threshold":500}
        assert app.current_preview_valid()
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_click_object_in_preview_and_clear_on_edit(tmp_path,monkeypatch):
    import time
    import tkinter as tk
    from types import SimpleNamespace
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui
    a=np.zeros((64,64),np.uint16);a[8:16,8:16]=900
    p=tmp_path/"lipid.tif";tifffile.imwrite(p,a)
    root=tk.Tk()
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    try:
        app=ui.Workbench(root)
        app.apply_job({"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]})
        root.update();app.preview()
        deadline=time.monotonic()+30
        while (app.preview_dir is None or app.busy) and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert app.preview_dir is not None and not app.busy
        app.view.set("分割叠加");app.show_view();root.update()
        def screen(px,py):
            im=app.preview_image;cw,ch=app.canvas.winfo_width(),app.canvas.winfo_height()
            scale=min(max(1,cw-12)/im.width,max(1,ch-12)/im.height)*app.zoom
            return SimpleNamespace(x=cw/2+app.pan[0]-im.width*scale/2+px*scale,y=ch/2+app.pan[1]-im.height*scale/2+py*scale)
        ev=screen(10.5,10.5)
        app.pan_start(ev);app.pan_end(ev);root.update()
        assert app.object_hit["row"]["area_px2"]==64
        assert app.object_window.winfo_exists()
        app.change_zoom(2);ev=screen(10.5,10.5)
        app.pan_start(ev);app.pan_move(SimpleNamespace(x=ev.x+20,y=ev.y+10));app.pan_end(SimpleNamespace(x=ev.x+20,y=ev.y+10))
        assert app.object_hit["id"]==1
        app.fields[("threshold",)][0].set("950");root.update()
        assert app.object_hit is None and app.object_window is None
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_review_editor_split_undo_redo_save_and_recompute(tmp_path,monkeypatch):
    import tkinter as tk
    from tkinter import ttk,simpledialog,messagebox
    import numpy as np
    import tifffile
    from bioimage_quant.assay_runner import run_job
    from bioimage_quant.assay_review import open_editor
    from bioimage_quant.viewport import viewport
    a=np.zeros((64,64),np.uint16);a[16:40,10:46]=900
    p=tmp_path/"lipid.tif";tifffile.imwrite(p,a)
    d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":[{"group":"G","replicate":"R","field":"F","image":str(p)}]}
    r,f=run_job(d,tmp_path/"baseline");assert not f
    folder=tmp_path/"baseline"/"case_00001"
    root=tk.Tk()
    monkeypatch.setattr(simpledialog,"askstring",lambda *a,**kw:"gui-reviewer")
    monkeypatch.setattr(messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        win=open_editor(root,folder);root.update()
        widgets=list(walk(win))
        canvas=next(w for w in widgets if isinstance(w,tk.Canvas))
        split=next(w for w in widgets if isinstance(w,ttk.Radiobutton) and w.cget("text")=="切线拆分")
        spin=next(w for w in widgets if isinstance(w,ttk.Spinbox));spin.set("1")
        def button(t):return next(w for w in widgets if isinstance(w,ttk.Button) and w.cget("text")==t)
        def click(x,y):
            v=viewport(64,64,canvas.winfo_width(),canvas.winfo_height())
            cx=round(v.x+(x+.5)*v.scale);cy=round(v.y+(y+.5)*v.scale)
            canvas.event_generate("<ButtonPress-1>",x=cx,y=cy);canvas.event_generate("<ButtonRelease-1>",x=cx,y=cy);root.update()
        split.invoke();click(20,25);click(28,10);click(28,46)
        button("撤销").invoke();root.update()
        button("重做").invoke();root.update()
        button("确认保存").invoke();root.update()
        assert (folder/"review"/"confirmation.json").is_file()
        assert len(np.unique(tifffile.imread(folder/"review"/"labels.tif")))==3
        rr,ff=run_job(d,tmp_path/"reviewed",review_root=tmp_path/"baseline")
        assert not ff and rr[0]["reviewed"] and rr[0]["metrics"]["droplet_candidate_count"]==2
        assert r[0]["metrics"]["droplet_candidate_count"]==1
        win.destroy()
    finally:root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_multi_field_calibration_gallery_and_lock(tmp_path,monkeypatch):
    import time
    import tkinter as tk
    from tkinter import ttk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui
    from bioimage_quant.batch_calibration import preflight
    cases=[]
    for i in range(2):
        a=np.zeros((32,32),np.uint16);a[5:12,5:12]=500+i*100
        p=tmp_path/f"{i}.tif";tifffile.imwrite(p,a)
        cases.append({"group":"G"+str(i),"replicate":"R"+str(i),"field":"F","image":str(p)})
    root=tk.Tk()
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    monkeypatch.setattr(ui.messagebox,"askyesno",lambda *a,**kw:True)
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    def pump(pred):
        deadline=time.monotonic()+30
        while not pred() and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert pred()
    try:
        app=ui.Workbench(root)
        app.apply_job({"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":cases});root.update()
        app.open_calibration();root.update()
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel) and w.title()=="多图联合校准")
        lb=next(w for w in walk(win) if isinstance(w,tk.Listbox));lb.selection_set(0,1)
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="统一参数预览").invoke()
        pump(lambda:any(isinstance(w,tk.Toplevel) and "联合校准结果" in w.title() for w in root.winfo_children()))
        win=next(w for w in root.winfo_children() if isinstance(w,tk.Toplevel) and "联合校准结果" in w.title())
        lb=next(w for w in walk(win) if isinstance(w,tk.Listbox));lb.selection_clear(0,"end");lb.selection_set(1);lb.event_generate("<<ListboxSelect>>");root.update()
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")=="确认并锁定参数").invoke()
        assert preflight(app.config())["locked"]
        app.fields[("threshold",)][0].set("300");root.update()
        with pytest.raises(ValueError,match="锁定"):preflight(app.config())
        app.unlock_parameters();assert "parameter_lock" not in app.config()
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_batch_stop_gui_retains_partial_results(tmp_path,monkeypatch):
    import json,time,threading
    import tkinter as tk
    import numpy as np
    import tifffile
    from bioimage_quant import modern_ui as ui,assay_runner
    started=threading.Event();release=threading.Event()
    original=assay_runner.analyze_case
    def slow(*args,**kwargs):
        started.set()
        if not release.wait(10):raise RuntimeError("Test synchronization timeout")
        return original(*args,**kwargs)
    monkeypatch.setattr(assay_runner,"analyze_case",slow)
    monkeypatch.setattr(ui.messagebox,"showerror",lambda *a,**kw:pytest.fail(str(a)))
    root=tk.Tk()
    cases=[]
    for i in range(2):
        a=np.zeros((32,32),np.uint16);a[5:12,5:12]=500+i
        p=tmp_path/f"{i}.tif";tifffile.imwrite(p,a)
        cases.append({"group":"G","replicate":"R","field":str(i),"image":str(p)})
    try:
        app=ui.Workbench(root)
        d={"schema":1,"assay":"bodipy","settings":defaults("bodipy"),"cases":cases}
        app.apply_job(d);root.update()
        out=tmp_path/"partial";app.start(d,out,"batch")
        deadline=time.monotonic()+10
        while not started.is_set() and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert started.is_set() and app.busy
        app.cancel_button.invoke();release.set()
        deadline=time.monotonic()+30
        while app.busy and time.monotonic()<deadline:root.update();time.sleep(.02)
        assert not app.busy
        log=json.loads((out/"batch_log.json").read_text())
        assert log["successful"]==1 and log["cancelled_fields"]==1
        assert app.progress.get()==50 and "已停止" in app.status.get()
        assert app.cancel_button.instate(["disabled"])
    finally:
        release.set();app.cancel_preview_timer();app.tmp.cleanup();root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires display")
def test_secondary_tools_collapsed_and_accessible():
    import tkinter as tk
    from tkinter import ttk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    try:
        app=Workbench(root);root.geometry("960x600");root.update()
        assert not app.extra_tools.winfo_ismapped()
        assert app.formcanvas.winfo_height()>50
        toggle=next(w for w in walk(root) if isinstance(w,ttk.Checkbutton) and w.cget("text")=="更多工具 / 预设与结果")
        toggle.invoke();root.update()
        assert app.extra_tools.winfo_ismapped()
        assert any(isinstance(w,ttk.Button) and w.cget("text")=="保存预设" for w in walk(app.extra_tools))
        toggle.invoke();root.update()
        assert not app.extra_tools.winfo_ismapped() and app.formcanvas.winfo_height()>50
    finally:
        app.cancel_preview_timer();app.tmp.cleanup();root.destroy()

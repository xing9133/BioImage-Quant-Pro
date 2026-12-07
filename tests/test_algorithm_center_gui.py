import os,time
import pytest

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires graphical display")
def test_algorithm_center_opens_from_workbench():
    import tkinter as tk
    from bioimage_quant.modern_ui import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root)
        root.update()
        win=app.algorithm_center()
        assert "算法管理中心" in win.title()
        def walk(w):
            yield w
            for child in w.winfo_children():yield from walk(child)
        from tkinter import ttk
        tree=next(w for w in walk(win) if isinstance(w,ttk.Treeview))
        limit=time.monotonic()+8
        while not tree.get_children() and time.monotonic()<limit:
            root.update();time.sleep(.02)
        assert len(tree.get_children())>=25
        win.destroy()
        root.update()
    finally:root.destroy()


@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires graphical display")
def test_algorithm_center_switch_and_restore(tmp_path,monkeypatch):
    import json
    import tkinter as tk
    from tkinter import ttk
    from bioimage_quant.modern_ui import Workbench
    from bioimage_quant import algorithm_center_ui as ui
    monkeypatch.setattr(ui,"load_directories",lambda:[])
    monkeypatch.setattr(ui.messagebox,"askyesno",lambda *a,**k:True)
    monkeypatch.setattr(ui.filedialog,"askdirectory",lambda *a,**k:str(tmp_path))
    def fail(*a,**k):raise AssertionError(str(a))
    monkeypatch.setattr(ui.messagebox,"showerror",fail)
    root=tk.Tk()
    def walk(w):
        yield w
        for child in w.winfo_children():yield from walk(child)
    def open_catalog():
        win=app.algorithm_center()
        tree=next(w for w in walk(win) if isinstance(w,ttk.Treeview))
        deadline=time.monotonic()+8
        while not tree.get_children() and time.monotonic()<deadline:
            root.update();time.sleep(.02)
        assert tree.get_children()
        return win,tree
    def invoke(win,label):
        next(w for w in walk(win) if isinstance(w,ttk.Button) and w.cget("text")==label).invoke()
        root.update()
    try:
        app=Workbench(root);app.switch("bodipy");root.update()
        before=app.config()
        win,tree=open_catalog()
        ident=next(i for i in tree.get_children() if "bodipy / local_contrast" in tree.item(i,"values")[0])
        tree.selection_set(ident)
        invoke(win,"备份并切换")
        assert app.config()["settings"]["threshold_mode"]=="local_contrast"
        folder=next(tmp_path.glob("algorithm_switch_*"))
        assert json.loads((folder/"before.json").read_text(encoding="utf-8"))==before
        assert json.loads((folder/"after.json").read_text(encoding="utf-8"))==app.config()
        monkeypatch.setattr(ui.filedialog,"askopenfilename",lambda *a,**k:str(folder/"before.json"))
        win,tree=open_catalog()
        invoke(win,"从备份回滚")
        assert app.config()==before
        assert len(list(tmp_path.glob("algorithm_rollback_*")))==1
    finally:root.destroy()

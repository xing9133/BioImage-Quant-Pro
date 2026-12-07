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

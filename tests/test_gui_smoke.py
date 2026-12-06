import os
import pytest

@pytest.mark.skipif(os.environ.get("BIOIMAGE_GUI_SMOKE")!="1",reason="requires graphical display")
def test_gui_startup():
    import tkinter as tk
    from bioimage_quant.desktop import Workbench
    root=tk.Tk()
    try:
        app=Workbench(root)
        root.update_idletasks()
        root.update()
        assert "BioImage Quant Pro" in root.title()
        assert app.project.samples==()
    finally:
        root.destroy()

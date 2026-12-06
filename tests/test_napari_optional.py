import os
import numpy as np
import pytest
from PIL import Image
from bioimage_quant.core import Parameters
from bioimage_quant.workspace import Review,Sample
from bioimage_quant.reporting import export_review,restore_review

@pytest.mark.skipif(os.environ.get("BIOIMAGE_NAPARI_SMOKE")!="1",reason="optional real napari Qt runtime")
def test_napari_roundtrip(tmp_path,monkeypatch):
    import napari
    from qtpy.QtWidgets import QPushButton,QApplication
    from bioimage_quant.napari_editor import edit_bundle
    y,x=np.ogrid[:96,:96]
    im=np.full((96,96,3),235,np.uint8)
    im[((x-35)**2+(y-48)**2<=225)|((x-60)**2+(y-48)**2<=225)]=[145,30,155]
    path=tmp_path/"source.png";Image.fromarray(im).save(path)
    review=Review(Sample(str(path.resolve()),"g","r","1"),Parameters(watershed=True,seed_distance=10))
    assert review.measure()[1]["component_count"]==2
    review.confirm()
    source=tmp_path/"source";out=tmp_path/"edited";export_review(review,source)
    def run():
        viewer=napari.current_viewer()
        assert viewer is not None
        layer=viewer.layers["Editable instances"]
        assert layer.editable
        layer.data=(layer.data>0).astype(np.int32)
        app=QApplication.instance();app.processEvents()
        buttons=[w for w in app.allWidgets() if isinstance(w,QPushButton) and w.text()=="Apply and export new bundle"]
        assert len(buttons)==1
        buttons[0].click()
        app.processEvents()
        assert (out/"manifest.json").exists()
        viewer.close()
    monkeypatch.setattr(napari,"run",run)
    edit_bundle(source,out)
    edited,record=restore_review(out)
    assert edited.measure()[1]["component_count"]==1
    assert not edited.reviewed
    assert edited.audit[-1]["operation"]=="napari_label_edit"

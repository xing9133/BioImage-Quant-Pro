"""Optional independent napari editor for verified Watershed review bundles."""
import argparse
from .reporting import restore_review,export_review

def edit_bundle(source,output):
    review,_=restore_review(source)
    if not review.instance_mode:
        raise ValueError("Use a Watershed-enabled review bundle for instance editing")
    import napari
    from qtpy.QtWidgets import QPushButton,QWidget,QVBoxLayout,QLabel
    viewer=napari.Viewer(title="BioImage Quant Pro | instance review")
    viewer.add_image(review.image,rgb=True,name="Original (display only)")
    viewer.add_labels(review.region.astype("uint8"),name="ROI",opacity=.15).editable=False
    layer=viewer.add_labels(review.labels(),name="Editable instances")
    widget=QWidget();layout=QVBoxLayout(widget)
    info=QLabel("Paint with chosen instance ID; 0 erases. Export does not confirm review.");layout.addWidget(info)
    save=QPushButton("Apply and export new bundle");layout.addWidget(save)
    def on_save():
        try:
            review.replace_instances(layer.data,operation="napari_label_edit")
            export_review(review,output)
            save.setEnabled(False);info.setText("Exported. Reopen in desktop and confirm after review.")
        except Exception as exc:info.setText(str(exc))
    save.clicked.connect(on_save)
    viewer.window.add_dock_widget(widget,area="right")
    napari.run()

def main():
    p=argparse.ArgumentParser();p.add_argument("bundle");p.add_argument("--output",required=True)
    a=p.parse_args();edit_bundle(a.bundle,a.output)
if __name__=="__main__":main()

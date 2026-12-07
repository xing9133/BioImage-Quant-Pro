"""Local comparison panel for an explicitly authorized CALIBRATION field only."""
from pathlib import Path
from PIL import Image,ImageDraw
from .workspace import digest
from .assay_runner import load_rgb_local

def calibration_panel(entries,score,diagnostics,destination):
    if not entries or len(entries)!=len(score["fields"]):raise ValueError("Calibration score/field mismatch")
    # Deterministic lowest-F1 field, then lowest Dice, then input order.
    i=min(range(len(entries)),key=lambda j:(score["fields"][j]["object_f1"],score["fields"][j]["dice"],j))
    ent=entries[i];folder=Path(diagnostics)/f"field_{i+1:03d}"
    import json
    meta=json.loads((folder/"source.json").read_text(encoding="utf-8"))
    if meta["image_sha256"]!=ent["image_sha256"] or meta["reference_sha256"]!=ent["mask_sha256"]:raise ValueError("Diagnostic provenance mismatch")
    if meta.get("input_kind")=="nuclear":
        from .source_nuclear import native_plane
        from .assay_runner import visualize
        import numpy as np
        raw,sha=native_plane(ent["case"]);rgb=visualize(raw,np.zeros(raw.shape,np.int32))
    else:rgb,sha=load_rgb_local(ent["case"]["image"])
    if sha!=ent["image_sha256"]:raise ValueError("Calibration image changed")
    ims=[Image.fromarray(rgb)]
    for name in ("candidate_overlay.png","error_map.png"):
        with Image.open(folder/name) as im:
            if im.size!=ims[0].size:raise ValueError("Diagnostic geometry mismatch")
            ims.append(im.convert("RGB"))
    canvas=Image.new("RGB",(1536,550),(22,34,47));draw=ImageDraw.Draw(canvas)
    for j,(im,title) in enumerate(zip(ims,("CALIBRATION: raw","Candidate overlay","Error map: green agree / orange miss / red extra"))):
        im.thumbnail((500,500))
        x=j*512+(512-im.width)//2;y=40+(500-im.height)//2
        canvas.paste(im,(x,y));draw.text((j*512+8,12),title,fill="white")
    destination=Path(destination)
    with destination.open("xb") as fp:canvas.save(fp,format="PNG")
    return destination

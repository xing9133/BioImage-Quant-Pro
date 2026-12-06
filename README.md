# BioImage Quant Pro 科研图像智能定量工作站

**v0.2.1-dev — Stage 1.2–1.6 desktop prototype. Research only; NOT validated for publication.**

CPU-first, offline-first, no CUDA/PyTorch/model download required. Windows Python 3.11/3.12 with Tcl/Tk (standard python.org installer). Linux needs system tkinter, e.g. python3-tk.

## Start
```sh
python -m pip install -e ".[test]"
python -m pytest -q
python -m bioimage_quant.desktop
```
Or run `bioimage-quant-gui`. Original single-image CLI remains available:
```sh
bioimage-quant input.png --output results/run01 --threshold 0.15 --min-area 20
```

## GUI workflow
1. Add one set of fields belonging to the same independent biological replicate; repeat for each replicate. Assign globally unique replicate IDs. Project JSON stores local paths and metadata, not images or review sessions.
2. Select image, set threshold/minimum area and optional isotropic μm/px; preview. Use raw, lossless single-frame RGB Transwell images only.
3. Drag a rectangle ROI; drag to paint/erase foreground or delete a connected region; undo up to 10 edits. Erase to separate touching regions; paint to connect them. Current editor is binary, not instance-aware; zoom/pan remains pending.
4. Confirm review and export current bundle. Exports preserve before/after labels, ROI, overlay, measurements, hashes and edit log. Export before changing image/ROI/parameters. Saved bundles can be reopened with source, mask, file and audit verification; undo history begins afresh after reopening. A preset stores actual parameters; does not validate them.
5. Batch analysis snapshots a single parameter set, uses full-frame ROI for every field, and explicitly does not reuse current manual correction. It marks results unreviewed. Sequential CPU processing exports per-field bundles, failures, audit JSON and Excel with field and biological-replicate means. Incomplete replicate means are blank. To consolidate manually reviewed results, store one confirmed result directory per field under a common parent folder and use 汇总复核. Only verified matching project fields and the same parameters are accepted; duplicates/unconfirmed entries are rejected. Missing reviewed fields are listed; incomplete means remain blank.
6. Project/preset/output files are never overwritten by the software; use a new name for revisions.

The purple-score baseline and connected-region count are NOT validated individual-cell counts. Calibrate blinded representative images and lock parameters. Do not compare incompatible calibration/acquisition or use images with annotations/scale bars inside ROI. No unpublished data in public repo.

Stage 2: napari, Cellpose/StarDist, more segmentation engines and richer editing. Multichannel, 3D, other assays, Windows EXE packaging and real-image validation pending. See docs/upstream-audit.md and docs/validation.md. No upstream source copied; license decision pending.

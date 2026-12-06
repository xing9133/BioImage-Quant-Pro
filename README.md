# BioImage Quant Pro 科研图像智能定量工作站

v0.1.0-dev — Stage 0/1 prototype. Research only, not validated for publication.

CPU-first, offline-first; no dedicated GPU, CUDA, PyTorch or model download required for the baseline. Future AI engines are optional, with explicit CPU mode. Python 3.11 recommended.

```sh
python -m pip install -e ".[test]"
python -m pytest -q
bioimage-quant input.png --output results/run01 --threshold 0.15 --min-area 20
```

Optional isotropic XY calibration: `--pixel-size-um 0.5`. Single-frame RGB only. The fixed purple score is not validated across microscopes. Calibrate on blinded representative images and lock parameters before batch comparisons. Connected components are not necessarily individual cells. No ROI or debris exclusion yet. Prefer original lossless images, not composite panels with scale bars. Output directory must be new. Results include label TIFF, overlay PNG, objects CSV, JSON manifest with source and output SHA256, software/dependency versions and parameters. Original images remain unchanged. No upload. Keep unpublished data local.

See docs for upstream audit, architecture and validation plan. GUI, batch processing, six upstream integrations and other assays are not yet implemented. Project license pending owner decision.

# Stage 1.2–1.6 implementation status

- 1.2: lightweight Tkinter/Pillow desktop, image preview, Chinese labels, CPU-only.
- 1.3: local JSON project with field/group/replicate IDs, multiple imports, duplicate and cross-group replicate validation, sequential batch worker.
- 1.4: rectangular ROI (crop before size filtering), binary paint/erase/delete component, ten-step undo, explicit review confirmation, native-resolution remeasurement and before/after exports. Not instance-aware; continuous brush strokes, no zoom/pan. Saved review bundles can be reopened with hash/measurement checks; undo history is not persisted.
- 1.5: versioned assay/algorithm parameter JSON, exclusive create. Batch snapshots immutable parameters. GUI edits require re-preview.
- 1.6: Excel Fields/Replicates/Failures/Notes, formula-safe strings, incomplete replicate means blank, JSON run and edit logs, source and output SHA-256. Replicate means are unweighted field means, no automatic hypothesis testing. Review exports individual CSV/JSON; confirmed reviewed results can be consolidated in a separate Excel workbook with source/manifest verification, duplicate and parameter mismatch rejection and explicit missing fields.

Current scope only 2D 8-bit RGB Transwell baseline; no validated cell instance count, no other assays, no native multichannel microscopy reader yet. Real-image validation, full Windows interactive UI testing and EXE still pending. Upstream integrations remain Stage 2 onward.

CPU design: no torch or CUDA dependencies; sequential batch; image native resolution. Large-image tiling and memory limits pending. GUI preview uses nearest-neighbor display only. No automatic parameter tuning against group effects.

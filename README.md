# BioImage Quant Pro 科研图像智能定量工作站

**v0.8.2-dev — Stage 3 assay and correction prototype. Research only; NOT validated for publication.**

CPU-first, offline-first, no CUDA/PyTorch/model download required. Windows Python 3.11/3.12 with Tcl/Tk (standard python.org installer). Linux needs system tkinter, e.g. python3-tk.

## Start
Windows 便携版：双击根目录 `start.bat` 启动最近一次打包版本。重新打包请双击 `build_windows.bat`（首次需联网和 Python 3.11+）；生成的 EXE 文件夹、ZIP 和 SHA256 校验值位于 `dist/<时间戳>/`。ZIP 完整解压后运行包内 `start.bat`，无需安装 Python。详情见 [便携版使用说明](packaging/使用说明.txt)。

```sh
python -m pip install -e ".[test]"
python -m pytest -q
python -m bioimage_quant.modern_ui
```
Or run `bioimage-quant-gui`. Original single-image CLI remains available:
```sh
bioimage-quant input.png --output results/run01 --threshold 0.15 --min-area 20
```

## GUI workflow
1. Add one set of fields belonging to the same independent biological replicate; repeat for each replicate. Assign globally unique replicate IDs. Project JSON stores local paths and metadata, not images or review sessions.
2. Select image, set threshold/minimum area and optional isotropic μm/px; preview. Use raw, lossless single-frame RGB Transwell images only.
   Transwell defaults to purple-mask constrained green-channel LoG nuclear-center candidates; stained area is exported as an auxiliary metric. Select `regions` to use connected-area counting. LoG settings are calibrated to a 2048×1536 reference field and require visual/manual validation on each acquisition setup.
3. Drag a rectangle ROI; drag to paint/erase foreground or delete a connected region; undo up to 10 edits. Erase to separate touching regions; paint to connect them. With Watershed enabled, instance labels are retained; deleting an object removes its own label. Erase can split labels; added foreground islands receive separate labels. Zoom/pan pending.
4. Confirm review and export current bundle. Exports preserve before/after labels, ROI, overlay, measurements, hashes and edit log. Export before changing image/ROI/parameters. Saved bundles can be reopened with source, mask, file and audit verification; undo history begins afresh after reopening. A preset stores actual parameters; does not validate them.
5. Batch analysis snapshots a single parameter set, uses full-frame ROI for every field, and explicitly does not reuse current manual correction. It marks results unreviewed. Sequential CPU processing exports per-field bundles, failures, audit JSON and Excel with field and biological-replicate means. Incomplete replicate means are blank. To consolidate manually reviewed results, store one confirmed result directory per field under a common parent folder and use 汇总复核. Only verified matching project fields and the same parameters are accepted; duplicates/unconfirmed entries are rejected. Missing reviewed fields are listed; incomplete means remain blank.
6. Project/preset/output files are never overwritten by the software; use a new name for revisions.

The purple-score baseline and connected-region count are NOT validated individual-cell counts. Calibrate blinded representative images and lock parameters. Do not compare incompatible calibration/acquisition or use images with annotations/scale bars inside ROI. No unpublished data in public repo.

Stage 2 classical: select purple, Otsu (purple-score floor), local contrast, OpenCV HSV or LAB; optionally use marker Watershed. Default purple baseline unchanged. GUI, CLI, presets, review and Excel record selected algorithm. Local threshold can miss uniform interiors; compare masks before use. Max ROI pixels default 16 million; no silent quantitative downsampling. Optional local-model Cellpose/StarDist adapters and napari editor are available as experimental commands; real model and interactive tests pending. Multichannel, 3D, other assays, Windows EXE packaging and real-image validation pending. See docs/upstream-audit.md and docs/validation.md. No upstream source copied; license decision pending.

## Optional Stage 2 commands (experimental)
Install each optional engine in a separate environment; do not install everything on a low-memory laptop. No weights bundled; only use trusted local models with verified redistribution/use rights. Cellpose requires a compatible local v4 model, CPU default; StarDist requires a single-channel grayscale TIFF and local model directory. AI output is separate from desktop batch review at this stage.
```sh
python -m pip install -e ".[cellpose]"
bioimage-quant-advanced ai input.png --engine cellpose --model /path/to/trusted/model --output ai01
python -m pip install -e ".[stardist]"
bioimage-quant-advanced ai nuclei.tif --engine stardist --model /path/to/local/model_dir --output ai02
python -m pip install -e ".[viewer]"
bioimage-quant-napari /path/to/watershed_review --output /path/to/new_review
bioimage-quant-advanced compare input.png --output comparison01
bioimage-quant-advanced evaluate reference_labels.tif predicted_labels.tif
```
Compare optionally accepts --reference manual_labels.tif. Never infer biological accuracy from synthetic metrics. See docs/stage2.md.

Desktop 算法比较 runs ten variants on the full original image with the current complete parameters, optionally with independent reference labels; saves separate comparison files without touching current review. Optional napari runtime workflow exercises a real Qt label layer and export/reopen under software rendering. AI inference is still not validated.

## Stage 3 experimental assay runner
Open 常规实验 in desktop to create a JSON job template, use 添加样本/配对 to select local files, explicit EdU/timepoint pairs and optional exclusion masks, then edit parameters, then batch run. Or use `bioimage-quant-assay job.json --output run01`. Supports transwell, colony, scratch, scratch_pair and edu. CPU only; fixed settings per job, per-field labels/overlays/metrics/source hashes/methods, replicate workbook. This separate job editor is not yet a full visual assay-specific UI; outputs are unreviewed and are not connected to Stage 1 review bundles. See docs/stage3.md. No real-image accuracy claim.

Stage 3 review: run automatic batch, open each case with 打开复核, visually inspect source and edit integer labels (click brush/erase/delete/pick; switch paired timepoints or EdU signal). Confirm with reviewer ID. 汇总复核 reads only confirmed cases, recomputes metrics from final labels and original native data, exports separate reviewed Excel/bundles; unconfirmed/invalid cases are missing, incomplete replicates blank. Original files remain unchanged. One confirmation per case, no overwriting; rerun automatic batch to start a new review. No continuous brush/zoom in this editor yet. CLI: bioimage-quant-assay job.json --output reviewed01 --review-root auto01.

Stage 4 early: assay job types if (DAPI + signal), coloc (two aligned channels), nc (signal + explicit matching nuclei/cells label TIFFs). Native 8/16-bit YX or explicitly indexed CYX TIFF channels via image_channel/signal_channel in JSON. No implicit Z/T projection. IF supports review, coloc and nc require separate ROI/mask jobs. Scratch optional mode multiscale/gradient/entropy and factor; default fixed preserved. Cross-dataset comparison pending verification. See docs/stage4.md.

Stage 4.5 if_multi: 1–8 explicit registered nuclear-marker channels, shared nuclear labels, per-marker intensity and positivity, pairwise co-positive nuclear counts, separate channel selectors and label review. Names must be simple ASCII identifiers. Per-marker thresholds fixed from controls; not whole-cell segmentation or colocalization. Paired scratch saves later adaptive threshold separately.

Stage 5: ihc (H/DAB OD + tissue ROI), ihc_hscore (external cell masks), oil_red_o (red color ROI), bodipy/filipin (native fluorescence, optional cell labels). nc_auto uses a separate contiguous cell-body marker and DAPI seeded watershed; inspect candidate labels before use. All CPU. See docs/stage5.md. No real tissue/lipid validation or clinical use.

V0.6.1: bounded pointwise stain-unmixing temporary buffers, numeric scalar normalization in Excel/JSON, official BBBC039 split nucleus benchmark (validation selection, test evaluation). Workflow results pending verification. Not a whole-cell or protein-positive validation.

Stage 6–7: microglia (IBA1 + optional soma label TIFF, skeleton graph, morphology, Sholl); abeta (plaque candidate counts, area, fluorescence); amyloid_spatial (Aβ + marker_IBA1 + marker_CD68, optional cell labels, 2D overlap and disjoint plaque-neighborhood rings). CPU, explicit registration and native thresholds. Cell/plaque label correction recomputes results; marker threshold edits require new job. See docs/stage6-7.md. No biological validation or activation/uptake inference.

V0.7.1: vectorized Sholl crossings, soma/skeleton and marker merge overlays, separate field and independent replicate curve sheets. Incomplete/unsupported radii and rings are blank, not zero. Ring summaries pool nonoverlapping complete-support plaque shell pixels within a field; replicate means weight fields equally. Local reference evaluation: python benchmarks/microglia_local.py job.json --output report.json (independent instance labels required).

Stage 8–9: golgi dark foreground candidates with 2D skeleton/optional explicit soma Sholl; standalone manual spine trace/Western blot rectangle jobs via bioimage-quant-annotations job.json --output run01. Native intensity, explicit background, saturation flags, within-lane ratios, original hashes and overlays. No automatic spine classification, axon/dendrite distinction or band identification; visual annotation UI under development.

Modern workbench: bioimage-quant-gui. Categorized sidebar, editable parameter forms, sample table, original/overlay views, worker-based preview/batch and existing reviewed workflow; visual WB rectangle and spine point annotation. Advanced marker names and unsupported fields still available through imported job JSON; legacy desktop retained. Free research preview intent; public distribution requires license/dependency audit. See docs/desktop-release.md.

Windows preview workflow builds a portable onedir EXE and executes its own GUI + CPU analysis smoke test. No public release or claim of success until CI verified. Viewport zoom/pan and native image preview. Lane peak suggestions available in western.band_candidates (not yet wired into GUI). 

V0.8.3: quick-start window, persistent explicitly synthetic practice jobs, Chinese parameter guidance, side-by-side display comparison, continuous brush interpolation and stale preview guard. Preview comparison is display-only; native single view remains available. Public release still pending. Windows V0.8.2 frozen smoke passed (run 47663687020).

V0.8.4: actual demo-preview GUI regression, quick-start and processed comparison screenshots, Windows DPI-awareness request, automated distribution notice inventory and explicit public release gates. See docs/public-release-checklist.md.

V0.8.7: original toolbar icons, collapsible navigation, editable sample/channel table with explicit confirmation, bounded review zoom and native-coordinate brush, new label and mask-only display. No automatic channel guessing. Rectangular/polygon ROI drawing still pending; existing exclusion masks remain supported.

V0.8.8: per-field rectangular ROI selection on original pixels, source-preserving reanalysis, read-only replicate dot plot and descriptive group summaries with missingness. No inferential statistics; polygon ROI and integrated live preview remain pending.

V0.8.9 adds offline Chinese help (F1), contextual error guidance, reduced toolbar/row spacing and a compact-window GUI smoke test. See docs/使用手册.md. Research preview, not a validated public release.

V0.9.0 beta 1 engineering preview: per-user Inno Setup installer workflow (install, frozen GUI/CPU smoke, uninstall), local reference CSV validation CLI. Example: bioimage-quant-validate job.json reference.csv --metric object_count --output validation01. Reference columns group,replicate,field,value[,mask]. Independent replicate agreement, field mask evaluation, no automatic approval. See docs/validation-plan.md. No public release authorization.

V0.9.1 development: real ImageJ 1.54p Otsu/EDM/ParticleAnalyzer comparison on BBBC039 official 50-image test set, previously evaluated. Optional AI CPU acceptance on predeclared BBBC039 smoke subset using upstream weights (not bundled). Results pending CI. Prior Beta 1 installer install/start/CPU/uninstall passed (run 47668278747).

V0.9.2 development: BBBC039-style native Otsu nuclear segmentation selectable in EdU/IF/multichannel IF, with explicit ROI-only threshold and logged effective value. Fixed mode remains default; positive marker thresholds remain fixed. Reference preset factor .8, seed distance 14, min area 20, watershed enabled. Not a universal threshold or validation of positive marker classification.

ImageJ real 50-image comparison passed (run 47669406402). Region/object matching higher for the BioImage reference configuration; count error lower for ImageJ Otsu/EDM. StarDist tensorflow-cpu version metadata fixed after initial inference result export failure. Re-run required before claiming successful acceptance.

V0.9.3 adds 3 organelle/probe workbench modes: mitochondria (MitoTracker/TOM20 signal footprint, skeleton, branches and shape), puncta (LC3/lysosome etc candidate objects), ratio_image (JC-1 red/green corrected sums). Native channels, optional explicit cell masks, CPU, batch/review for mitochondrial/puncta labels. Ratio review requires ROI or cell-mask changes. Synthetic geometry tests only; no real MiNA cross-check yet. See docs/organelle.md.

V0.9.3 also adds a generic single-channel functional probe ROI/cell intensity mode (MFI independent of threshold), and records named ratio direction presets JC-1 red/green, C11-BODIPY green/red, mt-Keima acidic/neutral excitation or custom. No automatic channel detection or biological specificity inference.

V0.9.4: Masson, brightfield Sirius red, Nissl candidate objects, SA-beta-gal area, TTC with supplied hemisphere masks and calibrated section-series volumes, tandem LC3/mito-QC red-anchored puncta classification. All candidate estimates, no new real biological validation. See docs/tissue-tandem.md.

V0.9.4 adds TUNEL nuclear reporter preset, Live/Dead classification with supplied independent cell masks (four classes, explicit denominators), optional SA-beta-gal cell positivity with explicit cell labels. No clinical or mechanistic inference from stain alone.

V0.9.5: two-channel puncta centroid pairing, neurite/fiber 2D skeleton, local independent-reference error map and overlap-graph split/merge candidate reports, integrated validation CLI diagnostics and GUI. No inference of synaptic contact or phagocytosis. Real-image validation pending.

V0.9.6 development: AI algorithm laboratory for Transwell/colony. Bounded declarative recipes; optional OpenAI/DeepSeek official API visual advice with explicit consent, no key persistence; manual Codex/ChatGPT prompt export. Local calibration selects on calibration partition only, locks candidate and compares baseline/candidate on held-out independent repeats. No generated code execution, automatic activation or live OAuth yet. Windows package workflow manual-only by owner request. See docs/adaptive-agent.md.

Optional Codex CLI advisor via existing ChatGPT login, read-only ephemeral structured recipe output. Explicit consent, no direct token access. Actual account authentication/inference not yet tested. API and Codex adapter mock tests included; packaging remains manual-only.

V0.9.7: bounded composable segmentation stages (median RGB, threshold engine, ROI, opening, closing, small-hole filling, instance split), exposed in the normal stained assay and AI recipe whitelist. All new stages default off; original segmentation preserved. No new real-image accuracy claim or automatic package.

V0.9.7: separate calibration/holdout actions, local version snapshots and baseline rollback by exporting a new job. Packaging paused.

Bounded iterative local calibration: 1–3 rounds, at most 25 recipes including baseline, history and dependency fingerprint, no holdout feedback. First round may use AI proposals; later rounds deterministic local search. No automatic EXE packaging.

V0.9.8 source studio prototype: candidate Python source workspace, isolated Docker evaluation with immutable local image ID, fixed binary labels protocol, host-side metric calculation, calibration/holdout lock. Linux container smoke workflow; no candidate execution in host Python or automatic activation. Packaging paused.

V0.9.8 also adds GUI Algorithm Studio: Codex source suggestion (explicit consent, existing native CLI login), manual prompt/source import, preview, source snapshot, separate container calibration and holdout. Actual remote account inference untested; no automatic execution or promotion. Packaging remains paused.

Source trial now exports per-field candidate label TIFF, overlay, independent-reference error maps/object flags and source hashes, separate calibration and holdout folders. Actual Docker synthetic end-to-end CI added; no new real-image accuracy claim.

V0.9.9: opt-in bounded source iteration (initial candidate plus up to two Codex revisions), aggregate calibration-only feedback, baseline non-degradation gate, separate holdout, cooperative stop. No automatic production activation or packaging. Actual account inference untested.

Automatic source iteration GUI with explicit consent, progress and cooperative stop. Real-container synthetic two-round smoke uses mocked advisor, not live Codex. Packaging remains disabled on pushes.

Source Studio budget is user-configurable: positive total candidate count, optional total soft deadline (0 in UI = none), request timeout 1–1800s, targets and early-stop switch. Default GUI 5 candidates, 20 min. Own Codex login or official OpenAI/DeepSeek API key (memory-only) for source generation and revision. Provider/model compatibility and quota require live user testing. No packaging.

V0.9.10: registered reviewed custom source entry, independent test non-degradation/improvement gate, content hash and runtime/scale/filter checks, explicit batch authorization, immutable source snapshot, baseline task rollback. Transwell/colony only. No automatic activation or EXE package.

Source Studio registration/export/rollback buttons and explicit GUI custom-source execution confirmation; actual Docker registration and batch smoke on synthetic data with mocked advisor. No package.

Optional automatic visual feedback: after explicit opt-in, send a locally generated raw/overlay/error panel for the worst scored calibration field only. No holdout transmission. Custom HTTPS OpenAI-compatible Base URL for source advisor with explicit destination consent, no redirect/key persistence. User budget unchanged.

V0.9.11: local human-correction feedback library (calibration only), verified mask/ROI/source provenance, combined reference CSV with separately annotated independent test rows. Visual feedback opt-in and custom HTTPS source API. No new package.

V0.9.12 nuclear source optimization for EdU, IF, TUNEL and multi-marker IF: native 8/16-bit DAPI plane, isolated candidate labels, nucleus-only reference validation, host marker quantification unchanged. Rebuild Docker worker (protocol v2); older images fail closed. No new biological accuracy claim or package.

Synthetic native 16-bit nuclear fixtures test four assays and actual Docker IF registration/batch; marker values checked unchanged from raw signal. Rebuild worker before use.

Source Studio session usage ledger: request attempts, success/failure, provider/model, duration, image count, reported API token counts and unknown usage count; explicit JSON export, no key/prompt/image/source/endpoint. Codex token usage unknown, not estimated billing.

Current results-tab ChatGPT review uses OpenAI's Sign in with ChatGPT open-source OAuth plan-usage flow (loopback PKCE, OS credential store, token refresh, and the public Responses API). The older Codex CLI adapter is only for optional AI-laboratory assistance. See `docs/adaptive-agent.md` for transmission and consent limits.

V0.9.13: MitoTracker native-plane source optimization, connected network canonicalization, clDice and absolute footprint/skeleton length/branch/junction errors in calibration and independent registration gate. Native signal and host graph formulas preserved. No biological validation or package.

Mito source tests: thin branch loss despite high Dice, topology gate, connected-ID canonicalization, synthetic native uint16 register/batch/rollback with raw integrated signal equality. Real container CI included.

V0.9.14: IHC/Masson/Sirius Red custom positive stain segmentation; fixed tissue denominator, independently supplied tissue_mask CSV reference, Dice/area fraction/area error and IHC DAB IOD error; native host quantification preserved. No package.

Synthetic histology tests cover all three stain modes, fixed tissue denominator, IOD invariance and explicit tissue reference requirement; real Docker IHC batch test added. No real-image accuracy claim.

V0.9.15: IBA1 native-plane whole-cell instance source mode; independent whole-cell and soma reference labels; matched-instance centerline/soma Dice, morphology and Sholl errors; no external soma seeds in source mode. No package.

Synthetic IBA1 regression: wrong process ownership despite identical union mask, weak processes, independent soma masks and actual Docker registration/batch/rollback smoke. Not biological validation.

V0.9.16: MAP2/TUJ1 neurite network and single-channel PSD95/Synaptophysin/C1q/LC3 puncta candidate source optimization. Native 8/16-bit planes, separate network vs instance filters, topology and puncta area/raw integrated intensity error gate. No package.

Neurite/spot synthetic native 16-bit regression and real Docker smoke: dim branch recovery, touching distinct spot instances and raw integral unchanged, registration and rollback. Not biological validation.

V0.9.17 paired puncta: separate centroid pairing and bidirectional object/pixel overlap, nearest-neighbor distance, density, optional independently supplied channel instance masks. No package.

Paired source workflow: select two registered puncta algorithms independently, export batch job, explicit offline execution, separate independent test CSV with mask_a/mask_b; pair identity F1 and overlap-membership F1, percentage-point errors, raw hashes. No automatic paired-source tuning/promotion.

Pair source integration tested with separate synthetic single-channel registrations and an unseen synthetic dual-channel field; real Docker smoke. Same reference file path cannot be used as prediction labels. Mask copies still require independent provenance review.

## BioSlide Studio handoff (experimental)
Open `handoff.json` from the matching BioSlide target using the new import entry, or start with `--bioslide-handoff <path>`. Local hash and image structure verification; explicit mapping and parameter review. No automatic analysis, result return, or accuracy claim. No changes to frozen algorithm implementations. New CI pending.

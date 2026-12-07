# AI 10.6: BODIPY and tandem reporter adaptive prototype

Status: CPU assay implementation and synthetic regression tests committed; real-image accuracy, GUI controls, dual-channel correction workflow and source-registry acceptance pending. Do not publish accuracy claims or package an EXE from this checkpoint.

## Native fluorescence algorithm
Fixed thresholds remain default. Opt-in local_contrast computes ROI-masked grayscale opening and the positive native-intensity residual. A robust residual median + 1.4826 × MAD × noise_sigma is bounded below by contrast_floor. The original absolute raw threshold is also required. Window is a square in pixels, odd 3–101; select larger than target droplets/puncta using calibration images. Large structures, dense fields, borders, low SNR and uneven backgrounds still require visual review. Never compare display-normalized images or dynamically tune parameters using treatment labels. Original intensity measurements remain unchanged.

BODIPY 493/503: assay bodipy settings threshold_mode=local_contrast, background_window=31, contrast_floor=5, noise_sigma=3. These are starting settings only, not universal thresholds. Optional watershed and seed_distance remain available. Total area, mean/median area, per-cell candidate counts and positive cell percent (positive_cell_min_droplets, default 1) are reported; cell denominators require independent aligned cell labels. Unassigned droplets retained. Not cholesterol-specific and not C11-BODIPY oxidation analysis.

Tandem: assay tandem settings red_mode and green_mode (fixed/local_contrast independently), background_window, red_contrast_floor, green_contrast_floor, noise_sigma, optional watershed/seed_distance, red_background and green_background. Red anchors classification; green overlap zero = red-only, >= min_overlap_fraction = double positive, intermediate = ambiguous; unmatched green retained. Ratios exclude ambiguous and undefined denominator is blank. Native intensity and saturation metrics retained. Function supports independently corrected green label arrays; the batch runner also accepts a separate case.green_labels TIFF file with source hash; GUI label import and integrated dual-channel correction workflow are not yet wired. No automatic registration or mechanistic flux inference; require reporter controls, channel registration and acquisition consistency. Single snapshot cannot establish flux.

## Validation gates
- Run full pytest and GUI regressions; exercise batch export and independent red/green correction.
- Predeclare blinded calibration and held-out biological replicates; reference instance masks, annotation disagreements and pixel size recorded.
- BODIPY: instance F1, Dice, count and total area error, per-cell count error, size-stratified errors and native intensity invariance.
- Tandem: independent red/green segmentation F1, identity-matched class confusion matrix/F1, class count and ratio errors, ambiguous rate, registration and bleed-through stress tests.
- Report performance by independent sample; do not count multiple fields as independent biological replicates.
- No real-image validation completed. Do not substitute synthetic fixtures for experimental validation.

After this assay adaptation, freeze additional assay expansion and prioritize the shared algorithm management center, real image validation, and release quality. User-controlled AI budgets and explicit review/promotion remain required.

## Integration checkpoint (AI 10.6.3)
The previous CPU adaptive checkpoint passed Core tests on Windows/Linux, Python 3.11/3.12; Linux legacy GUI smoke passed (run 47839126958).
New work: modern parameter labels/defaults, explicit red/green input columns, independently editable red and green label layers with hash-audited reanalysis, BODIPY native-plane source studio calibration/holdout and registered isolated batch execution. Existing candidate registry entries must be revalidated after the studio fingerprint changes. Older red-only tandem review bundles are not accepted as two-layer review; redo review from the original baseline or rerun the automatic job.
Tandem class diagnostic helper compares identity-matched objects and counts separately and leaves undefined ratios blank. Full independent paired-source trial CLI/GUI, class-level acceptance and source registration for tandem remain pending; do not auto-promote two individually good single-channel algorithms. Three new synthetic integration tests added. New CI result pending; no real images, no live model calls and no EXE packaging at this checkpoint.

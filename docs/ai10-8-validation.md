# AI 10.8 validation campaign and evidence checkpoint

## Actual public-image result, 2026-12-07
Run https://github.com/xing9133/BioImage-Quant-Pro/actions/runs/47849099218 completed successfully. The predeclared default scratch settings (threshold .03, window 15, closing 3, vertical) were held fixed. BBBC019v2 official manual reference masks: https://bbbc.broadinstitute.org/BBBC019 (CC BY 3.0, credited to Petros Komoutsakos, Isaac P. Witz, Ilan Tsarfay, and Assaf Zaritsky; Ljosa et al., Nature Methods 2012).
| Subset | Evaluated / expected | Mean Dice | Median Dice |
| --- | ---: | ---: | ---: |
| Melanoma | 20/20 | 0.775636 | 0.852690 |
| HEK293 | 12/12 | 0.402513 | 0.393133 |
| MDCK | 14/14 | 0.254284 | 0.108077 |

All 46 fields completed; no calculation failures. All three subsets failed the provisional 0.90 mean Dice target. An engineering CI pass is not an accuracy pass. These are cross-subset exploratory comparisons, not evidence of prospective independent biological validation or time-series closure accuracy. Do not tune on these subsets and then call them unseen test sets. Investigate geometry, image texture, orientation, ROI assumptions on separate calibration material, and retain a new holdout. Full per-field JSON and archive SHA-256 are in the workflow artifact bbbc019-expanded-reference. No public raw image archives copied into the repository.

Earlier public evidence (not new results): BBBC039 50 official nucleus test images mean Dice .962737, Object F1 .897831; median absolute relative count error 7.78628%; see docs/validation-plan.md. Nucleus masks do not validate EdU/TUNEL positivity, marker intensity or LC3.

## Local campaign
Create plan.json with schema 1 and datasets array. Each dataset supplies id, data_kind (real/synthetic), origin, license_or_permission, mode (scalar/paired), job path and reference_csv path. Scalar mode also supplies the exact metric key. Job image paths must be absolute; job and reference CSV paths relative to the plan are permitted. Scalar CSV columns: group,replicate,field,partition,value[,mask]; paired CSV: group,replicate,field,partition,mask_a,mask_b. All rows partition=test. For tandem, mask_a=red and mask_b=green. Review annotation independence and coordinate alignment before freezing.
```json
{"schema":1,"datasets":[{"id":"bodipy-lab-holdout","data_kind":"real","origin":"USER_SUPPLIED_LOCAL_DATA","license_or_permission":"USER_CONFIRMED_PERMISSION","mode":"scalar","metric":"droplet_candidate_count","job":"bodipy-job.json","reference_csv":"bodipy-reference.csv"}]}
```
Example only, not an acquired dataset. Run:
```sh
python -m bioimage_quant.validation_campaign freeze plan.json locked.json
python -m bioimage_quant.validation_campaign run locked.json results --confirm-independent
```
Or use the new optimization and validation hub. Input files/reference masks and job config are hash-bound; failed datasets are reported separately. Synthetic counts never inflate declared real-image coverage. Data-kind and independence are user declarations, not certified by a hash. The campaign supports built-in jobs only; registered-source holdouts remain in the existing dedicated source studio. No automatic scientific acceptance, no remote AI or tuning. Scalar metrics require independent reference scalar values; instance labels must be independently generated. For binary masks, interpret overlap, not object identity.

## Remaining coverage
- Public scratch: additional 46 completed, failed provisional Dice criterion.
- Public nuclei: previous BBBC039 evaluation; no new nucleus test this round.
- Mammalian colony: public image and manual-count data DOI 10.34848/DSSJMY and 10.34848/A87IDN, paper DOI 10.1371/journal.pone.0354467; acquisition, reuse terms and exact count-to-image mapping unresolved.
- BODIPY: sample-image candidate https://github.com/maxBombrun/lipidDroplets (paper DOI 10.1002/cyto.a.23265); independent matching reference masks and redistribution terms not established. No new validated fields.
- Tandem LC3, Transwell, mitochondria, IBA1, PSD95/C1q, IHC/stains and other modules: obtain native images plus independent labels/scalar references and permission; not validated by the scratch/nucleus results. No real dataset is fabricated or replaced with synthetic images.
- No EXE packaging, no actual remote AI calls or credentials used. New core/GUI integration validation tracked separately.

## AI 10.8.1 scratch development
Previous final core and hub GUI passed (47850059535, 47849884845). Added opt-in robust_texture mode: ROI-valid percentile intensity normalization, masked local variance at three scales, valid-neighbor gradients, robust feature rescaling and fixed Otsu multiplier, bounded hole fill and largest connected candidate. No central-line requirement. Excluded pixels do not contribute to feature statistics. Existing fixed default unchanged. Constant-intensity/texture and near-empty/full candidates require review. This is an experimental candidate, not a validated universal algorithm.
The 46 already evaluated Melanoma/HEK293/MDCK images are now explicitly development-only. The new retrospective workflow 47850994005 compares fixed, multiscale, gradient, entropy and robust_texture using threshold .03, window 15, closing 3, factor 1 and vertical width convention. Per-mode Dice/IoU, area error percentage points, false-positive/negative pixels and abnormal fractions are retained. No per-image algorithm selection or automatic promotion. Results pending at this checkpoint.
Reserve BBBC019 Init (28 images from two single-well DA3 experiments; official https://bbbc.broadinstitute.org/BBBC019) for a locked cross-subset comparison only after candidate selection. Do not optimize using Init masks; it is the same public collection and only two experiments, not evidence of general prospective independent performance. Scatter and Microfluidics are not wound-healing assays and will not count as scratch validation.
Additional dataset screening: Shimasaki et al. dataset DOI 10.51021/data.csf.26377540.v1 includes phase contrast, fluorescence and ground-truth organelle masks; 13.65 GB total. Need verify BODIPY/mitochondria stain, mask provenance, reuse terms, individual file mapping and feasible subset before acquisition. Not new validated fields. Colony dataset DOI 10.34848/DSSJMY lists 20 public TIFF files but no selected license/custom terms on the dataset page; review permission and count-to-well correspondence before reuse/distribution. Tandem LC3 matched independent puncta reference remains unavailable.

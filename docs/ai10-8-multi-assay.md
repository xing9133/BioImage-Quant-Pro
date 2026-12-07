# AI 10.8.3.5–10.8.5 multi-assay checkpoint (2026-12-08)

## Actual public source results
Run 47941350750, report artifact 16113243133: eight distinct images computed, zero independent manual-reference fields newly validated. Earlier audit runs 47940779460 and 47941121719 contain the same examples and are not added to the eight. No raw images are bundled. A green CI status means the audit ran and returned its results, not that every source was complete or every segmentation accurate.

| Assay / source | Actual images | Evidence and observed result |
|---|---:|---|
| BODIPY, Bombrun et al. DOI 10.1002/cyto.a.23265, maxBombrun/lipidDroplets | 1 | 4032 x 3072 native uint16. Raw intensity minimum 207, median 251, max 4095. Fixed threshold 100: foreground 12,386,304 pixels (whole image), one candidate, Dice against authors' algorithm mask .042733. Local contrast default: 4,520 candidates, 2,020,190 foreground pixels, Dice .236120. External mask 270,431 pixels. Not a manual instance reference; no accuracy acceptance. |
| Yeast mtGFP, Vojtová et al. DOI 10.1038/s41598-024-81241-0, LMCF-IMG/Morphology_Yeast_Mitochondria | 1 | 1344 x 1024 uint16 MIP, raw min 205 and median 211. Fixed threshold 100 whole-image mask, external MitoSegNet mask Dice .018705. Retrospective ROI Otsu threshold 254: external-mask Dice .625329. Different organism/probe; not mammalian MitoTracker and not independent validation. Otsu compared in benchmark only, not new default. |
| Soft agar, Nima-Sarfaraz/SoftCount | 4 | HepG2 and Huh7, 2048 x 1536 RGB. Existing crystal-violet colony defaults gave zero candidates in all four. Not appropriate validation of adherent clonogenic assays. No manual counts. |
| Transwell, DOI 10.1371/journal.pone.0311419.s004, CC BY 4.0 | 2 | 4088 x 3072 RGB. Candidate counts 70 and 37, candidate area 2351 and 1161 px2. No known reference counts, no verified migration/invasion subgroup mapping; unclassified. Third file skipped at nested expansion budget; preserve failure. |

## Engineering changes
- Existing analysis manifests flag empty or >=95% foreground for BODIPY, Filipin, mitochondria, puncta, Transwell, colony, IBA1 and plaques. This is advisory, never replaces biological controls or human review. Default algorithms and measured values unchanged.
- New `channel_masks` mode in locked validation campaign: coloc mask_a and mask_b correspond to named A/B; amyloid_spatial mask_a=Aβ, mask_b=IBA1, mask_c=CD68. All are independently annotated, aligned binary TIFFs (0/1 or 0/255), within effective ROI. Evaluate each marker and each overlap, report Dice, IoU, area error, false-positive/negative pixels. Empty/empty Dice undefined; aggregate over complete independent replicates. Binary agreement is not cell-instance identity or intracellular localization.
- Existing scalar mode covers counts or scalar area and optional masks (connected component agreement not cell identity if binary); paired mode for LC3 and synaptic puncta requires independent instance masks of both channels. Paired validation is field-level; supplied cell labels do not establish per-cell accuracy. Native marker intensity and per-cell assignment need independent specific references.
- Campaign locks bind runtime fingerprint and all referenced input/mask hashes. Existing locks must be re-frozen under new runtime before accessing unseen test references; prior viewed test data cannot be made independent by re-freezing. Old custom source registrations require compatibility recheck.
- Validation center distinguishes public execution/external algorithm evidence from reference results.
- New channel test run 47941015394 passed. Latest complete regression including QC and catalog pending at checkpoint.

## Missing target-specific data
- IBA1/BODIPY and IBA1/CD68/Aβ: same native co-registered tissue channels and independent complete instance/marker references; Microcount Zenodo 23090918 candidate archive 10.6 GB, no verified selective mask pairing yet. No new tissue dual-marker reference fields.
- Adherent clonogenic: DOI 10.34848/DSSJMY images and 10.34848/A87IDN manual counts. Reuse permission and exact well mapping outstanding. Do not substitute soft agar or bacterial colonies.
- Transwell: second open dataset DOI 10.1371/journal.pone.0328881.s003 (Figshare 30117039, CC BY 4.0), RAR archive; individual image types and manual count/area linkage unresolved.
- LC3: CELLULAR (Zenodo 8315423, CC BY 4.0), 6,240 three-channel samples, 53 with annotated cell masks and cell-state classifications. Drosophila mRFP-EGFP-Atg8a, NOT mammalian mCherry-GFP-LC3, no independent punctum masks; large images.zip. May be useful for auxiliary cell-context testing, not LC3 punctum validation. No new LC3 real fields computed.
- Mammalian MitoTracker: MoDL candidate reference dataset not yet obtained/paired; yeast results cannot substitute.
Do not mark stages scientifically accepted. No additional experimental assay type or EXE packaging.

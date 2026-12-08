# P1–P5 performance and usability checkpoint
Previous Preview 1.6 core 47989842036 passed.
## P1–P3
DisplayCache is an in-process LRU of display rasters (64 MiB estimated raster storage, at most 4 entries; separate current-view/canvas memory). Normal file replacement/modification invalidates by size, timestamps and file identity. It is not a cryptographic source cache and is never used for quantitative analysis. Main raw view and comparison reuse it; formal loads still read and hash bytes. Native uint8/16 display stretch uses a chunked histogram and exact linear percentile lookup table instead of full float64 images. Simple CYX TIFF page-per-channel data can decode only one page; other layouts use original series decoding and copy the requested plane. No Z/T inference, no intensity rescaling or change to analysis thresholds. Whole compressed file bytes still read for hash. Native data and display pixel parity tested.
Actual Linux benchmark 48056822678 (synthetic 3 x 3072 x 4032 uint16 deflate TIFF; median elapsed, separate child peak RSS):
| Operation | Before ms | After ms | Speed ratio | Peak RSS before/after MiB |
|---|---:|---:|---:|---:|
| Display stretch | 219.968 | 44.280 | 4.968 | 542.254 / 266.738 |
| One channel decode | 193.742 | 102.928 | 1.882 | 500.152 / 412.184 |
| Repeated original display | 142.536 | 2.061 | 69.153 | 450.066 / 266.727 |
Exact output hashes matched. Cache timing includes one cold and three warm accesses; first cached load 170.003 ms. No claim of 69x end-to-end segmentation speedup. One Linux runner, OS cache and imports affect timing/memory. No Windows performance or biological accuracy claim. Benchmark predates additional conservative TIFF transform/dtype guard.
## P4
Stop button is cooperative at field boundaries for batch and review consolidation. Current field finishes; unstarted fields get explicit cancellation entries, completed results remain, partial Excel and batch_log.json status cancelled_partial written. Incomplete biological repeats have blank means. Progress reports actually attempted fraction, not 100% for stopped batch. No immediate interruption of running native computation, pause/resume, crash-safe checkpoint/restart or automatic retry yet. Existing normal failures still tracked.
## P5
Primary recommendation/calibration and auto preview stay visible; lower-frequency preset, lock, result dashboard, AI and feedback tools move into a collapsed section. Two-column secondary buttons. No functionality removed; minimum window geometry tested separately, not a full Windows DPI visual acceptance.
## Tests
Core display/cache tests 48056690443 passed; source sandbox 48056595821 passed. Batch stop core 48057025134 and GUI 48057163809 passed. Latest layout and aggregate regression separately tracked. No EXE package; no additional assay or new independent real-image reference.

# Preliminary audit 2026-12-06

| Upstream | Observed main SHA | License and decision |
|---|---|---|
| [napari](https://github.com/napari/napari) | f0ac11e29441470a2257cb008e0263755516ea44 | BSD-3-Clause; optional viewer |
| [CellProfiler](https://github.com/CellProfiler/CellProfiler) | 2bd785db66c65ad1834f2da35ab31d22fe3aa2cf | BSD 3-Clause with additional disclaimers in LICENSE; independent pipeline |
| [Cellpose](https://github.com/MouseLand/cellpose) | a54cb48849b7e225a81e8e43dcb042d42427f543 | BSD-3-Clause code; weights pending |
| [CytoKit](https://github.com/ther-185/CytoKit) | 09431260b4314c14d97d4c2c109a07ad4afe9c98 | MIT; adapt with attribution |
| [QuPath](https://github.com/qupath/qupath) | ea472e91884ab5b321f888fe4a32d1cdfd35d622 | GPL-3.0; external process, compliance review |
| [MicrogliaMorphology2](https://github.com/ciernialab/MicrogliaMorphology2) | ab9e71dda58e8a591aaae1773cc8627c634f1879 | no explicit root license found; do not copy pending permission |

Reviewed napari pyproject.toml; CellProfiler identifyprimaryobjects.py; Cellpose models.py; CytoKit Transwell/cellpose_count.py and Cell Scratch/scratch_0h.ijm; QuPath LICENSE and root module layout; MicrogliaMorphology2 Program2.4.2 macro. CytoKit assumes GPU and empirical diameter from image dimensions; scratch macro forces a center strip and uses fixed coordinates. Microglia macro includes soma-seeded watershed, calibration, skeleton and secondary-channel metrics. Reference DOI 10.1523/ENEURO.0014-24.2024. Partial review, not full legal or runtime audit. No upstream code or weights copied. Verify transitive dependencies, Qt, data and weights before distribution.

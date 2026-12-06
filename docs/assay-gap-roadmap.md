# Gap audit after organelle extension
Prioritize missing measurement primitives, not a separate implementation for each antibody/dye.
Implemented in V0.9.3 development: 2D mitochondrial network, generic puncta, relative two-channel corrected ratio, native single-channel probe intensity. Existing IF, colocalization, ROI and cell masks reusable.
Next high-value additions:
- Tandem mCherry-GFP-LC3/mito-QC object matching (red-only vs double-positive, explicit resolution and pH controls); TOM20/lysosome/LC3 organelle-specific spatial assignment; no flux conclusion from a single snapshot.
- TUNEL, Ki67, PCNA and live/dead cell classification presets; explicit compartment and denominator; DAPI cell-count proxy not equivalent to full cell count.
- Masson, Sirius red collagen segmentation and tissue fraction; H&E injury annotation, Nissl neuron counts, TTC infarct volume with section spacing/edema correction, PAS-positive tissue; stain-specific calibration and independent validation.
- Immunofluorescence synaptic puncta association (PSD95/Synapsin, C1q/PSD95, CD68/PSD95); spot distances and one-to-one matching; 2D overlap is not synapse count/phagocytosis proof.
- TEM mitochondrial cristae/area and autophagosome morphology semi-automatic annotation; unbiased sampling.
- Calcium/ROS time-series F/F0 and deltaF/F0, motion registration, cell tracking, time-series migration, FRAP; 3D z-stack support and isotropic/anisotropic calibration.
- SA-beta-gal positive-cell fraction; vessel density/branching for tube formation; histology injury scores only user-defined/manual or independently trained validated models.
- Flow cytometry, Seahorse OCR/ECAR and qPCR are different data domains; avoid duplicating other tools here.
No new biological accuracy claims; validate MitoTracker/ratio/puncta with representative reference masks, MiNA/Fiji and independent replicates. Current release engineering (CPU, installer, license, optional AI UI) continues; advanced 3D/time-series postponed to avoid indefinite beta expansion.

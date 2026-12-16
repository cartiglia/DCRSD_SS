# DCRSD_SS — DC-RSD Surface Simulator

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25294742.svg)](https://doi.org/10.5281/zenodo.25294742)

A ROOT-based GUI simulation of signal sharing on **DC-coupled Resistive Silicon
Detectors (DC-RSD)** with a 4×4 pixel layout and optional resistive strips.

The simulator:

- solves Kirchhoff's current law on a sparse 2D resistive network
  (301×301 grid, sparse decomposition cached on disk);
- computes charge-sharing templates for each hit position in the central pixel;
- reconstructs hit positions with a template-based χ² minimisation, with laser
  (fixed charge) or MIP (Landau-fluctuating charge) modes and Gaussian noise;
- produces resolution maps and Gaussian / Student's t resolution fits;
- computes inter-electrode resistances (Kelvin method) and signal leakage to
  the outer pixels.

The physics model is described in the technical note
[`RSD_model_note.pdf`](RSD_model_note.pdf) (LaTeX source: `RSD_model_note.tex`).

## Requirements

- [ROOT](https://root.cern) 6

## Run

```sh
git clone https://github.com/cartiglia/DCRSD_SS.git
cd DCRSD_SS
root DCRSD_SurfaceSimulator.c
```

All parameters are set from the GUI. Parameter sets can be saved and loaded
as text files in `ConfigFiles/` (default: `ConfigFiles/DCRSD_config.txt`);
the folder ships with several example configurations.

The simulator creates cache folders in the working directory (e.g.
`rsd_cache/` for the matrix decompositions) to speed up later runs with the
same parameters.

## Study macros

The repository also contains the batch macros used for the studies in the
accompanying paper. They create the simulator panel and drive it from code;
see the header of each file for parameters and usage.

| Macro | Purpose |
|-------|---------|
| `RunGridConvergence.C` | grid-convergence study (grid spacing h = p/50, p/100, p/200) |
| `RunDomainSize.C` | domain-size convergence (NP×NP pixel arrays) and finite trench conductance |
| `RunTransientCheck.C` | check of the quasi-static approximation (static vs transient sharing) |
| `RunStructureScan.C` | comparison of inter-electrode structures (trench, none, resistive strips) vs R_in |
| `PlotStructureScan.C` | figures from the output of `RunStructureScan.C` |
| `RunStripLimit.C` | limit check: resistive strip → no-structure case |
| `RunRobustness.C` | robustness of the structure ranking against detector parameters |
| `RunACScan.C` | small-signal input admittance Y(f) = G + j2πfC of an electrode |
| `RunCalibInjection.C` | calibration injection with FAST3-like amplifiers |
| `ExportSheetMaps.C` | export of the sheet-resistance maps used by the network |
| `ExportSimTemplates.C` | simulated charge-sharing templates for the test-beam sensors |
| `ExportTransientTemplate.C` | transient (peak-amplitude) sharing templates |
| `ExportWaveforms.C` | electrode waveforms from the transient model (Cramér–Rao study) |

`ACScan_nd50.root` and `ACScan_nd100_1GHz.root` are outputs of `RunACScan.C`.

## Citation

If you use DCRSD_SS in your work, please cite it:

N. Cartiglia, *DCRSD_SS: a simulator for signal sharing on DC-coupled
Resistive Silicon Detectors*,
[doi:10.5281/zenodo.25294742](https://doi.org/10.5281/zenodo.25294742)
(all versions; v1.0: [doi:10.5281/zenodo.25294743](https://doi.org/10.5281/zenodo.25294743)).

See also `CITATION.cff`.

## License

Released under the MIT License — see `LICENSE`.
Copyright (c) 2026 Nicolo Cartiglia.

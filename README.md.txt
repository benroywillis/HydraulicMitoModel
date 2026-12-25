# Mitochondria Hydraulic Model
This repository contains a computational model for a hydraulic model proxy to mitochondrial lab-bench experiments.

## Layout
- `Matlab/Flux`, `Matlab/Power`: the Matlab source and its stored results (.xlsx), from `2025_Hydraulic_Model_Final`
  (`2025_Hydr_Model - Flux` and `- Power`).
- `Python`: the Python port. `Ode15s.py` holds the SciPy replacement for Matlab's `ode15s`; `Protocols.py` has one entry
  per Matlab driver script.

`A_ProExFlux3min.m` and `A_ProExFlux3minNoCHO.m` both write to `ExcelProExFlux3min.xlsx`. Here the two results are kept
apart: `ExcelProExFlux3min.xlsx` is the normal-fuel run (from `2026_Manuscript_incl_Code/2026_FluxModel`), and
`ExcelProExFlux3minNoCHO.xlsx` is the no-CHO run (found under the shared name in `2025_Hydr_Model - Flux`).

## Use
Needs numpy, scipy, openpyxl, and matplotlib for `--plot`.

    cd Python
    python HydraulicModel.py ProExFlux3min --plot
    python CompareToMatlab.py --verbose

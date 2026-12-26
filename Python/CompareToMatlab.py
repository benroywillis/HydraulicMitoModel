"""Compare the Python port with the stored Matlab results.

    python CompareToMatlab.py [--tol 0.1] [--verbose] [protocol ...]

Compares, as a percentage of each Matlab value (--tol 0.1 accepts +/-0.1%):
  fluxes  all 8 pipe flows at the end of each stage
  tanks   all 6 tank levels at the end of each stage
  course  NADH, PMF, ATP and PCR levels over the whole run (every 30th Matlab step)
"""
import argparse
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import openpyxl

from Fluxes import FLUX_NAMES
from HydraulicModel import MATLAB, TANK_NAMES, simulate
from Protocols import PROTOCOLS

# Workbook, Jarray block, Tankarray block (None where Matlab did not store it here).
STORED = {
    "ProExFlux3min":      ("Flux/ExcelProExFlux3min.xlsx",      "L5:S9",    "L13:Q17"),
    "ProExFlux3minNoCHO": ("Flux/ExcelProExFlux3minNoCHO.xlsx", "L5:S9",    "L13:Q17"),
    "ProExFlux6min":      ("Flux/ExcelProExFlux6min.xlsx",      "L4:S8",    "N13:S17"),
    "10stageFlux":        ("Flux/Excel10stage.xlsx",            "L4:S13",   "L18:Q27"),
    "KineticsFlux":       ("Flux/ExcelKINFlux.xlsx",            "X4:AE13",  None),
    "Vmax90secFlux":      ("Flux/ExcelVmax90secFlux.xlsx",      "T4:AA13",  "T17:Y26"),
    "BoltFlux":           ("Flux/ExcelBoltFlux.xlsx",           "T4:AA13",  "T17:Y26"),
    "ProExPower":         ("Power/E_ExcelDataPower.xlsx",       "L4:S8",    None),
    "KineticsPower":      ("Power/ExcelKINPower.xlsx",          "T4:AA13",  None),
    "Vmax90secPower":     ("Power/ExcelVmax90secPower.xlsx",    "T4:AA13",  "T17:Y26"),
}

# Cells that are not solver output: (row, columns). In this workbook the t=180
# Jck cell is a formula pointing at a curve fit, and Jatp is a sum that uses it.
NOT_SOLVER_OUTPUT = {"Vmax90secPower": (0, [6, 7])}


def block(ws, ref):
    return np.array([[float(c.value) for c in row] for row in ws[ref]])


def load_stored(name):
    path, flux_ref, tank_ref = STORED[name]
    ws = openpyxl.load_workbook(MATLAB/path, data_only=True, read_only=True).worksheets[0]
    course = []
    for row in ws.iter_rows(min_row=3, max_col=5, values_only=True):
        if not all(isinstance(v, (int, float)) for v in row):
            break
        course.append(row)
    return block(ws, flux_ref), block(ws, tank_ref) if tank_ref else None, np.array(course)


def percent_difference(python, matlab):
    """100*(python - matlab)/|matlab|; where Matlab is 0, 0 if equal and inf if not."""
    diff = python - matlab
    percent = np.where(diff == 0, 0.0, np.inf)
    np.divide(100*diff, np.abs(matlab), out=percent, where=matlab != 0)
    return percent


def compare(name):
    """Return {kind: (Python values, Matlab values, column names, times)}."""
    fluxes, tanks, course = load_stored(name)
    r = simulate(name)
    if name in NOT_SOLVER_OUTPUT:
        row, columns = NOT_SOLVER_OUTPUT[name]
        fluxes[row, columns] = np.nan
    out = {"fluxes": (r.J_end, fluxes, FLUX_NAMES, r.t_end)}
    if tanks is not None:
        out["tanks"] = (r.x_end, tanks, TANK_NAMES, r.t_end)
    t = course[:, 0]
    model = np.column_stack([np.interp(t, r.t, r.x[:, i]) for i in range(2, 6)])
    out["course"] = (model, course[:, 1:], TANK_NAMES[2:], t)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("protocols", nargs="*", metavar="protocol")
    parser.add_argument("--tol", type=float, default=0.1,
                        help="largest acceptable difference, in percent (default 0.1)")
    parser.add_argument("--verbose", action="store_true", help="list each value over tolerance")
    args = parser.parse_args()
    names = args.protocols or list(PROTOCOLS)
    if unknown := set(names) - set(PROTOCOLS):
        parser.error(f"unknown protocol(s): {', '.join(sorted(unknown))}")

    failed = False
    print(f"{'protocol':20}{'kind':8}{'n':>6}{'max diff %':>12}  worst at        over {args.tol:g}%")
    with ProcessPoolExecutor() as pool:
        for name, result in zip(names, pool.map(compare, names)):
            for kind, (python, matlab, columns, t) in result.items():
                diff = percent_difference(python, matlab)
                over = np.argwhere(np.abs(diff) > args.tol)
                i, j = np.unravel_index(np.nanargmax(np.abs(diff)), diff.shape)
                print(f"{name:20}{kind:8}{np.isfinite(diff).sum():6}{abs(diff[i, j]):12.2g}  "
                      f"{columns[j]:4} t={t[i]:<8.6g} {len(over) or 'ok'}")
                failed |= len(over) > 0
                if args.verbose:
                    for a, b in over:
                        print(f"    {columns[b]} t={t[a]:g}: Python {python[a, b]:.6g}, "
                              f"Matlab {matlab[a, b]:.6g} ({diff[a, b]:+.3g}%)")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())

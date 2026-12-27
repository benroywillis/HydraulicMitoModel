"""Run a protocol end to end, as the Matlab driver scripts do.

    python HydraulicModel.py ProExFlux3min [--csv out.csv] [--plot]
"""
import argparse
from collections import namedtuple
from functools import partial
from pathlib import Path

import numpy as np
import openpyxl

from Fluxes import FLUX_NAMES, Fluxes
from Metabolites import Metabolites
from Ode15s import ode15s
from Protocols import PROTOCOLS

MATLAB = Path(__file__).resolve().parent.parent / "Matlab"
LOADING = {"flux": MATLAB/"Flux"/"LoadingFlux.xlsx", "power": MATLAB/"Power"/"LoadingPower.xlsx"}

TANK_NAMES = ["FAT", "CHO", "NADH", "PMF", "ATP", "PCR"]
XO = [8.1, 10, 8, 8, 7.5, 7.5]  # set in every script, overriding the workbook's C3:C8

# t, x, J: every solver step. t_end, x_end, J_end: the last step of each stage.
Result = namedtuple("Result", "t x J t_end x_end J_end")


def load_param(model):
    """param = xlsread(filename,'H3:H16')"""
    ws = openpyxl.load_workbook(LOADING[model], data_only=True).worksheets[0]
    return [float(row[0].value) for row in ws["H3:H16"]]


def simulate(name, **solver_options):
    protocol = PROTOCOLS[name]
    base = load_param(protocol.model)
    demand_index = 11 if protocol.model == "flux" else 12
    rhs = partial(Metabolites, model=protocol.model)

    xo, start = XO, 0.0
    ts, xs, Js = [], [], []
    for stage, (duration, activation, demand) in enumerate(protocol.stages):
        param = list(base)
        for i, factor in protocol.scale.items():
            param[i] *= factor[stage] if isinstance(factor, (list, tuple)) else factor
        for i in (1, 2, 3):  # Cpdh, Cetc, Cva
            param[i] *= activation
        param[demand_index] *= demand

        t, x = ode15s(rhs, [0, duration], xo, param, **solver_options)
        ts.append(t + start)
        xs.append(x)
        Js.append(np.array([Fluxes(row, param, protocol.model) for row in x]))
        xo = x[-1]
        start += duration

    return Result(np.concatenate(ts), np.concatenate(xs), np.concatenate(Js),
                  np.array([t[-1] for t in ts]), np.array([x[-1] for x in xs]),
                  np.array([J[-1] for J in Js]))


def plot(name, r):
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 4, figsize=(14, 6), sharex=True, constrained_layout=True)
    for ax, i in zip(axes[0], (7, 0, 1, 3)):
        ax.plot(r.t, r.J[:, i])
        ax.set_ylabel(f"{FLUX_NAMES[i]} (mL H2O/sec)")
    for ax, i in zip(axes[1], (2, 3, 4, 5)):
        ax.plot(r.t, r.x[:, i])
        ax.set(ylabel=f"{TANK_NAMES[i]} (m)", xlabel="Time (sec)")
    fig.suptitle(name)
    plt.show()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("protocol", choices=PROTOCOLS)
    parser.add_argument("--csv", help="write every solver step to this file")
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()

    r = simulate(args.protocol)
    names = ["t"] + TANK_NAMES + FLUX_NAMES
    print("End of each stage (tanks in m, fluxes in mL H2O/sec)")
    print(" ".join(f"{n:>9}" for n in names))
    for row in np.column_stack([r.t_end, r.x_end, r.J_end]):
        print(" ".join(f"{v:9.4f}" for v in row))
    if args.csv:
        np.savetxt(args.csv, np.column_stack([r.t, r.x, r.J]), delimiter=",",
                   header=",".join(names), comments="")
    if args.plot:
        plot(args.protocol, r)


if __name__ == "__main__":
    main()

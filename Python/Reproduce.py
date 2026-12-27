"""Reproduce every figure and table of the manuscript that comes from the model.

    python Reproduce.py

Writes to results/python, next to the Matlab and Python folders:
  *.png       the figures
  *.csv       the tables, with more digits than the manuscript prints

Matlab/Reproduce.m does the same from the Matlab scripts, so keep the names of
tables, rows and columns alike.

If the main folder has a file ManuscriptValues.csv, with the numbers printed in the
manuscript (element,row,column,value), this also writes Checks.csv, which puts each
of them beside the model's.
"""
import csv
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from FitKinetics import first_order, fit_all, on_response, on_vs_off
from Fluxes import FLUX_NAMES, Fluxes
from HydraulicModel import TANK_NAMES, load_param, simulate

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT/"results"/"python"
PRINTED = ROOT/"ManuscriptValues.csv"

RUNS = ["ProExFlux3min", "ProExFlux3minNoCHO", "ProExFlux6min", "S8bFlux",
        "Vmax90secFlux", "Vmax90secPower", "KineticsFlux", "KineticsPower"]
BOX, PDH, ETC, VA, HL, SO, CK, ATPASE = range(8)
FAT, CHO, NADH, PMF, ATP, PCR = range(6)

G = 9806                       # Pa per m of water
PO = 28                        # ergometer power at VO2max (W)
VMAX = [3, 25, 50, 75, 100]    # % of Vmax in each stage
HELGE_VMAX = [3, 25, 65, 85, 100]
HELGE_RQ = [0.82, 0.83, 0.88, 0.91]  # Helge et al., rest to 85%; not model output


# ---------------------------------------------------------------- calculations

def watts(flow, level):
    """Power of a flow (mL/sec) falling from a level (m)."""
    return flow*level*G/1e6


def conductance(flow, before, after):
    """nG, from a flow (mL/sec) and the levels (m) at each end of its pipe."""
    return flow*1000/(G*(before - after))


def oxphos_conductance(r):
    x, J = r.x_end, r.J_end
    fuel = conductance(J[:, BOX], x[:, FAT], x[:, NADH]) + conductance(J[:, PDH], x[:, CHO], x[:, NADH])
    etc = conductance(J[:, ETC], x[:, NADH], x[:, PMF])
    va = conductance(J[:, VA], x[:, PMF], x[:, ATP])
    return 1/(1/fuel + 1/etc + 1/va)


def fuel_table(r):
    """Tables 9A, 9B and S8b."""
    atp, J = r.x_end[:, ATP], r.J_end
    return np.column_stack([J[:, BOX], J[:, PDH], J[:, VA], atp, atp*G/1000, watts(J[:, VA], atp)])


def efficiency_table(r):
    """Table 11. Efficiency = power conserved as ATP / (conserved + lost in the drop to the ATP tank)."""
    x, J, atp = r.x_end, r.J_end, r.x_end[:, ATP]
    ck, oxphos = watts(J[:, CK], atp), watts(J[:, VA], atp)
    ck_lost = watts(J[:, CK], x[:, PCR] - atp)
    oxphos_lost = watts(J[:, BOX], x[:, FAT] - atp) + watts(J[:, PDH], x[:, CHO] - atp)
    both = ck + oxphos
    return np.column_stack([ck, oxphos, both, ck/(ck + ck_lost), oxphos/(oxphos + oxphos_lost),
                            both/(both + ck_lost + oxphos_lost)])


def rq(r):
    box, pdh = r.J_end[:, BOX], r.J_end[:, PDH]
    return (0.7*box + pdh)/(box + pdh)


def ck_peaks(r):
    """Largest CK flow after each change of demand: rows are exercise stages, columns ON and OFF."""
    peaks = [np.abs(r.J[(r.t > 360*i) & (r.t <= 360*(i + 1)), CK]).max() for i in range(1, 9)]
    return np.reshape(peaks, (4, 2))


def activation(level):
    """Fraction to which an ATP level opens the PDH pipe (S3b) and the VA pipe (S4)."""
    param = load_param("flux")
    J = Fluxes([8.1, 10, 8, 9, level, level], param)
    return J[PDH]/1e6/(G*(10 - 8)*param[1]), J[VA]/1e6/(G*(9 - level)*param[3])


def make_tables(runs, fits):
    """Return {name: (columns, row names, values)}."""
    pro, sprint = runs["ProExFlux3min"], runs["Vmax90secFlux"]
    seconds = [f"{t:g}" for t in sprint.t_end - sprint.t_end[0]]
    last_x, last_J = pro.x_end[-1], pro.J_end[-1]
    fat, cho = watts(last_J[BOX], last_x[FAT]), watts(last_J[PDH], last_x[CHO])
    mito = watts(last_J[VA], last_x[ATP])

    fuel = ["Jbox", "Jpdh", "Jva", "ATP (m)", "ATP (J/L)", "P_MITO (W)"]
    kinetics = ["J0", "tau (sec)", "k (1/min)", "R2", "half time (sec)"]
    recovery = ["tau (sec)", "R2", "PCr0 (m)", "PCrss (m)", "dPCr (m)"]

    def response(run, quantity):
        j0, jss, tau, r2 = fits[run, quantity]
        return [j0, tau, 60/tau, r2, np.log(2)*tau]

    def recoveries(run):
        rows = [fits[run, f"PCR rec. {i}"] for i in (1, 2, 3, 4)]
        return [[tau, r2, j0, jss, jss - j0] for j0, jss, tau, r2 in rows]

    tables = {
        "Figure 6": (["RQ"], HELGE_VMAX, rq(runs["ProExFlux6min"])[:, None]),
        "Figure 7": (["level (m)"], ["NADH at rest", "ATP at VO2max"], [[pro.x_end[0, NADH]], [last_x[ATP]]]),
        "Table 7": (["OxPhos conductance (nG)"], VMAX, oxphos_conductance(pro)[:, None]),
        "Table 8": (["flow (mL/sec)", "power (W)"], ["BOX", "CHO", "ATP"],
                    [[last_J[BOX], fat], [last_J[PDH], cho], [last_J[VA], mito]]),
        "S7": (["value"], ["CHO flow (mL/sec)", "FAT power (W)", "CHO power (W)", "Total fuel power (W)",
                           "P_MITO (W)", "OxPhos efficiency", "Contractile efficiency", "Mechanical efficiency"],
               [[v] for v in (last_J[PDH], fat, cho, fat + cho, mito, mito/(fat + cho), PO/mito, PO/(fat + cho))]),
        "Table 9A": (fuel, VMAX, fuel_table(pro)),
        "Table 9B": (fuel, VMAX, fuel_table(runs["ProExFlux3minNoCHO"])),
        "Table 11": (["P_CK (W)", "P_OxPhos (W)", "P combined (W)", "Eff CK", "Eff OxPhos", "Eff combined"],
                     seconds, efficiency_table(sprint)),
        "Table 12A": (recovery, [1, 2, 3, 4], recoveries("KineticsFlux")),
        "Table 12B": (recovery, [1, 2, 3, 4], recoveries("KineticsPower")),
        "Figure 14": (kinetics, ["Jva", "Jck"], [response("Vmax90secFlux", q) for q in ("Jva", "Jck")]),
        "Figure 17": (kinetics, ["Jva", "Jck"], [response("Vmax90secPower", q) for q in ("Jva", "Jck")]),
        "S8b": (fuel, VMAX, fuel_table(runs["S8bFlux"])),
        "S9a": (kinetics, ["Flux DGATP", "Power DGATP"],
                [response("Vmax90secFlux", "DGATP"), response("Vmax90secPower", "DGATP")]),
        "S9b": (["tau (sec)", "R2"], [f"{m} {q}" for m in ("Flux", "Power") for q in ("Jbox", "Jpdh")],
                [fits[f"Vmax90sec{m}", q][2:] for m in ("Flux", "Power") for q in ("Jbox", "Jpdh")]),
        "S9c": (["flux ON", "flux OFF", "power ON", "power OFF"], [1, 2, 3, 4],
                np.hstack([ck_peaks(runs["KineticsFlux"]), ck_peaks(runs["KineticsPower"])])),
    }
    taus = {}
    for run, stage, quantity, on, off in on_vs_off(runs):
        taus.setdefault(f"{run} {quantity} stage {stage}", [on, off, on/off])
    tables["S9c tau"] = (["ON tau (sec)", "OFF tau (sec)", "ON/OFF"], list(taus), list(taus.values()))
    return tables


# --------------------------------------------------------------------- figures

INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
VIOLET, RED = "#6a4ce2", "#ec4647"
LINE = dict(color=INK, lw=1.6)
DOTS = dict(color=INK, ls="", marker="o", ms=5, mfc="none", mew=1.3)
SIM = dict(color=INK, ls="", marker="o", ms=5, label="Sim")
FIT = dict(color=RED, ls="", marker="o", ms=7, mfc="none", mew=1.5, label="Fit")

FLOW, LEVEL, TIME, EXERCISE = "mL H2O/sec", "m", "Time (sec)", "Exercise time (sec)"


def panel(title, ylabel, xlabel, *series, xlim=None, ylim=None, note=None,
          legend="center right"):
    return dict(title=title, ylabel=ylabel, xlabel=xlabel, series=series, xlim=xlim, ylim=ylim, note=note,
                legend=legend)


def draw(name, panels, columns):
    rows = -(-len(panels)//columns)
    fig, axes = plt.subplots(rows, columns, figsize=(3.3*columns, 2.9*rows), squeeze=False,
                             constrained_layout=True)
    for ax, p in zip(axes.flat, panels):
        for x, y, style in p["series"]:
            ax.plot(x, y, clip_on=False, zorder=3, **style)
        ax.set_title(p["title"], fontsize=10, color=INK)
        ax.set_xlabel(p["xlabel"], fontsize=9, color=MUTED)
        ax.set_ylabel(p["ylabel"], fontsize=9, color=MUTED)
        ax.set(xlim=p["xlim"], ylim=p["ylim"])
        ax.grid(axis="y", color=GRID, lw=0.7)
        ax.tick_params(labelsize=8, colors=MUTED)
        ax.spines[["top", "right"]].set_visible(False)
        if sum("label" in style for _, _, style in p["series"]) > 1:
            ax.legend(fontsize=8, frameon=False, loc=p["legend"])
        if p["note"]:
            ax.text(0.97, 0.30, p["note"], transform=ax.transAxes, ha="right", va="top", fontsize=8, color=INK)
    fig.suptitle(name, fontsize=11, color=INK)
    fig.savefig(OUT/f"{name.replace(' ', '')}.png", dpi=150)
    plt.close(fig)


def flow_panels(r, flows, style=LINE, ends=False):
    t, J = (r.t_end, r.J_end) if ends else (r.t, r.J)
    return [panel(FLUX_NAMES[i], FLOW, TIME, (t, J[:, i], style), ylim=(0, 1250)) for i in flows]


def level_panels(r, tanks=(NADH, PMF, ATP, PCR), low=5, start=0):
    use = r.t >= start
    return [panel(TANK_NAMES[i], LEVEL, TIME, (r.t[use], r.x[use, i], LINE), ylim=(low, 8.5)) for i in tanks]


def fit_panel(run, name, quantity, fits, ylim):
    t, y = on_response(run, quantity)
    if quantity == "Jck":
        t, y = t[1:], y[1:]
    j0, jss, tau, r2 = fits[name, quantity]
    return panel(quantity, FLOW, EXERCISE, (t, y, SIM), (t, first_order(t, j0, jss, tau), FIT), ylim=ylim,
                 note=f"tau = {tau:.1f} sec\nR2 = {r2:.3f}")


def supply_and_demand(t, demand, mito, ck, ylabel, letter, ylim, marker):
    style = dict(lw=1.6, marker=marker, ms=4)
    return panel(f"ATP {'flow' if letter == 'J' else 'power'}", ylabel, EXERCISE,
                 (t, demand, dict(color=VIOLET, label=f"{letter}atp", **style)),
                 (t, mito, dict(color=RED, label=f"{letter}va", **style)),
                 (t, ck, dict(color=INK, ls="--", label=f"{letter}ck", **style)), ylim=ylim)


def make_figures(runs, fits):
    pro, helge = runs["ProExFlux3min"], runs["ProExFlux6min"]
    draw("Figure 6", [panel("Fuel selection", "RQ", "% of Vmax",
                            (HELGE_VMAX, rq(helge), dict(DOTS, ms=7, label="Model")),
                            (HELGE_VMAX[:4], HELGE_RQ, dict(color=RED, ls="", marker="o", ms=4, label="Helge et al.")),
                            xlim=(0, 105), ylim=(0.7, 1), legend="upper left")], 1)
    draw("Figure 7", flow_panels(pro, (ATPASE, BOX, PDH, VA)) + level_panels(pro), 4)
    no_cho = runs["ProExFlux3minNoCHO"]
    draw("Figure 10", flow_panels(no_cho, (ATPASE, BOX, PDH, VA)) + level_panels(no_cho, low=3), 4)

    flux, power = runs["Vmax90secFlux"], runs["Vmax90secPower"]
    draw("Figure 12", flow_panels(flux, (ATPASE, VA, CK), DOTS, ends=True) + [panel(
        "Jva + Jck", FLOW, TIME, (flux.t_end, flux.J_end[:, VA] + flux.J_end[:, CK], DOTS), ylim=(0, 1250))]
        + level_panels(flux, start=130), 4)

    t, x = (flux.t_end - 180)[1:], flux.x_end[1:]
    oxphos, ck = G*(x[:, NADH] - x[:, ATP]), G*(x[:, PCR] - x[:, ATP])
    draw("Figure 13", [
        panel("Both pathways", "Disequilibrium (Pa or J)", EXERCISE, (t, oxphos, dict(SIM, label="NADH - ATP")),
              (t, ck, dict(FIT, ms=5, label="PCR - ATP")), ylim=(0, 25000)),
        panel("PCR - ATP", "Disequilibrium (Pa or J)", EXERCISE, (t, ck, dict(FIT, ms=5)), ylim=(0, 300))], 2)

    for r, name, kinetics, supply in ((flux, "Vmax90secFlux", "Figure 14", "Figure 15"),
                                      (power, "Vmax90secPower", "Figure 17", "Figure 16")):
        draw(kinetics, [fit_panel(r, name, q, fits, (0, 1250)) for q in ("Jva", "Jck")], 2)
        t, J, atp = (r.t_end - 180)[1:], r.J_end[1:], r.x_end[1:, ATP]
        draw(supply, [
            supply_and_demand(t, J[:, ATPASE], J[:, VA], J[:, CK], FLOW, "J", (0, 1250), "o"),
            supply_and_demand(t, watts(J[:, ATPASE], atp), watts(J[:, VA], atp), watts(J[:, CK], atp),
                              "W", "P", (0, 90), "o")], 2)

    levels = np.linspace(7.8, 5.2, 53)  # the PDH polynomial passes 1 just below 5.2 m
    act = np.array([activation(level) for level in levels])
    draw("S3b and S4", [panel(title, "Fraction of maximum", "ATP level (m)", (levels, act[:, i], LINE),
                              xlim=(8, 5), ylim=(0, 1)) for i, title in enumerate(("PDH activation", "VA activation"))], 2)
    draw("S6", level_panels(helge, (ATP,)) + flow_panels(helge, (PDH,), DOTS, ends=True)
         + level_panels(helge, (NADH,)) + flow_panels(helge, (BOX,), DOTS, ends=True), 4)
    s8b = runs["S8bFlux"]
    draw("S8b", flow_panels(s8b, (BOX, PDH, ETC, VA), DOTS, ends=True) + level_panels(s8b, low=4), 4)

    panels = []
    for r, name in ((flux, "Vmax90secFlux"), (power, "Vmax90secPower")):
        use = np.flatnonzero(r.t > 180)
        panels += [supply_and_demand(r.t[use] - 180, r.J[use, ATPASE], r.J[use, VA], r.J[use, CK],
                                     FLOW, "J", (0, 1250), None),
                   fit_panel(r, name, "Jbox", fits, (0, 400)), fit_panel(r, name, "Jpdh", fits, (0, 1000))]
        panels[-3]["title"] = "Flux model" if r is flux else "Power model"
    draw("S9b", panels, 3)
    draw("S9c", [panel(title, "Jck (mL H2O/sec)", TIME, (runs[name].t, runs[name].J[:, CK], dict(LINE, lw=1)),
                       ylim=(-1250, 1250)) for title, name in (("Flux model", "KineticsFlux"),
                                                               ("Power model", "KineticsPower"))], 2)


# ----------------------------------------------------------------------- checks

def status(printed, value):
    """Compare a printed number, as text, with the model's, in units of its last printed digit."""
    digits = len(printed.partition(".")[2])
    off = abs(value - float(printed))*10**digits
    return "match" if off <= 0.5 + 1e-9 else "last digit" if off <= 1.5 else "DIFFERS"


def check(tables):
    """Return [element, row, column, manuscript, model, status] for each printed number."""
    model = {(name, str(row), column): value for name, (columns, rows, values) in tables.items()
             for row, line in zip(rows, values) for column, value in zip(columns, line)}
    with open(PRINTED, newline="") as f:
        printed = list(csv.reader(f))[1:]
    return [[*key, text, model[tuple(key)], status(text, model[tuple(key)])] for *key, text in printed]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    print(f"Running {len(RUNS)} simulations...", flush=True)
    with ProcessPoolExecutor() as pool:
        runs = dict(zip(RUNS, pool.map(simulate, RUNS)))
    fits = {(name, label): result for name, label, *result, _ in fit_all(runs)}

    tables = make_tables(runs, fits)
    for name, (columns, rows, values) in tables.items():
        with open(OUT/f"{name.replace(' ', '')}.csv", "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow([""] + columns)
            writer.writerows([row, *(f"{v:.8g}" for v in line)] for row, line in zip(rows, values))
    make_figures(runs, fits)
    print(f"The results are in {OUT}")
    return report(check(tables)) if PRINTED.exists() else 0


def report(checks):
    """Write Checks.csv and print a summary. Return 1 if any number differs, otherwise 0."""
    with open(OUT/"Checks.csv", "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["element", "row", "column", "manuscript", "model", "status"])
        writer.writerows([*key, text, f"{value:.8g}", result] for *key, text, value, result in checks)

    print(f"\n{'element':12}{'numbers':>8}{'match':>8}{'last digit':>12}{'DIFFERS':>9}")
    for name in dict.fromkeys(c[0] for c in checks):
        results = [c[-1] for c in checks if c[0] == name]
        print(f"{name:12}{len(results):8}" + "".join(f"{results.count(s) or '':>{w}}" for s, w in
                                                    (("match", 8), ("last digit", 12), ("DIFFERS", 9))))
    differs = [c for c in checks if c[-1] == "DIFFERS"]
    if differs:
        print("\nNumbers that differ from the manuscript by more than one in the last digit:")
        for name, row, column, text, value, _ in differs:
            print(f"  {name:10} {row + ', ' + column:36} manuscript {text:>8}   model {value:.5g}")
    return int(bool(differs))


if __name__ == "__main__":
    sys.exit(main())

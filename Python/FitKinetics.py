"""Fit time constants (tau) to the simulations, as the manuscript does in Excel.

    python FitKinetics.py

The Excel sheets use Solver to minimize the sum of squared errors between the
simulation and a first-order response,

    J(t) = J0 + (Jss - J0)*(1 - exp(-t/tau))

by changing tau and, on some sheets, J0 or Jss. least_squares minimizes the same
sum. Which values are fixed and which are fitted follows each Excel sheet.

A second table compares the start of exercise (ON) with recovery (OFF), for
Supplemental Data S9c. No Excel sheet holds an up-to-date version of it.
"""
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.optimize import least_squares

from Fluxes import FLUX_NAMES
from HydraulicModel import TANK_NAMES, simulate

FREE = None  # marks a value for the fit to find


def first_order(t, j0, jss, tau):
    return j0 + (jss - j0)*(1 - np.exp(-t/tau))


def fit(t, y, j0, jss):
    """Fit tau, plus j0 and/or jss where they are FREE. Return j0, jss, tau, R2."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    free = [name for name, value in (("j0", j0), ("jss", jss)) if value is FREE]
    start = {"j0": y[0], "jss": y[-1]}

    def unpack(p):
        found = dict(zip(free, p))
        return found.get("j0", j0), found.get("jss", jss), p[-1]

    x0 = np.array([start[name] for name in free] + [20.0])
    lower = [-np.inf]*len(free) + [1e-3]
    result = least_squares(lambda p: first_order(t, *unpack(p)) - y, x0, bounds=(lower, np.inf),
                           x_scale=np.maximum(np.abs(x0), 1), xtol=1e-12, ftol=1e-12, gtol=1e-12)
    error = np.sum(result.fun**2)
    spread = np.sum((y - y.mean())**2)
    # The sheets define R2 as spread/(spread + error), not the usual 1 - error/spread.
    return (*unpack(result.x), spread/(spread + error))


def on_response(r, quantity):
    """Rest, then the end of each stage: 0, 1, 2.5, 5, 10, 15, 20, 30, 60 and 90 sec."""
    t = r.t_end - r.t_end[0]
    if quantity == "DGATP":  # J per L H2O
        return t, 9.806*r.x_end[:, TANK_NAMES.index("ATP")]
    return t, r.J_end[:, FLUX_NAMES.index(quantity)]


def pcr_level(r, start):
    """PCR level over the 360 sec after `start`, at every 30th solver step as Matlab exports it."""
    pcr = TANK_NAMES.index("PCR")
    t, y = r.t[::30], r.x[::30, pcr]
    use = (t > start) & (t < start + 360)
    y0 = r.x_end[np.flatnonzero(r.t_end == start)[0], pcr]
    return np.r_[0, t[use] - start], np.r_[y0, y[use]]


def ck_flux(r, start):
    """Jck over the same steps, without the first second, when it is still rising to its peak."""
    t, y = r.t[::30], r.J[::30, FLUX_NAMES.index("Jck")]
    use = (t >= start + 1) & (t < start + 360)
    return t[use] - start, y[use]


def fit_pcr_level(r, start):
    t, y = pcr_level(r, start)
    return fit(t, y, y[0], y[-2])  # the sheets take the next-to-last row as the steady state


def fit_ck_flux(r, start):
    return fit(*ck_flux(r, start), FREE, 0)


# protocol, quantity, J0, Jss, manuscript tau. "first" is the resting value,
# "last" the final one.
ON_RESPONSES = [
    ("Vmax90secFlux",  "Jva",   "first", 1200,   18.5),
    ("Vmax90secFlux",  "Jck",   FREE,    0,      16.5),
    ("Vmax90secFlux",  "DGATP", "first", "last", 16.5),
    ("Vmax90secFlux",  "Jbox",  "first", FREE,   7.0),
    ("Vmax90secFlux",  "Jpdh",  "first", FREE,   28.5),
    ("Vmax90secPower", "Jva",   "first", 1200,   29.4),
    ("Vmax90secPower", "Jck",   817,     0,      26.9),
    ("Vmax90secPower", "DGATP", "first", 51.991, 22.0),
    ("Vmax90secPower", "Jbox",  "first", FREE,   10.4),
    ("Vmax90secPower", "Jpdh",  "first", FREE,   52.2),
]
# protocol, manuscript tau for each of the four recoveries (Table 12)
RECOVERIES = [
    ("KineticsFlux",  [29.7, 27.1, 25.1, 23.6]),
    ("KineticsPower", [31.8, 27.7, 25.6, 24.1]),
]


def run_all():
    names = ["Vmax90secFlux", "Vmax90secPower", "KineticsFlux", "KineticsPower"]
    with ProcessPoolExecutor() as pool:
        return dict(zip(names, pool.map(simulate, names)))


def fit_all(runs):
    """Yield (protocol, label, j0, jss, tau, R2, manuscript tau)."""
    for name, quantity, j0, jss, published in ON_RESPONSES:
        t, y = on_response(runs[name], quantity)
        j0 = y[0] if j0 == "first" else j0
        jss = y[-1] if jss == "last" else jss
        if quantity == "Jck":  # the resting Jck is not part of the exercise response
            t, y = t[1:], y[1:]
        yield (name, quantity, *fit(t, y, j0, jss), published)

    for name, published in RECOVERIES:
        for i, tau in enumerate(published):
            yield (name, f"PCR rec. {i + 1}", *fit_pcr_level(runs[name], 720*(i + 1)), tau)


def on_vs_off(runs):
    """Yield (protocol, exercise stage, quantity, ON tau, OFF tau) for Supplemental Data S9c."""
    for name, _ in RECOVERIES:
        for quantity, fitter in (("PCR level", fit_pcr_level), ("Jck", fit_ck_flux)):
            for i in range(4):
                on, off = (fitter(runs[name], start)[2] for start in (720*i + 360, 720*i + 720))
                yield name, i + 1, quantity, on, off


def main():
    runs = run_all()
    print(f"{'simulation':16}{'fit':12}{'J0':>10}{'Jss':>10}{'R2':>8}{'tau (sec)':>11}{'manuscript':>12}")
    for name, label, j0, jss, tau, r2, published in fit_all(runs):
        print(f"{name:16}{label:12}{j0:10.4g}{jss:10.4g}{r2:8.3f}{tau:11.1f}{published:12.1f}")

    print("\nS9c: start of exercise (ON) and recovery (OFF), tau in sec")
    print(f"{'simulation':16}{'quantity':12}{'stage':>6}{'ON':>8}{'OFF':>8}{'ON/OFF':>8}")
    for name, stage, quantity, on, off in on_vs_off(runs):
        print(f"{name:16}{quantity:12}{stage:6}{on:8.1f}{off:8.1f}{on/off:8.2f}")


if __name__ == "__main__":
    main()

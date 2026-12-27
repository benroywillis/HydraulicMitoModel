"""The exercise protocols, one per Matlab driver script.

Each stage is (duration in sec, Ca2+ activation, demand). Activation multiplies
Cpdh, Cetc and Cva (Ex = 2 in Matlab). Demand is the fraction of vatp, param(12),
in the flux model and of Po, param(13), in the power model.
"""
from collections import namedtuple

Protocol = namedtuple("Protocol", "script model stages scale", defaults=({},))

REST, EX = 1, 2


def progressive(sec, demands):
    return [(sec, REST if i == 0 else EX, d) for i, d in enumerate(demands)]


def on_off(rest, exercise):
    stages = [(360, REST, rest)]
    for d in exercise:
        stages += [(360, EX, d), (360, EX, rest)]
    return stages + [(360, EX, rest)]


SPRINT_90 = [1, 1.5, 2.5, 5, 5, 5, 10, 30, 30]
SPRINT_BOLT = [0.5, 0.5, 1, 1, 1, 1, 2, 2, 0.6]

# `scale` multiplies individual parameters (zero-based index): one number for a
# whole run, or a list with one number per stage.
PROTOCOLS = {
    "ProExFlux3min": Protocol(
        "Flux/A_ProExFlux3min.m", "flux", progressive(180, [0.03, 0.25, 0.50, 0.75, 1.0])),
    "ProExFlux3minNoCHO": Protocol(
        "Flux/A_ProExFlux3minNoCHO.m", "flux", progressive(180, [0.03, 0.25, 0.50, 0.75, 1.0]),
        {1: 0}),
    "ProExFlux6min": Protocol(
        "Flux/A_ProExFlux6min.m", "flux", progressive(360, [0.03, 0.25, 0.65, 0.85, 1.0])),
    "S8bFlux": Protocol(
        "Flux/S8bFlux.m", "flux", progressive(360, [0.03, 0.25, 0.50, 0.75, 1.0]),
        {0: [1.02, 1.13, 1.30, 1.52, 1.79], 1: 0}),
    "10stageFlux": Protocol(
        "Flux/B_10stageFlux.m", "flux", on_off(0.03, [0.25, 0.65, 0.85, 1.0])),
    "KineticsFlux": Protocol(
        "Flux/KineticsFlux.m", "flux", on_off(0.03, [0.25, 0.50, 0.75, 1.0])),
    "Vmax90secFlux": Protocol(
        "Flux/Vmax90secFlux.m", "flux", [(180, REST, 0.03)] + [(s, EX, 1.0) for s in SPRINT_90]),
    "BoltFlux": Protocol(
        "Flux/BoltFlux.m", "flux", [(10, EX, 0.03)] + [(s, EX, 3.0) for s in SPRINT_BOLT],
        {0: 0.1, 6: 2}),
    "ProExPower": Protocol(
        "Power/A_ProgressiveExercisePower.m", "power",
        progressive(360, [0.04, 0.25, 0.50, 0.75, 1.0])),
    "KineticsPower": Protocol(
        "Power/Kinetics_Power.m", "power", on_off(0.04, [0.32, 0.59, 0.81, 1.0])),
    "Vmax90secPower": Protocol(
        "Power/Vmax90secPower.m", "power", [(180, REST, 0.04)] + [(s, EX, 1.0) for s in SPRINT_90]),
}

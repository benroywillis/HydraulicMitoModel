from PipeFlows import PipeFlows

# Column order of the Matlab J array.
FLUX_NAMES = ["Jbox", "Jpdh", "Jetc", "Jva", "Jhl", "Jso", "Jck", "Jatp"]


def Fluxes(x, param, model="flux"):
    """Pipe flows in mL H2O/sec (FluxesFlux.m / FluxesPower.m)."""
    return [J*1000000 for J in PipeFlows(x, param, model)]

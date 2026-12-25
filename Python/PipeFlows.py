"""Pipe rate equations shared by Metabolites.py and Fluxes.py.

Matlab repeats these equations in MetabolitesFlux.m, FluxesFlux.m,
MetabolitesPower.m and FluxesPower.m; the four copies are equivalent apart from
the ATPase pipe, which is selected here with `model`.
"""
import math

import Indices

Pa = 9806  # converts tank H2O height (m) into pressure in Pascals (Pa)


def PipeFlows(x, param, model="flux"):
    """Return (BOX, PDH, ETC, VA, HL, SO, CK, ATP) flows in m^3 H2O/sec."""
    FAT  = x[Indices.iFAT]
    CHO  = x[Indices.iCHO]
    NADH = x[Indices.iNADH]
    PMF  = x[Indices.iPMF]
    ATP  = x[Indices.iATP]
    PCR  = x[Indices.iPCR]

    # param[k] here is param(k+1) in Matlab.
    Cbox   = param[0]   # conductance of the beta oxidation pipe
    Cpdh   = param[1]   # conductance of the PDH pipe
    Cetc   = param[2]   # conductance of the ETC pipe
    Cva    = param[3]   # conductance of the Complex V + ANT pipe
    Cpl    = param[4]   # conductance of the proton leak pipe
    Cel    = param[5]   # conductance of the electron leak pipe
    Cck    = param[6]   # conductance of the creatine kinase pipe
    ATPmax = param[11]  # ATP breakdown rate (its ceiling in the power model)

    J_BOX = Pa*(FAT-NADH)*Cbox

    # PDH pipe kinetic activation factor; 3rd order polynomial
    yint = 0.0085  # glycolytic activation in absence of changes in Pi, ADP, AMP
    p1 = 0.097     # glycolytic activation due to Pi
    p2 = 0.009     # glycolytic activation due to ADP
    p3 = 0.036     # glycolytic activation due to AMP
    DATP = 7.8-ATP
    Act = yint + p1*DATP + p2*DATP**2 + p3*DATP**3
    J_PDH = Pa*(CHO-NADH)*Cpdh*Act

    J_ETC = Pa*(NADH-PMF)*Cetc

    KmADP = 1.5
    nH = 2  # the manuscript text says 2.5; the Matlab source and results use 2
    VAkin = (8-ATP)**nH/((8-ATP)**nH + KmADP**nH)
    J_VA = Pa*(PMF-ATP)*Cva*VAkin

    J_CK = Pa*(PCR-ATP)*Cck

    if model == "flux":
        J_ATP = ATPmax
    elif model == "power":
        Po  = param[12]  # ergometer power output (W)
        Eff = param[13]  # contractile efficiency
        J_ATP = min(Po/(Pa*ATP)/Eff, ATPmax)
    else:
        raise ValueError(f"unknown model {model!r}")

    J_HL = Cpl*math.exp(PMF-6)
    J_SO = Cel*math.exp(NADH-6)

    return J_BOX, J_PDH, J_ETC, J_VA, J_HL, J_SO, J_CK, J_ATP

from PipeFlows import PipeFlows


def Metabolites(t, x, param, model="flux"):
    """Time derivatives of the tank levels (MetabolitesFlux.m / MetabolitesPower.m)."""
    J_BOX, J_PDH, J_ETC, J_VA, J_HL, J_SO, J_CK, J_ATP = PipeFlows(x, param, model)

    # Cross-sectional areas (m^2) of the tanks in the control region
    Anadh, Apmf, Aatp, Apcr = param[7:11]

    return [
        0.0,  # FAT is held constant
        0.0,  # CHO is held constant
        (J_BOX + J_PDH - J_ETC - J_SO)/Anadh,
        (J_ETC - J_VA - J_HL)/Apmf,
        (J_VA + J_CK - J_ATP)/Aatp,
        -J_CK/Apcr,
    ]

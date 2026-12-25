"""SciPy equivalent of Matlab's ode15s, as the hydraulic model calls it.

    options = odeset('MaxStep',5e-2);
    [t,x] = ode15s(@MetabolitesFlux,[0 t_ib],xo,options,param);

solve_ivp(method="BDF") is the closest SciPy solver: both are variable-order
(1-5), quasi-constant step size implementations of the numerical
differentiation formulas (NDF) of Shampine & Reichelt, "The MATLAB ODE Suite",
1997. SciPy's 'vode'/LSODA integrators use a different BDF formulation.

Known remaining differences are the error norm (Matlab: largest component, SciPy:
RMS) and the choice of first step. Imitating either did not consistently bring
the results closer to Matlab's. They only show in the sprint protocols, which
restart the solver every few seconds; there Matlab itself is up to 1.6 mL/sec
from a tightly converged solution, because of its loose default tolerance.
"""
import numpy as np
from scipy.integrate import solve_ivp

# Matlab odeset defaults; SciPy happens to share them, but be explicit.
RTOL = 1e-3
ATOL = 1e-6
MAX_STEP = 5e-2


def ode15s(fun, tspan, xo, param, rtol=RTOL, atol=ATOL, max_step=MAX_STEP):
    """Integrate fun(t, x, param); return (t, x) with one row of x per step."""
    sol = solve_ivp(fun, tspan, xo, method="BDF", args=(param,),
                    rtol=rtol, atol=atol, max_step=max_step)
    if not sol.success:
        raise RuntimeError(f"BDF integration failed: {sol.message}")
    return sol.t, np.asarray(sol.y).T

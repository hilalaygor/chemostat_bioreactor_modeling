
import numpy as np
from scipy.optimize import minimize_scalar

from modul1 import setup_kinetics
from modul2 import solve_steady_state


# Calculate volumetric productivity
def calculate_productivity(D_array, X_star):
    return D_array * X_star


# Calculate theoretical washout limit
def calculate_D_crit(params):
    mu_max = params["mu_max"]
    K_s = params["K_s"]
    S_in = params["S_in"]

    D_crit = mu_max * S_in / (K_s + S_in)

    return D_crit


# Calculate productivity at a given dilution rate
def productivity_at_D(d, params):
    D_crit = calculate_D_crit(params)

    if d >= D_crit or d < 0:
        return 0.0

    S = params["K_s"] * d / (params["mu_max"] - d)
    X = params["Y_xs"] * (params["S_in"] - S)

    return d * X


# Numerical analysis of biomass changes
def analyze_biomass(D_array, X_star):
    biomass_gradient = np.gradient(X_star, D_array)

    return biomass_gradient


# Find optimal dilution rate and maximum productivity
def optimize_productivity(params, D_array, X_star):

    D_crit = calculate_D_crit(params)

    productivity_array = calculate_productivity(
        D_array, X_star
    )

    result = minimize_scalar(
        lambda d: -productivity_at_D(d, params),
        bounds=(0, D_crit),
        method="bounded"
    )

    if not result.success:
        raise RuntimeError("Optimization failed.")

    D_opt = result.x
    P_max = -result.fun

    return D_opt, D_crit, P_max, productivity_array


# Standalone verification
if __name__ == "__main__":

    params, D_array = setup_kinetics()

    X_star, S_star = solve_steady_state(
        params, D_array
    )

    D_opt, D_crit, P_max, productivity_array = (
        optimize_productivity(params, D_array, X_star)
    )

    biomass_gradient = analyze_biomass(
        D_array, X_star
    )

    print("Module 3: Washout & Productivity Optimization")
    print("--------------------------------------------")

    print("Optimal dilution rate:", round(D_opt, 4), "1/h")
    print("Critical dilution rate:", round(D_crit, 4), "1/h")
    print("Maximum productivity:", round(P_max, 4), "g/L/h")

    print("Productivity (first 5):",
          np.round(productivity_array[:5], 4))

    print("Biomass gradient (first 5):",
          np.round(biomass_gradient[:5], 4))

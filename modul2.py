# -*- coding: utf-8 -*-
"""
Created on Mon Dec 14 19:35:03 2026

@author: lenova
"""

import numpy as np
from scipy.optimize import fsolve

from modul1 import setup_kinetics, simulate_sensors


# Both equations must equal zero at steady state
def mass_balances(guess, d, params):
    X, S = guess
    mu = params["mu_max"] * S / (params["K_s"] + S)    # Monod equation
    dX = (mu - d) * X                                  # biomass balance
    dS = d * (params["S_in"] - S) - mu * X / params["Y_xs"]   # substrate balance
    return [dX, dS]


def solve_steady_state(params, D_array):
    """Returns steady-state X* and S* (g/L) for every dilution rate D."""
    S_in = params["S_in"]
    D_crit = params["mu_max"] * S_in / (params["K_s"] + S_in)

    X_star = []
    S_star = []
    for d in D_array:
        if d >= D_crit:    # washout: no cells, substrate is not consumed
            X = 0.0
            S = S_in
        else:
            initial_guess = [params["Y_xs"] * S_in, 0.1]
            X, S = fsolve(mass_balances, initial_guess, args=(d, params))
        X_star.append(X)
        S_star.append(S)

    return np.array(X_star), np.array(S_star)


if __name__ == "__main__":
    params, D_array = setup_kinetics()
    X_star, S_star = solve_steady_state(params, D_array)

    # Validation: compare with the analytical solution
    D_crit = params["mu_max"] * params["S_in"] / (params["K_s"] + params["S_in"])
    below = D_array < D_crit
    S_exact = params["K_s"] * D_array[below] / (params["mu_max"] - D_array[below])
    X_exact = params["Y_xs"] * (params["S_in"] - S_exact)

    print("D_crit:", D_crit)
    print("Max error in S*:", np.max(np.abs(S_star[below] - S_exact)))
    print("Max error in X*:", np.max(np.abs(X_star[below] - X_exact)))

    # Noisy sensor data from Module 1
    X_sensor, S_sensor = simulate_sensors(X_star, S_star)
    print("X_sensor (first 5):", np.round(X_sensor[:5], 3))
    print("S_sensor (first 5):", np.round(S_sensor[:5], 3))
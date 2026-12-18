import numpy as np
import matplotlib.pyplot as plt 

def setup_kinetics():
    """
    Defines Monod kinetic constants for the continuous chemostat bioreactor
    and generates the operational dilution rate (D) array.
    
    Returns:
        params (dict): Kinetic and feed constants (mu_max, K_s, Y_xs, S_in)
        D_array (np.ndarray): Array of dilution rates (1/h)
    """
    params = {
        "mu_max": 0.5,   # Maximum specific growth rate (1/h)
        "K_s": 0.1,      # Half-saturation constant (g/L)
        "Y_xs": 0.5,     # Biomass yield coefficient (g/g)
        "S_in": 10.0     # Feed substrate concentration (g/L)
    }
    
    # Generate 100 evenly spaced dilution rates from 0.01 to 0.60 (1/h)
    D_array = np.linspace(0.01, 0.60, 100)
    
    return params, D_array


def simulate_sensors(X_star, S_star, noise_level=0.15, seed=42):
    """
    Adds realistic Gaussian measurement noise to theoretical steady-state
    biomass (X*) and substrate (S*) concentrations to simulate sensor readings.
    
    Parameters:
        X_star (np.ndarray): Theoretical steady-state biomass concentrations (g/L)
        S_star (np.ndarray): Theoretical steady-state substrate concentrations (g/L)
        noise_level (float): Standard deviation for biomass sensor noise
        seed (int): Random seed for reproducibility
        
    Returns:
        X_sensor (np.ndarray): Noisy simulated biomass readings (g/L)
        S_sensor (np.ndarray): Noisy simulated substrate readings (g/L)
    """
    np.random.seed(seed)
    
    # Generate normally distributed measurement noise
    X_noise = np.random.normal(loc=0.0, scale=noise_level, size=len(X_star))
    S_noise = np.random.normal(loc=0.0, scale=noise_level * 1.5, size=len(S_star))
    
    # Enforce physical non-negativity constraint (concentrations cannot be < 0)
    X_sensor = np.maximum(0.0, X_star + X_noise)
    S_sensor = np.maximum(0.0, S_star + S_noise)
    
    return X_sensor, S_sensor


# --- Standalone Verification Block ---
if __name__ == "__main__":
    params, D_array = setup_kinetics()
    
    # Temporary analytical curves to verify Module 1 independently
    X_test = np.maximum(0.0, 5.0 * (1 - D_array / 0.49))
    S_test = np.minimum(10.0, 0.1 * D_array / np.maximum(0.01, 0.5 - D_array))
    
    X_sensor, S_sensor = simulate_sensors(X_test, S_test)
    
    print("Kinetic Parameters:", params)
    print(f"Dilution Rate (D) range: {D_array[0]:.2f} to {D_array[-1]:.2f} (n={len(D_array)})")
    print("Sample X_sensor (first 5):", np.round(X_sensor[:5], 3))
    print("Sample S_sensor (first 5):", np.round(S_sensor[:5], 3))
    import numpy as np
    from scipy.optimize import fsolve

# from modul1_sensors.py import setup_kinetics, simulate_sensors
# already defined above in the same file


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
        import numpy as np
        from scipy.optimize import minimize_scalar

        
       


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
            import numpy as np
            import pandas as pd


            def classify_operating_regimes(
                D,
                X_star,
                S_star,
                D_opt,
                D_crit,
                optimal_fraction=0.90,
                biomass_tolerance=1e-8,
            ):
                """
                Build a DataFrame containing operating conditions and regime labels.

                Parameters
                ----------
                D : array-like
                    Dilution rates (1/time).
                X_star : array-like
                    Steady-state biomass concentrations at each dilution rate.
                S_star : array-like
                    Steady-state substrate concentrations at each dilution rate.
                D_opt : float
                    Optimal dilution rate obtained in Part 3.
                D_crit : float
                    Critical dilution rate at which washout occurs.
                optimal_fraction : float, optional
                    Fraction of maximum productivity required for the
                    "Optimal Production" label. Default is 0.90 (90%).
                biomass_tolerance : float, optional
                    Biomass values at or below this value are treated as washout.

                Returns
                -------
                pandas.DataFrame
                    Columns: Dilution_Rate, Biomass_X, Substrate_S,
                    Volumetric_Productivity, Operating_Regime.
                """

                # Convert inputs to NumPy arrays
                D = np.asarray(D, dtype=float)
                X_star = np.asarray(X_star, dtype=float)
                S_star = np.asarray(S_star, dtype=float)

                # Check that all arrays have matching dimensions
                if D.ndim != 1 or X_star.ndim != 1 or S_star.ndim != 1:
                    raise ValueError("D, X_star, and S_star must be one-dimensional arrays.")

                if not (len(D) == len(X_star) == len(S_star)):
                    raise ValueError("D, X_star, and S_star must have the same length.")

                if len(D) == 0:
                    raise ValueError("Input arrays cannot be empty.")

                if not (0 < optimal_fraction <= 1):
                    raise ValueError("optimal_fraction must be greater than 0 and at most 1.")

                if D_crit <= 0:
                    raise ValueError("D_crit must be positive.")

                if np.any(~np.isfinite(D)) or np.any(~np.isfinite(X_star)) or np.any(~np.isfinite(S_star)):
                    raise ValueError("Input arrays must contain finite numerical values.")

                # Prevent small numerical errors from producing negative concentrations
                X_star = np.maximum(X_star, 0)
                S_star = np.maximum(S_star, 0)

                # Volumetric biomass productivity
                productivity = D * X_star

                # Maximum productivity across the operating range
                max_productivity = np.max(productivity)

                # Identify washout and near-optimal operating points
                washout_mask = (D >= D_crit) | (X_star <= biomass_tolerance)

                if max_productivity > 0:
                    optimal_mask = productivity >= optimal_fraction * max_productivity
                else:
                    optimal_mask = np.zeros(D.shape, dtype=bool)

                # Washout takes priority if a point meets more than one condition
                regime = np.where(
                    washout_mask,
                    "Washout Failure",
                    np.where(optimal_mask, "Optimal Production", "Substrate-Limited"),
                )

                # Store all results in a structured dataset
                results = pd.DataFrame(
                    {
                        "Dilution_Rate": D,
                        "Biomass_X": X_star,
                        "Substrate_S": S_star,
                        "Volumetric_Productivity": productivity,
                        "Operating_Regime": regime,
                    }
                )

                # Add useful summary information as DataFrame attributes
                results.attrs["D_opt"] = float(D_opt)
                results.attrs["D_crit"] = float(D_crit)
                results.attrs["Maximum_Productivity"] = float(max_productivity)
                results.attrs["Optimal_Fraction"] = float(optimal_fraction)

                return results


            def print_data_summary(results):
                """Print a concise summary of the classified operating points."""
                print("\\nPART 4 — REGIME CLASSIFICATION & DATA SUMMARY")
                print("-" * 55)
                print(results.to_string(index=False))

                print("\\nOperating regime counts:")
                print(results["Operating_Regime"].value_counts())

                print("\\nKey process values:")
                print(f"D_opt                : {results.attrs.get('D_opt', 'Not provided')}")
                print(f"D_crit               : {results.attrs.get('D_crit', 'Not provided')}")
                print(
                    "Maximum productivity : "
                    f"{results.attrs.get('Maximum_Productivity', 'Not available')}"
                )

if __name__ == "__main__":
    params, D_array = setup_kinetics()
    X_star, S_star = solve_steady_state(params, D_array)
    D_opt, D_crit, P_max, productivity_array = optimize_productivity(params, D_array, X_star)

    summary_df = classify_operating_regimes(D_array, X_star, S_star, D_opt, D_crit)
    summary_df.attrs["D_opt"] = round(float(D_opt), 4)
    summary_df.attrs["D_crit"] = round(float(D_crit), 4)
    summary_df.attrs["Maximum_Productivity"] = round(float(P_max), 4)

    print_data_summary(summary_df)
    summary_df.to_csv("chemostat_regime_summary.csv", index=False)
    
def plot_dashboard(df_results, X_sensor, S_sensor, D_opt, D_crit):
    # first 4 columns in order: D, X*, S*, D*X
    D = df_results.iloc[:, 0]
    X = df_results.iloc[:, 1]
    S = df_results.iloc[:, 2]
    P = df_results.iloc[:, 3]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5))

    # Panel 1: theoretical curves and sensor data
    ax1.plot(D, X, label="X* (theoretical)")
    ax1.plot(D, S, label="S* (theoretical)")
    ax1.scatter(D, X_sensor, s=10, label="X sensor")
    ax1.scatter(D, S_sensor, s=10, label="S sensor")
    ax1.set_xlabel("Dilution Rate D (1/h)")
    ax1.set_ylabel("Concentration (g/L)")
    ax1.set_title("Steady State Concentration vs. Dilution Rate")
    ax1.legend()

    # Panel 2: productivty, D_opt ve D_crit
    ax2.plot(D, P, label="D * X*")
    ax2.axvline(D_opt, color="green", linestyle="--", label="D_opt")
    ax2.axvline(D_crit, color="red", linestyle="--", label="D_crit")
    ax2.set_xlabel("Dilution Rate D (1/h)")
    ax2.set_ylabel("Productivity (g/L/h)")
    ax2.set_title("Volumetric Productivity & Washout Limit")
    ax2.legend()

    plt.tight_layout()
    plt.show()
    
if __name__ == "__main__":
    X_sensor, S_sensor = simulate_sensors(X_star, S_star)
    plot_dashboard(summary_df, X_sensor, S_sensor, D_opt, D_crit)

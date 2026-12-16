import numpy as np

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
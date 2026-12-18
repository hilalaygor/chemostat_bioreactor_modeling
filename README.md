# chemostat_bioreactor_modeling
# Steady-State Modeling, Washout Detection, and Productivity Optimization in a Chemostat Bioreactor

This repository contains the Python computational pipeline developed for the **INF112 – MBG624** term project. The project models continuous chemostat bioreactor dynamics under Monod kinetics, simulates realistic laboratory sensor noise, identifies critical washout thresholds, and optimizes volumetric productivity.

## Project Objectives
Operating a continuous stirred-tank bioreactor requires balancing volumetric productivity (P = D · X*) against cell washout (X* → 0). The core objectives of this project are to:
1. Numerically solve steady-state biomass (X*) and substrate (S*) mass balance equations across 100 dilution rates (D = 0.01 to 0.60 h⁻¹).
2. Simulate stochastic laboratory sensor measurements by adding Gaussian noise with a physical zero lower bound.
3. Determine the optimal dilution rate (D_opt) that maximizes volumetric productivity and pinpoint the critical washout threshold (D_crit).
4. Automatically classify operating points into biological regimes and visualize the system in a two-panel engineering dashboard.

## Mathematical Model & Algorithms
* **Monod Kinetics:** μ(S) = μ_max · S / (K_s + S)
* **Steady-State Mass Balances (dX/dt = 0, dS/dt = 0):**
  * Biomass balance: (μ − D) · X* = 0
  * Substrate balance: D · (S_in − S*) − (μ / Y_x/s) · X* = 0
* **Model Parameters:** μ_max = 0.5 h⁻¹, K_s = 0.1 g/L, Y_x/s = 0.5 g/g, S_in = 10.0 g/L
* **Computational Methods:**
  * `numpy.linspace` & `numpy.random.normal` – Dilution rate grid generation and reproducible Gaussian sensor noise simulation (`seed=42`).
  * `scipy.optimize.fsolve` – Numerical root-finding for coupled nonlinear mass balances (validated against analytical solutions).
  * `scipy.optimize.minimize_scalar` & `numpy.gradient` – Bounded optimization for D_opt and gradient-based washout detection for D_crit.
  * `numpy.where` & `pandas.DataFrame` – Regime classification (*Substrate-Limited*, *Optimal Production*, *Washout Failure*) and CSV export.
  * `matplotlib.pyplot.subplots` – Two-panel visualization dashboard.

## Key Results
* **Optimal Dilution Rate (D_opt):** `0.4502 1/h`
* **Maximum Volumetric Productivity (P_max):** `2.0475 g/L/h`
* **Critical Washout Dilution Rate (D_crit):** `0.4950 1/h`

## Visualization Dashboard
![Chemostat Bioreactor Dashboard](dashboard.png)

## Repository Structure
* `main.py` – Integrated executable script combining all five project modules.
* [chemostat_regime_summary.csv](chemostat_regime_summary.csv) – Structured output dataset with steady-state concentrations, sensor readings, and regime labels.
* `dashboard.png` – Two-panel figure showing steady-state curves, sensor scatter points, volumetric productivity, and critical thresholds.
* `requirements.txt` – List of required Python libraries.

## Requirements & Installation
This project relies exclusively on standard scientific computing libraries covered in the course:
* `numpy`
* `scipy`
* `pandas`
* `matplotlib`

Install the dependencies with:
```bash
pip install -r requirements.txt
```

## How to Run
Run the main script from your terminal or Spyder IDE:
```bash
python main.py
```
Executing the script prints the optimal and critical dilution rates to the console, saves the summary table as `chemostat_regime_summary.csv`, and generates the two-panel dashboard figure.

## Team Members & Contributions
* **Hilal Aygör** – Module 1 (Kinetic Setup & Sensor Simulation), GitHub Repository 
* **Fatma Nur Aydın** – Module 2 (Steady-State Mass Balance Solver)
* **Alim Rojar Aybaz** – Module 3 (Washout Detection & Productivity Optimization)
* **Elif Nur Ayhan** – Module 4 (Operating Regime Classification & Data Summary)
* **Merve Bayrak** – Module 5 (Process Visualization Dashboard)

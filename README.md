# CarbonLock: Process-Based Simulation of Dual Synthetic Biology Enhancements in *Populus* SRC Systems

A coupled, two-pool ordinary differential equation (ODE) model in Python evaluating how pairing a synthetic photorespiratory bypass (`photo_mult = 1.25`) with modified lignin biosynthesis (`decomp_mult = 0.65`) affects 50-year carbon sequestration in managed hybrid poplar (*Populus* spp.) short-rotation coppice (SRC) systems.

## Key Simulation Results

* **Undisturbed 50-Year Carbon Stock:** `662.1 tC/ha` (95% CI: `521.9–783.8`) vs. `509.6 tC/ha` baseline (`+29.9%`).
* **5-Year Coppice Harvest Yield:** `152.2 tC/ha` cumulative harvested wood vs. `49.0 tC/ha` baseline (`+210.7%`), preventing stand depletion across nine harvest cycles.
* **Resource Limitation Sensitivity:** Adding bimodal seasonal drought penalties and soil nitrogen limits reduced total sequestration by `27.2%` (`482.1 tC/ha`), showing that genetic gains remain tightly constrained by local water and nutrient availability.

## Simulation Trajectories

![Simulation Trajectories](carbon_lock_figures.png)

## Repository Structure

* `carbon_lock_simulation.py`: Solves the two-pool biomass and soil organic carbon ODEs using `scipy.integrate.solve_ivp`, runs the 500-iteration Monte Carlo uncertainty analysis (`np.random.seed(42)`), and generates the four summary plots.
* `carbon_lock_figures.png`: Combined 4-panel figure showing 50-year carbon trajectories, pool partitioning, photosynthetic sensitivity, and 5-year coppice dynamics.
* `requirements.txt`: Python dependencies (`numpy`, `scipy`, `matplotlib`) required to reproduce the figures.

## How to Run Locally

```bash
pip install -r requirements.txt
python carbon_lock_simulation.py
```

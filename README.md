# CarbonLock: Process-Based Simulation of Dual Synthetic Biology Enhancements in *Populus* SRC Systems

Computational systems-biology model evaluating coupled photorespiratory bypass (`photo_mult = 1.25`) and lignin-mediated soil carbon retention (`decomp_mult = 0.65`) in managed hybrid poplar (*Populus* spp.) short-rotation coppice systems over a 50-year horizon.

## Key Simulation Results
- **Undisturbed 50-Year Carbon Stock:** `662.1 tC/ha` (95% CI: `521.9–783.8`) vs. `509.6 tC/ha` baseline (**+29.9%**).
- **5-Year Coppice Harvest Yield:** `152.2 tC/ha` cumulative harvested wood vs. `49.0 tC/ha` baseline (**+210.7%**), preventing stand exhaustion.
- **Resource Limitation Sensitivity:** Bimodal seasonal drought stress and stoichiometric nutrient scaling attenuate total sequestration by **27.2%** (`482.1 tC/ha`), highlighting site hydrology and fertility constraints.

## Simulation Trajectories
![CarbonLock Simulation Results](carbon_lock_figures.png)

## How to Run Locally
```bash
pip install -r requirements.txt
python carbon_lock_simulation.py

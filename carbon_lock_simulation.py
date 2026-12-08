import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

np.random.seed(42)

# 1. Calibrated Model Parameters
r_base = 0.25
K_base = 280.0
litter_base = 0.08
decomp_base = 0.028
K_S = 35.0

y0 = [8.0, 45.0]
t_span = (0, 50)
t_eval = np.linspace(0, 50, 500)

# 2. Mechanistic ODE System
def carbon_model(t, y, r, K, lam, kd, photo_base, decomp_mult, drought_pen=0.0, cap_pen=0.0, nutrient_lim=False):
    B, S = y
    seasonal_stress = max(0.0, np.cos(4 * np.pi * t))
    r_t = r * (1.0 - drought_pen * seasonal_stress)
    K_t = K * (1.0 - cap_pen)
    
    if nutrient_lim and photo_base > 1.0:
        phi_eff = 1.0 + (photo_base - 1.0) * (S / (S + K_S))
    else:
        phi_eff = photo_base
        
    dB_dt = r_t * phi_eff * B * (1.0 - B / K_t) - (lam * B)
    dS_dt = (lam * B) - (kd * decomp_mult * S)
    return [dB_dt, dS_dt]

# 3. Core & Stress Scenarios
sol_base = solve_ivp(carbon_model, t_span, y0, args=(r_base, K_base, litter_base, decomp_base, 1.0, 1.0), t_eval=t_eval)
total_base = sol_base.y[0] + sol_base.y[1]

sol_cl = solve_ivp(carbon_model, t_span, y0, args=(r_base, K_base, litter_base, decomp_base, 1.25, 0.65), t_eval=t_eval)
B_cl, S_cl = sol_cl.y
total_cl = B_cl + S_cl

sol_stress = solve_ivp(
    carbon_model, t_span, y0,
    args=(r_base, K_base, litter_base, decomp_base, 1.25, 0.65, 0.35, 0.20, True),
    t_eval=t_eval
)
total_stress = sol_stress.y[0] + sol_stress.y[1]

# 4. 500-Run Monte Carlo Uncertainty Analysis
n_runs = 500
mc_base = np.zeros((n_runs, len(t_eval)))
mc_cl = np.zeros((n_runs, len(t_eval)))

for i in range(n_runs):
    r_sample = np.random.normal(r_base, 0.15 * r_base)
    lam_sample = np.random.normal(litter_base, 0.15 * litter_base)
    kd_sample = np.random.normal(decomp_base, 0.15 * decomp_base)
    
    s_b = solve_ivp(carbon_model, t_span, y0, args=(r_sample, K_base, lam_sample, kd_sample, 1.0, 1.0), t_eval=t_eval)
    s_c = solve_ivp(carbon_model, t_span, y0, args=(r_sample, K_base, lam_sample, kd_sample, 1.25, 0.65), t_eval=t_eval)
    
    mc_base[i, :] = s_b.y[0] + s_b.y[1]
    mc_cl[i, :] = s_c.y[0] + s_c.y[1]

base_low, base_high = np.percentile(mc_base, [2.5, 97.5], axis=0)
cl_low, cl_high = np.percentile(mc_cl, [2.5, 97.5], axis=0)

# 5. Sustainable 5-Year Coppice Harvest Simulation (65% Above-Ground Harvest)
def run_coppice_simulation(photo_mult, decomp_mult, harvest_interval=5, harvest_frac=0.65):
    t_all, B_all, S_all = [], [], []
    y_curr = list(y0)
    cum_harvested = 0.0
    
    for start_t in range(0, 50, harvest_interval):
        end_t = min(start_t + harvest_interval, 50)
        t_seg = np.linspace(start_t, end_t, 50)
        sol = solve_ivp(
            carbon_model, (start_t, end_t), y_curr,
            args=(r_base, K_base, litter_base, decomp_base, photo_mult, decomp_mult),
            t_eval=t_seg
        )
        t_all.extend(sol.t)
        B_all.extend(sol.y[0])
        S_all.extend(sol.y[1])
        
        B_end = sol.y[0, -1]
        S_end = sol.y[1, -1]
        
        if end_t < 50:
            harvested = B_end * harvest_frac
            cum_harvested += harvested
            y_curr = [B_end - harvested, S_end]
        else:
            y_curr = [B_end, S_end]
            
    return np.array(t_all), np.array(B_all), np.array(S_all), cum_harvested

t_cop_base, B_cop_base, S_cop_base, harv_base = run_coppice_simulation(1.0, 1.0)
t_cop_cl, B_cop_cl, S_cop_cl, harv_cl = run_coppice_simulation(1.25, 0.65)

# 6. Print Exact Results Table
print("\n" + "="*62)
print("EXACT SIMULATION RESULTS FOR MANUSCRIPT (YEAR 50)")
print("="*62)
print(f"Baseline Poplar (Ideal):       {total_base[-1]:.1f} tC/ha (95% CI: {base_low[-1]:.1f} - {base_high[-1]:.1f})")
print(f"CarbonLock (Ideal):            {total_cl[-1]:.1f} tC/ha (95% CI: {cl_low[-1]:.1f} - {cl_high[-1]:.1f})")
print(f"  -> CarbonLock Biomass (B):   {B_cl[-1]:.1f} tC/ha")
print(f"  -> CarbonLock Soil (S):      {S_cl[-1]:.1f} tC/ha")
print(f"CarbonLock (Water+Nutrient):   {total_stress[-1]:.1f} tC/ha")
attenuation = (1 - (total_stress[-1] / total_cl[-1])) * 100
print(f"  -> Stress Attenuation:       -{attenuation:.1f}% vs. Ideal CarbonLock")
print("-" * 62)
print(f"5-Year Coppice Harvested Wood (Baseline):   {harv_base:.1f} tC/ha | Final SOC: {S_cop_base[-1]:.1f} tC/ha")
print(f"5-Year Coppice Harvested Wood (CarbonLock): {harv_cl:.1f} tC/ha | Final SOC: {S_cop_cl[-1]:.1f} tC/ha")
harv_gain = ((harv_cl - harv_base) / harv_base) * 100
print(f"  -> Harvested Yield Gain:     +{harv_gain:.1f}%")
print("="*62 + "\n")

# 7. Generate & Save Clean 4-Panel Figure
fig, axes = plt.subplots(2, 2, figsize=(14, 10.5))

ax1 = axes[0, 0]
ax1.fill_between(t_eval, base_low, base_high, color="tab:blue", alpha=0.18, label="Baseline 95% CI")
ax1.plot(t_eval, total_base, color="tab:blue", linewidth=2, label="Baseline Poplar (Ideal)")
ax1.fill_between(t_eval, cl_low, cl_high, color="tab:orange", alpha=0.18, label="CarbonLock 95% CI")
ax1.plot(t_eval, total_cl, color="tab:orange", linewidth=2.2, label="CarbonLock (Ideal)")
ax1.plot(t_eval, total_stress, color="tab:red", linestyle="--", linewidth=2, label="CarbonLock (Water + Nutrient Limited)")
ax1.set_title("Fig 1: 50-Year Total Carbon Trajectories & Uncertainty", fontweight="bold")
ax1.set_xlabel("Years")
ax1.set_ylabel("Total Carbon Stock (tC/ha)")
ax1.legend(loc="upper left", fontsize=8.5)
ax1.grid(True, alpha=0.3)

ax2 = axes[0, 1]
ax2.plot(t_eval, B_cl, color="tab:green", linewidth=2.2, label="Biomass Carbon (B)")
ax2.plot(t_eval, S_cl, color="tab:brown", linewidth=2.2, label="Soil Carbon (S)")
ax2.set_title("Fig 2: CarbonLock Biomass vs. Soil Carbon Pools", fontweight="bold")
ax2.set_xlabel("Years")
ax2.set_ylabel("Carbon Stock (tC/ha)")
ax2.legend(loc="upper left")
ax2.grid(True, alpha=0.3)

ax3 = axes[1, 0]
multipliers = [1.0, 1.08, 1.2, 1.25, 1.35]
year_50_totals = []
for m in multipliers:
    sol = solve_ivp(carbon_model, (0, 50), y0, args=(r_base, K_base, litter_base, decomp_base, m, 0.65), t_eval=[50])
    year_50_totals.append(sol.y[0, -1] + sol.y[1, -1])

bars = ax3.bar([str(m) for m in multipliers], year_50_totals, color="steelblue", edgecolor="black")
ax3.set_title("Fig 3: Photosynthetic Sensitivity (Fixed decomp_mult = 0.65)", fontweight="bold")
ax3.set_xlabel("Photosynthesis Multiplier")
ax3.set_ylabel("Total Carbon at Year 50 (tC/ha)")
ax3.set_ylim(0, max(year_50_totals) * 1.15)
ax3.grid(axis="y", alpha=0.3)
for bar, val in zip(bars, year_50_totals):
    ax3.text(bar.get_x() + bar.get_width() / 2, val + 12, f"{val:.0f}", ha="center", fontweight="bold")

ax4 = axes[1, 1]
ax4.plot(t_cop_base, B_cop_base, color="tab:blue", alpha=0.75, linestyle="--", label="Baseline Biomass (B)")
ax4.plot(t_cop_cl, B_cop_cl, color="tab:green", linewidth=1.8, label="CarbonLock Biomass (B)")
ax4.plot(t_cop_cl, S_cop_cl, color="tab:brown", linewidth=2.2, label="CarbonLock Soil Carbon (S)")
ax4.set_title("Fig 4: 5-Year Short-Rotation Coppice (SRC) Dynamics", fontweight="bold")
ax4.set_xlabel("Years")
ax4.set_ylabel("Carbon Stock (tC/ha)")
ax4.legend(loc="upper left", fontsize=8.5)
ax4.grid(True, alpha=0.3)

plt.tight_layout(pad=2.5)
plt.savefig("carbon_lock_figures.png", dpi=300)
print("Saved updated figure panel as 'carbon_lock_figures.png'!")
plt.show()

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

# ==============================================================================
# 1. PATHS & BODE FILE CONFIGURATION
# ==============================================================================
BASE_DIR = Path(__file__).resolve().parent
DATA_DIR = BASE_DIR.parent / "data"
FIG_DIR = BASE_DIR.parent / "report" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

bode_files = {
    "pre":  DATA_DIR / "bode_preamp.csv",
    "bp":   DATA_DIR / "bode_bandpass.csv",
    "post": DATA_DIR / "bode_postamp.csv",
}

# Measured resistances of the input voltage divider [Ohm]
R_LOW = 101.0
R_HIGH = 9900.0
# Attenuation factor P = (R_LOW + R_HIGH) / R_LOW
# Set to 1.0 if Channel 1 reference was probed AFTER the divider
DIVIDER_FACTOR = (R_LOW + R_HIGH) / R_LOW
OFFSET_DB = 20.0 * np.log10(DIVIDER_FACTOR)

# ==============================================================================
# 2. LOAD BODE PLOTS & COMPUTE \int |A(f)|^2 df
# ==============================================================================
bode_data = {}
for stage, path in bode_files.items():
    df = pd.read_csv(path, comment="#")
    freq = df["Frequency (Hz)"].to_numpy()
    mag_db_raw = df["Channel 2 Magnitude (dB)"].to_numpy()

    # Correct for voltage divider attenuation and convert to linear gain
    mag_db_true = mag_db_raw + OFFSET_DB
    gain_lin = 10.0 ** (mag_db_true / 20.0)

    bode_data[stage] = {"freq": freq, "db": mag_db_true, "lin": gain_lin}

# Verify that all three files share the exact same frequency grid
f_pre = bode_data["pre"]["freq"]
f_bp = bode_data["bp"]["freq"]
f_post = bode_data["post"]["freq"]
assert np.allclose(f_pre, f_bp) and np.allclose(f_pre, f_post), (
    "Error: frequency grids do not match!"
)

# Total cascaded gain bin by bin
A_tot_lin = bode_data["pre"]["lin"] * bode_data["bp"]["lin"] * bode_data["post"]["lin"]
A_tot_db = bode_data["pre"]["db"] + bode_data["bp"]["db"] + bode_data["post"]["db"]

# Numerical integration of |A(f)|^2 df via the trapezoidal rule
I_A2 = np.trapezoid(A_tot_lin**2, f_pre)

# Correlated uncertainty from the voltage divider (enters as P^6 -> 6 * sigma_P / P ~ 6%)
err_I_A2 = 0.06 * I_A2

print(f"Max total gain:         {np.max(A_tot_lin):.2e} ({np.max(A_tot_db):.2f} dB)")
print(f"Integral |A(f)|^2 df  = ({I_A2:.3e} +/- {err_I_A2:.3e}) Hz")

# --- Plot individual stages + total gain ---
fig_bode, ax_b = plt.subplots(figsize=(9, 5))
ax_b.set_xscale("log")
ax_b.plot(f_pre, bode_data["pre"]["db"],  label="Pre-amplifier",    color="blue",   alpha=0.8)
ax_b.plot(f_pre, bode_data["bp"]["db"],   label="Band-pass filter", color="green",  alpha=0.8)
ax_b.plot(f_pre, bode_data["post"]["db"], label="Post-amplifier",   color="orange", alpha=0.8)
ax_b.plot(f_pre, A_tot_db,                label="Total (product)",  color="crimson", lw=2)
ax_b.set_xlabel("Frequency (Hz)")
ax_b.set_ylabel("True Gain (dB)")
ax_b.set_title("Bode Magnitude Plots of Individual Stages and Total Gain")
ax_b.grid(True, which="both", ls="--", alpha=0.4)
ax_b.legend()
fig_bode.tight_layout()


# ==============================================================================
# 3. EXPERIMENTAL DATA — PART 2 (THERMAL NOISE)
# ==============================================================================
R_kohm = np.array([0.0, 0.51, 0.68, 1.00, 1.50, 2.20, 3.30, 4.70, 6.80, 8.20, 10.0])
R = R_kohm * 1e3  # [Ohm]

# 1% resistor tolerance (zero uncertainty for the R = 0 Ohm short-circuit jumper)
sigma_R = R * 0.01

# Mean DC output voltages V_RMS measured on the oscilloscope [V]
V_rms = np.array([
    0.05025, 0.05217, 0.05268, 0.05418, 0.05585,
    0.05760, 0.06058, 0.06513, 0.06973, 0.07405, 0.07865
])

# Uncertainty on V_RMS [V]
sigma_V = np.full_like(V_rms, 0.0004)

# Room temperature [K]
T = 292.15
err_T = 1.0

# Dependent variable y = V_RMS^2 and propagated uncertainty
y = V_rms**2
sigma_y = 2.0 * V_rms * sigma_V

# ==============================================================================
# 4. WEIGHTED LINEAR FIT & BOLTZMANN CONSTANT ESTIMATE
# ==============================================================================
def linear_model(r, q, m):
    return q + m * r

# Step 1: preliminary fit using only sigma_y to estimate the slope m
popt_init, _ = curve_fit(linear_model, R, y, sigma=sigma_y, absolute_sigma=True)
m_init = popt_init[1]

# Step 2: effective variance method incorporating sigma_R
sigma_eff = np.sqrt(sigma_y**2 + (m_init * sigma_R)**2)
popt, pcov = curve_fit(linear_model, R, y, sigma=sigma_eff, absolute_sigma=True)
q_fit, m_fit = popt
err_q, err_m = np.sqrt(np.diag(pcov))

# Chi-square evaluated with effective uncertainties
residuals = y - linear_model(R, q_fit, m_fit)
chi2 = np.sum((residuals / sigma_eff) ** 2)
ndof = len(R) - 2

# Boltzmann constant and relative uncertainty propagation (includes 0.5% ADC systematic)
k_B_meas = m_fit / (4.0 * T * I_A2)
err_kB = k_B_meas * np.sqrt(
    (err_m / m_fit) ** 2
    + (err_T / T) ** 2
    + (err_I_A2 / I_A2) ** 2
    + (0.5 / 100.0) ** 2
)
k_B_true = 1.380649e-23  # CODATA exact value [J/K]

print("\n--- LINEAR FIT RESULTS ---")
print(f"Intercept V_0n^2  = ({q_fit:.4e} +/- {err_q:.4e}) V^2")
print(f"Slope m           = ({m_fit:.4e} +/- {err_m:.4e}) V^2/Ohm")
print(f"Chi2 / ndof       = {chi2:.2f} / {ndof} (reduced = {chi2 / ndof:.2f})")
print(f"Measured k_B      = ({k_B_meas:.3e} +/- {err_kB:.3e}) J/K")
print(f"Compatibility     = {abs(k_B_meas - k_B_true) / err_kB:.2f} sigma")

# ==============================================================================
# 5. FIT & RESIDUALS PLOT
# ==============================================================================
fig, (ax1, ax2) = plt.subplots(
    2, 1, figsize=(8, 6), sharex=True, gridspec_kw={"height_ratios": [3, 1]}
)

R_plot = np.linspace(0, max(R) * 1.05, 200)
ax1.errorbar(R / 1e3, y, yerr=sigma_y, fmt="o", color="navy", capsize=3, label="Experimental data")
ax1.plot(
    R_plot / 1e3,
    linear_model(R_plot, q_fit, m_fit),
    "-",
    color="crimson",
    label=f"Best fit ($\\chi^2$/ndof = {chi2:.1f}/{ndof})",
)
ax1.set_ylabel(r"$V_{\mathrm{RMS}}^2\ [\mathrm{V}^2]$")
ax1.set_title("Verification of the Johnson--Nyquist Law")
ax1.grid(True, ls="--", alpha=0.5)
ax1.legend()

ax2.axhline(0, color="crimson", ls="--", lw=1)
ax2.errorbar(R / 1e3, residuals, yerr=sigma_y, fmt="o", color="navy", capsize=3)
ax2.set_xlabel(r"$R\ [\mathrm{k}\Omega]$")
ax2.set_ylabel(r"Residuals [$\mathrm{V}^2$]")
ax2.grid(True, ls="--", alpha=0.5)

fig.tight_layout()

plt.show()
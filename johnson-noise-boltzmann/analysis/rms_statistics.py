from pathlib import Path
import numpy as np
import pandas as pd

# ==============================================================================
# REPEATED V_RMS MEASUREMENTS FOR A SINGLE TEST RESISTOR
# ==============================================================================
BASE_DIR = Path(__file__).resolve().parent
DATA_FILE = BASE_DIR.parent / "data" / "vrms_waveforms" / "10k_2.csv"

df = pd.read_csv(DATA_FILE, comment="#")
V = df["Channel 2 (V)"].to_numpy()

n_samples = len(V)
mean_v = np.mean(V)

# Sample standard deviation (ddof=1) -> uncertainty on a SINGLE measurement
sigma_single = np.std(V, ddof=1)

# Standard error of the mean -> uncertainty on the average V_RMS
sigma_mean = sigma_single / np.sqrt(n_samples)

# Relative percentage uncertainty on a single measurement
rel_err_pct = (sigma_single / mean_v) * 100.0

print(f"Number of samples N          = {n_samples}")
print(f"Mean V_RMS                   = {mean_v:.5f} V ({mean_v * 1e3:.2f} mV)")
print(f"Std. dev. (single sample)    = {sigma_single:.5f} V ({sigma_single * 1e3:.2f} mV)")
print(f"Relative error (single)      = {rel_err_pct:.2f} %")
print(f"Standard error of the mean   = {sigma_mean:.5f} V ({sigma_mean * 1e3:.2f} mV)")
# Experiment 06 — Thermal Noise and Measurement of the Boltzmann Constant

Experimental verification of the **Johnson–Nyquist relation** for thermal noise in resistors and extraction of the Boltzmann constant $k_B$.

## Overview

The experiment is divided into two main stages:

1. **Amplifier Chain Characterization:** Measurement of the Bode magnitude plots ($100\,\text{Hz}$ – $100\,\text{kHz}$, $500\,\text{pts/dec}$) for each individual block — instrumentation pre-amplifier (`INA114`), active band-pass filter (`AD708`), and post-amplifier (`AD708`) — using a $1/99$ resistive voltage divider ($R_a = 9.90\,\text{k}\Omega$, $R_b = 101\,\Omega$) at the input to prevent saturation, followed by a linearity check of the RMS-to-DC converter (`AD736`).
2. **Thermal Noise Measurement:** Acquisition of $V_{\text{RMS}}$ over a $10\,\text{s}$ window for 11 test resistors ranging from $0\,\Omega$ (short circuit) to $10\,\text{k}\Omega$ at $T = (292.2 \pm 1.0)\,\text{K}$, and weighted linear least-squares fit of $V_{\text{RMS}}^2$ versus $R$:

$$V_{\text{RMS}}^2 = V_{0n}^2 + 4 k_B T R \int_0^{+\infty} |A(f)|^2\,df$$

## Key Results

| Parameter | Value |
| :--- | :--- |
| Voltage divider factor $P$ | $(99 \pm 1)$ ($(39.91 \pm 0.09)\,\text{dB}$) |
| Max total gain $A_{\max}$ | $1.45 \times 10^5$ ($103.21\,\text{dB}$) |
| Gain-squared integral $\int \|A(f)\|^2\,df$ | $(2.29 \pm 0.14) \times 10^{13}\,\text{Hz}$ |
| Intercept $V_{0n}^2$ | $(2.541 \pm 0.020) \times 10^{-3}\,\text{V}^2$ |
| Slope $m$ | $(3.567 \pm 0.054) \times 10^{-7}\,\text{V}^2/\Omega$ |
| $\chi^2 / \text{ndof}$ | $7.20 / 9$ ($\chi^2_{\text{red}} = 0.80$) |
| **Measured $k_B$** | **$(1.334 \pm 0.083) \times 10^{-23}\,\text{J/K}$** |
| Compatibility with CODATA value | $0.56\,\sigma$ |

## How to Run

From this experiment's root directory:

```bash
python3 analysis/boltzmann_analysis.py
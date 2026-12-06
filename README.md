# Advanced Physics Lab III — Electronics & Instrumentation

Personal repository containing theory notes, laboratory reports, raw data, and numerical analysis scripts for the **Advanced track** of the Physics Lab III course (Analog Electronics & Instrumentation).

All measurements were carried out using the **Digilent Analog Discovery 2 (AD2)** and WaveForms, while data analysis, error propagation, and plotting were implemented in Python.

## Repository Structure

Each experiment is self-contained inside a numbered folder following this layout:

- `theory/` — Concise theoretical introduction and derivations (PDF / LaTeX)
- `report/` — Full laboratory report with results, plots, and discussion (PDF / LaTeX)
- `analysis/` — Python scripts or Jupyter notebooks for numerical integration, fitting, and plotting
- `data/` — Raw experimental datasets exported from WaveForms / AD2 (`.csv`)

## Experiments Index

| # | Experiment | Theory | Report | Code | Key Result |
| :---: | :--- | :---: | :---: | :---: | :--- |
| 06 | Thermal (Johnson–Nyquist) Noise & Measurement of $k_B$ | [PDF](06_johnson-noise-boltzmann/theory/johnson_noise_theory.pdf) | [PDF](06_johnson-noise-boltzmann/report/report_exp06.pdf) | [Scripts](06_johnson-noise-boltzmann/analysis/) | $k_B = (1.33 \pm 0.08) \times 10^{-23}\,\text{J/K}$ ($0.56\,\sigma$) |

## Requirements

To reproduce the analyses and plots locally, install the required Python packages:

```bash
pip install -r requirements.txt
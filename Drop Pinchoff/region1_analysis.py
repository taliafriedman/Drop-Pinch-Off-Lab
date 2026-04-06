"""
Region 1 – Drop Pinch-Off Analysis
====================================
Fits a linear model to the log-transformed radius vs. time data collected
during Region 1 (the hourglass phase) of a glycerin-solution droplet
pinch-off experiment.

Model
-----
    log(r_min) = α · log(t − τ) + B

where α is a dimensionless exponent expected to be proportional to γ/η
(surface tension / viscosity), and τ is the pinch-off frame.

Usage
-----
    python region1_analysis.py

The script expects a whitespace-delimited data file ``r1_data.txt`` in the
working directory with three columns and no header:

    log(f - f0)    log(r_min)    σ_log(r)

Outputs
-------
    Region1_fit.png   –  Plot of the data and best-fit line (300 dpi).
"""

import numpy as np
import matplotlib.pyplot as plt

from utils import data_fit, linear, plot_linear_fit

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
DATA_FILE = "r1_data.txt"
INITIAL_GUESS = [0.67, 1.0]   # [slope A, intercept B]
OUTPUT_FIGURE = "Region1_fit.png"

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
log_time, log_radius, log_radius_err = np.loadtxt(
    DATA_FILE, unpack=True, skiprows=0
)

print("Loaded log(f - f0) values:")
print(log_time)

# ---------------------------------------------------------------------------
# Fit
# ---------------------------------------------------------------------------
pf, pferr, chisq, dof = data_fit(
    INITIAL_GUESS, linear, log_time, log_radius, log_radius_err
)

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
fig, ax = plot_linear_fit(
    x=log_time,
    y=log_radius,
    yerr=log_radius_err,
    pf=pf,
    pferr=pferr,
    chisq=chisq,
    dof=dof,
    title="Region 1 Linear Fit",
    xlabel=r"$\log(f - f_0)$",
    ylabel=r"$\log(r_{\min})$",
    save_path=OUTPUT_FIGURE,
)

plt.show()

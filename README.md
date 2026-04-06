# Drop Pinch-Off Lab — Data Analysis

Analysis code for the **Experimental Physics 211: Drop Pinch-Off Lab**.

We study how surface tension (γ) and viscosity (η) govern the evolving
minimum radius of a falling glycerin-solution droplet, fitting the power-law
model:

```
log(r_min) = α · log(t − τ) + B
```

separately for two morphological regions of the drop.  The key result is that
**α ∝ γ / η**: surface tension resists thinning (larger r_min, smaller α in
Region 1) while viscosity prolongs the cylinder phase (Region 2).

---

## Repository layout

```
.
├── utils.py               # Shared curve-fitting and plotting helpers
├── region1_analysis.py    # Region 1 (hourglass phase) analysis
├── region2_analysis.py    # Region 2 (cylinder phase) analysis
├── r1_data.txt            # Region 1 measurement data  (not tracked — see below)
├── r2_data.txt            # Region 2 measurement data  (not tracked — see below)
└── README.md
```

---

## Data format

Each data file is a plain-text, whitespace-delimited table with **no header**
and three columns:

| Column | Quantity | Notes |
|--------|----------|-------|
| 1 | `log(f − f₀)` | Log of frames before pinch-off |
| 2 | `log(r_min)` | Log of minimum radius (pixels) |
| 3 | `σ_log(r)` | Uncertainty: `σ_r / r_min` |

---

## Dependencies

| Package | Version tested |
|---------|---------------|
| Python  | ≥ 3.8 |
| NumPy   | ≥ 1.20 |
| SciPy   | ≥ 1.6 |
| Matplotlib | ≥ 3.3 |

Install with:

```bash
pip install numpy scipy matplotlib
```

---

## Usage

Run each analysis script from the directory containing the data files:

```bash
python region1_analysis.py   # produces Region1_fit.png
python region2_analysis.py   # produces Region2_fit.png
```

---

## Results summary

| Region | α (slope) | Dominant physics |
|--------|-----------|-----------------|
| 1 (hourglass) | 0.69 ± 0.02 | Surface tension |
| 2 (cylinder)  | 0.79 ± 0.13 | Viscosity |

The larger slope in Region 2 reflects the reduced resistance to thinning
once the drop enters the low-surface-tension cylinder phase.

---

## Physics background

The drop passes through three distinct shapes:

1. **Region 1 – Hourglass**: surface tension dominates; slow, symmetric
   thinning.
2. **Region 2 – Cylinder**: viscosity takes over; a long, thin thread forms.
3. **Region 3 – Needle**: rapid pinch-off.

We fit Regions 1 and 2 independently because the dominant physics differs.
The exponent α encodes the ratio γ/η, making it possible to compare fluids
of different viscosities without converting pixel measurements to physical
units.

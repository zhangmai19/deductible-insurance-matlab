# Deductible Insurance: Numerical Figures

This repository contains the numerical figure code for the two-dimensional buyer-type example in our deductible-insurance paper. The main deliverable is a three-dimensional plot of the **actual deductible** (d(\theta,\varphi)) over the full type square. Its highlighted diagonal is the computed path (d(t,t)=h_c(t)).

![Three-dimensional allocation surface](previews/family-surface-3d-preview.png)

## Quick start

Open MATLAB in this directory and run:

```matlab
make_family_figure
```

This reads the included `family-figure-data.mat` and writes the three-panel figure (`family-fancy-matlab.pdf` and `.png`) and a larger three-dimensional figure (`family-surface-3d-matlab.pdf`, `.png`, and a rotatable `.fig`). To recompute the data from the model primitives in MATLAB, run `make_family_figure(true)`.

The companion Python implementation independently recomputes the figure data and produces the supplied preview designs:

```bash
python3 -m pip install -r requirements.txt
python3 family_figure_preview.py
```

The Python script writes `family-designed-preview.png/.pdf`, `family-surface-3d-preview.png/.pdf`, and updates `family-figure-data.mat` in the repository directory. The committed copies in `previews/` make the figure design visible without running either program.

## Files

| File | Purpose |
|---|---|
| `make_family_figure.m` | MATLAB calculation and publication-style three-panel and three-dimensional figures |
| `family_figure_preview.py` | Independent Python computation, numerical checks, previews, and MATLAB data export |
| `family-figure-data.mat` | Companion numerical data for the default MATLAB run |
| `previews/` | Rendered Python PNG and PDF previews |
| `requirements.txt` | Python plotting dependencies |

## Model and checks

The two private types are independently uniform on ([0,1]). Loss support is ([0,1]), the deductible interval is (J=[0.45,0.55]), the maximal rate is (K=0.8), and the plot uses (eta=10^{-6}) and (arepsilon=2\times10^{-8}). The scripts use the central-region formulas (A=1) and (D=\gamma) from the paper's example. Both type axes use the complete interval ([0,1]); the surface height and color are the actual deductible, with no visual amplification of the small loss-exposure effect.

The figure identifies the upper-left diagonal endpoint as ((\theta,\varphi)=(0,0)). Other type corners are labelled as ordered coordinate pairs, avoiding ambiguity where the axes meet in projection. The copper curve uses its true height on the computed surface.

The Python run checks the bridge endpoint signs and balance root, path monotonicity, a sampled rank-map slope, and the diagonal identity. With the included parameters, it reports approximately (c=0.9660718633), (alpha=0.53694108), (eta=0.62514429), and maximum diagonal mismatch (2.2\times10^{-16}). These are floating-point checks. The paper's analytic result applies for sufficiently small positive (arepsilon), without an explicit threshold; this plot does not certify global optimality at the displayed numeric value.

## Requirements and validation

`make_family_figure.m` uses base MATLAB interfaces intended for R2020b or later and no optional toolboxes. MATLAB and Octave were unavailable when this repository was prepared, so the MATLAB code has been statically reviewed but **has not yet been executed**. The Python script and all committed previews were run and visually checked with Python 3.11, NumPy 2.5.1, SciPy 1.18.0, and Matplotlib 3.11.1. Font and spacing differences between MATLAB and Python may require small visual adjustments after a MATLAB run.

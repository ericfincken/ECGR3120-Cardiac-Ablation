# Magnetically Steered Cardiac Ablation

ECGR 3120 course project by John Eric Fincken.

This Python simulation follows a magnetic catheter system from the navigation coils to the power delivered into heart tissue. It computes coil fields, catheter tip angle, coil heat and force, tissue impedance, and a lesion volume estimate based on an electrical power cutoff.

## Setup

Install Python 3.9 or newer. Open a terminal in this folder, then run:

```text
python -m pip install -r requirements.txt
```

The required libraries are NumPy, SciPy, Matplotlib, and pytest.

## Check the code

```text
python -m pytest -q
```

The original course test suite contains 29 acceptance tests. A readable summary is also available:

```text
python check.py
```

## Run the simulations

Run these commands from this folder. Each milestone script prints numerical results and saves a PNG graph in `figures/`.

```text
python scripts/m0_warmup.py
python scripts/m1_navigation_field.py
python scripts/m2_steering.py
python scripts/m3_coil_budget.py
python scripts/m4_tissue.py
python scripts/m5_system.py
```

Milestone 0 is the supplied straight-wire example. Milestones 1 through 5 produce the project results. The tissue solver and finer grids can take longer to run.

## Reproduce the extra report calculations

After running the milestone scripts, the following optional commands reproduce the finer-grid field comparison and the report layout of the tissue graphs:

```text
python design_analysis.py > design_results.json
python tissue_figure.py
```

`design_analysis.py` compares 40, 80, and 160 mT at five command angles using 12 and 24 cells per electrode radius. It prints the data as JSON. `tissue_figure.py` saves `figures/m4_tissue_report.png`.

## Files

- `emlab/` holds the physics calculations and supplied model settings.
- `scripts/` holds the warm-up and five milestone drivers.
- `tests/` holds the original acceptance tests.
- `check.py` prints a readable test summary.

## Model limits and assistance

This is an educational model. The tissue calculation uses fixed conductivity values and a static electrical approximation. The lesion volume estimate counts tissue above a power-density cutoff. Predicting injury would require heat flow, blood cooling, and thermal dose over time. Contact depth comes from the supplied geometric rule, and each navigation coil is represented as a thin loop.

AI assistance was used for implementation, analysis, and report drafting. The supplied course tests and scripts were preserved.

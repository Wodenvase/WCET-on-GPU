# Model-Based WCET Analysis of GPU Kernels (Julia)

This repository contains a Julia-only research scaffold to study Worst-Case Execution Time (WCET) bounds for GPU-like kernels under abstract scheduling and interference models.

Quick start

1. Start Julia in this project:

```bash
cd /Users/dipantabhattacharyya/GPU
julia --project=.
]
pkg> instantiate
pkg> add --project=. Plots Distributions StatsBase
```

2. Run the example sweep:

```bash
julia --project=. run_example.jl
```

Outputs are written to `outputs/` (plots and CSV summaries).

Output files

- `wcet_alpha_<α>_S_<S>.png` — Plots observed (simulated) execution time vs analytical bounds:
	- Solid line: Observed (simulator)
	- Dashed line: Analytical conservative WCET
	- Dotted line: Analytical work-conserving WCET

- `pess_alpha_<α>_S_<S>.png` — Pessimism curve for the conservative analytical bound:
	- Y-axis: Pessimism = (T_WCET - T_observed) / T_observed
	- Shows how the conservative bound grows with number of blocks `B` for given `S` and `α`.

Notes:
- Filenames include the memory contention factor `α` and SM count `S` for quick reference.
- `wcet_*.png` helps judge absolute bound tightness; `pess_*.png` visualizes relative pessimism.

Project structure

- `src/GPUWCET.jl` : Analytical models, simulator, plotting helpers.
- `run_example.jl` : Parameter sweep and visualization example.
- `Project.toml` : Minimal dependency manifest.

Purpose

This is a deterministic, abstract simulator and analytical model (not a GPU emulator). Use it to quantify WCET pessimism under different scheduling and interference assumptions.

License

For research use. Cite appropriately in publications.

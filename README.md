# nepal-rc-sensitivity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25523491.svg)](https://doi.org/10.5281/zenodo.25523491)

Open, reproducible code and data for the global sensitivity analysis of Nepali reinforced-concrete (RC) frames designed to **NBC 205:1994** and **NBC 205:2012**.

The repository contains fibre-based OpenSeesPy models, the Sobol sampling and analysis workflow, and the complete outputs of the nonlinear pushover runs reported in the accompanying manuscript. It is intended both to reproduce the paper and to give students and researchers a reusable starting point for RC frame modelling in Nepal.

## Highlights

- Two-bay, three-storey two-dimensional RC frames detailed to the 1994 and 2012 NBC 205 guidelines.
- Six uncertain inputs: concrete strength, steel yield strength, dead load, core confinement, steel hardening and column cover.
- Variance-based global sensitivity analysis with SALib (first- and total-order Sobol indices).
- 8,192 pushover runs per frame at N = 1,024, plus cover-spread, coefficient-of-variation and strength-distribution robustness runs.
- Outputs: secant stiffness at 0.05% roof drift, base shear at 1% and 2% roof drift, maximum inter-storey drift at 2% roof drift, peak base shear and drift localisation.

## Repository layout

```text
frame_model.py      fibre sections, material models and input sampling
frame3.py           frame builder, pushover analysis, Sobol driver and recompute()
run_sobol3.py       command-line entry point for new Sobol runs
check_elastic.py    small elastic/verification checks
basic.ipynb         exploratory notebook
frame_v1.ipynb      earlier frame development notebook
test.ipynb          scratch notebook
data/               sample outputs and Sobol indices for every reported run
figures/            figure output
```

## Requirements

Tested with **Python 3.12 on Windows**. The core dependencies are:

```text
numpy==2.5.5
pandas==3.1.2
scipy==1.18.1
matplotlib==3.11.2
SALib==1.6.0
openseespy==3.8.0.0
```

Create an environment and install them:

```bash
python -m venv .venv
# Windows
.venv\Scripts\activate
# Linux / macOS
# source .venv/bin/activate

pip install -r requirements.txt
```

OpenSeesPy wheels are platform-specific. If `pip install openseespy` fails on your system, see the OpenSeesPy installation notes for your platform.

## Quick start

Run a small Sobol analysis (N = 256 base samples, 2,048 pushover runs) for either frame:

```bash
python run_sobol3.py A 256
python run_sobol3.py B 256
```

The results are written to:

```text
data/sobol_3s_A_N256_samples.csv
data/sobol_3s_A_N256_indices.csv
```

The full baseline analyses in the paper use N = 1,024 (8,192 runs per frame):

```bash
python run_sobol3.py A 1024
python run_sobol3.py B 1024
```

Each run takes roughly one second, so a full baseline takes several hours. The published sample files are already in `data/`; you do not need to rerun the models to obtain the paper's indices.

To recompute the published indices from a stored sample file without rerunning OpenSees:

```bash
python -c "import frame3 as f3; f3.recompute('3s_A', 1024)"
python -c "import frame3 as f3; f3.recompute('3s_B', 1024)"
```

This applies the paper's treatment of runs that stopped before 2% roof drift and writes `*_indices_final.csv`.

### Robustness runs

```bash
python run_sobol3.py A 256 sd=4       # cover SD 4 mm
python run_sobol3.py A 256 sd=12      # cover SD 12 mm
python run_sobol3.py B 256 equal      # 1994 frame with 2012 input spreads
python run_sobol3.py B 256 dist=A     # 1994 frame with 2012 strength distributions
python run_sobol3.py A 256 dist=B     # 2012 frame with 1994 strength distributions
```

## Frame scenarios

| Property | Scenario A | Scenario B |
|---|---|---|
| Guideline | NBC 205:2012 | NBC 205:1994 |
| Storey height | 2.75 m | 3.2 m (assumed) |
| Concrete | M20 | M15 |
| Reinforcement | Fe500, bar areas scaled by 415/500 | Fe415 |
| Seismic coefficient, zone A | 0.09 | 0.08 |
| Concrete strength prior | lognormal, mean 15.7 MPa, CoV 0.24 | lognormal, mean 12.0 MPa, CoV 0.30 |
| Steel yield prior | lognormal, mean 554 MPa, CoV 0.047 | lognormal, mean 460 MPa, CoV 0.06 |

Shared inputs: column cover truncated normal, mean 40 mm, SD 8 mm, range 20–60 mm; beam dead load normal, mean 25 kN/m, CoV 0.10; confinement factor normal, mean 1.25, CoV 0.10, lower bound 1.0; steel hardening uniform, 0.5–2%.

## Data dictionary

Each `*_samples.csv` file has one row per pushover run. The main columns are:

| Column | Meaning |
|---|---|
| `K0` | secant stiffness at 0.05% roof drift |
| `V1` | base shear at 1% roof drift (kN) |
| `V2` | base shear at 2% roof drift (kN) |
| `ISD2` | maximum inter-storey drift at 2% roof drift (%) |
| `ISDstorey` | storey containing the maximum drift |
| `Vpeak` | peak base shear (kN) |
| `end_drift` | roof drift reached by the analysis (%) |
| `reason` | 0 = completed; 4 = stopped before 2% drift and treated as described in the paper |
| `retried` | number of retries with a smaller displacement step |
| `fc`, `fy`, `DL`, `k_conf`, `b_hard`, `cover` | sampled input values |

Each `*_indices.csv` or `*_indices_final.csv` file contains `S1`, `ST`, `S1_conf` and `ST_conf` for every output–input pair.

File-name tags: `A` and `B` are the 2012 and 1994 frames; `N256`/`N1024` are the base sample sizes; `sd4`/`sd12` are cover standard deviations; `Adist`/`Bdist` are exchanged strength distributions; `Aspreads` is the 1994 frame with the 2012 coefficients of variation.

## Model assumptions

- Two-dimensional frames with force-based beam–column elements and fibre sections.
- All members of a frame share the same sampled material properties (full correlation).
- Columns include P-Delta; a rigid diaphragm ties each floor.
- Gravity load is dead load plus 25% of live load; the roof carries 0.6 times the floor dead load and 1.5 kN/m live load.
- Lateral load is distributed in proportion to floor weight times height and applied under displacement control to 2.5% roof drift.
- Outputs are evaluated at 1% and 2% roof drift; runs that fail to reach 2% are retried and, if necessary, treated as described in the manuscript.

## Reproducibility

The `data/` folder contains the exact sample files used for the published indices, so the final indices can be regenerated with `frame3.recompute()` without any OpenSees runs. New runs draw a fresh Sobol sample (SALib default), so they will differ from the published indices by Monte Carlo error even when the model is unchanged.

## Citation

If you use this code or data, please cite the repository and the accompanying manuscript:

```bibtex
@misc{upadhyay2026nepalrc,
  author       = {Upadhyay, Aayush},
  title        = {nepal-rc-sensitivity: Global sensitivity analysis of Nepali RC frames},
  year         = {2026},
  publisher    = {Zenodo},
  version      = {v1.0.2},
  doi          = {10.5281/zenodo.25523491},
  url          = {https://doi.org/10.5281/zenodo.25523491}
}
```

The archived release is on Zenodo: concept DOI `10.5281/zenodo.25523491` (all versions), v1.0.2 DOI `10.5281/zenodo.25523492`. The manuscript is in preparation; update this section with the journal DOI when it is published. A `CITATION.cff` file is included for GitHub's citation button.

## License

Released under the [MIT License](LICENSE).

## Contact

Aayush Upadhyay — GitHub [@upaayu14-coder](https://github.com/upaayu14-coder)

Issues and pull requests are welcome. For substantial changes, please open an issue first so the scope can be discussed.

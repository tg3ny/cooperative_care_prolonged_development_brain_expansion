# Cooperative care and childhood first simulation

This repository contains the complete Python code and data supporting the manuscript “Cooperative care as a candidate mechanism linking prolonged childhood and brain expansion in human evolution” by Tobias Grossmann. Three agent-based evolutionary simulations test whether a cooperative-care context can extend a developmental-duration trait before brain expansion, accompany later brain expansion when an energetic ceiling is relaxed, and generate a route distinct from care-independent energetic relaxation.

The repository is self-contained for verification and figure regeneration. Trajectory tables are stored as gzip-compressed CSV files. The two largest datasets are divided into control and treatment files so every individual file is below GitHub’s browser-upload limit; the figure-generation script concatenates the pairs automatically.

## Repository contents

```text
code/                         Simulation, analysis, and figure scripts
selection_strength_check/     Selection-strength analysis added in v1.1.0 (plan, code, results, README)
knowledge_limit_check/        Knowledge-limit analysis added in v1.1.0 (plan, code, results, README)
same_generation_check/        Check of the recording of population means, added in v1.1.2 (code, results, README)
Data_S*.csv, *.json, *.csv.gz Primary results and complete trajectories at repository root
docs/DATA_DICTIONARY.md       File and variable definitions
docs/REPRODUCIBILITY.md       Full regeneration workflow
checksums/SHA256SUMS          Integrity hashes for code and data
verify_repository.py          Automated integrity and result checks
requirements.txt              Tested Python dependencies
CITATION.cff                  Software and dataset citation metadata
LICENSE.md                    Code and data licenses
```

## Quick verification

Python 3.12 is recommended.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python verify_repository.py
```

The verification script checks the manifest, data dimensions, replicate counts, random-seed metadata, and the principal numerical results reported in the manuscript.

## Regenerate figures from the deposited data

From the repository root:

```bash
python code/generate_simulation1_figures.py --data-dir . --output-dir figures/generated
python code/generate_figures.py --data-dir . --output-dir figures/generated
python code/visualize_alternative_models.py \
  --input Data_S4_Alternative_Models.csv \
  --output figures/alternative_models
python code/generate_supplementary_figures.py --data-dir . --output-dir figures/generated
python code/make_figure1_model_diagram.py
python code/equilibrium_analysis.py
```

The first command regenerates Figures 1 and 2 (in v1.1.2, two labels in panel B of Figure 2 were corrected; see "Changes in v1.1.2"); the second regenerates Figure 3, Figure 4, and Figure 3—figure supplement 1; the third regenerates Figure 1—figure supplement 4. The fourth (added in v1.1.1) redraws Figure 1—figure supplements 1, 2, 3, and 5 from the deposited data, and the fifth draws the model diagram. The last prints auxiliary convergence diagnostics that are not reported in the article. Generated figures are written to `figures/`, which is not tracked; fonts and spacing can differ slightly from the published images. The table under "Figure and table numbering in the article" maps these names to the figure numbers of the revised manuscript.

## Recompute the reported statistics

```bash
python code/reported_statistics.py
```

This script (added in v1.1.1) reads only deposited files and prints, in the order of the article, the statistics reported in the text, in Tables 2 to 4, and in the Supporting Information, including those that no other script prints (for example the equivalence test and confidence intervals of Simulation 1, the counts for the sensitivity sweep, and the net fitness and survival evaluated at the replicate means). Tables S5 and S6 are printed by the two `analyze.py` scripts described below.

## Full simulation regeneration

The simulations use 100 independent stochastic replicates per group and master seed 42 (the alternative-model analysis derives its seeds from each model name; see `docs/REPRODUCIBILITY.md`). Full regeneration is computationally intensive:

```bash
python code/childhood_first_simulation.py -n 100 -j -1 -o results/experiment1 --seed 42
python code/grey_ceiling_simulation.py -n 100 -j -1 --mode both -o results/ceiling --seed 42
python code/grey_ceiling_simulation.py -n 100 -j -1 --mode pure \
  --ceiling-ramp 50000 -o results/gradual_ramp --seed 42
```

See `docs/REPRODUCIBILITY.md` for output mappings and the alternative-model workflow.

## Analyses added in v1.1.0

Under the default parameters, survival lies close to its upper bound of 0.999, so selection is weak. The folder `selection_strength_check/` contains an analysis, added during peer review, that repeats Simulation 1 for the superlinear, linear, and saturating forms of the social return with a baseline mortality of about 10% per generation (20 replicates per condition, run with the recorded seeds of replicates 1-20). With survival below the bound, brain size is statistically equivalent in care and control populations under all three forms, and the form of the return governs how far childhood extends. The folder holds the plan written before the runs, the patch to the deposited simulation, all results, and its own README. 

The folder `knowledge_limit_check/` contains a second analysis that repeats Simulation 1 with the limit on knowledge (0.6 x brain size by default) set to 0.4 and 0.8 x brain size. Brain size under care stays within 1% of controls at every limit examined (0.4, 0.6, and 0.8 x brain size); under the default, accelerating return, a large and consistent lengthening of childhood occurs only when the baseline duration, which the limit sets, is not too short. To recompute the summaries and the figure from the deposited results:

```bash
python selection_strength_check/analyze.py
python selection_strength_check/make_figure_s7.py
python knowledge_limit_check/analyze.py
```

`make_figure_s7.py` writes `figures/generated/Figure_S7.png`; the image used in the article is `selection_strength_check/Figure_S7.png`.

## Recording of population means (v1.1.2)

The simulation scripts record population means after reproduction. The recorded means of `B`, `L`, and `S` are those of the newly produced generation, and the recorded mean of `K` is that of the generation that produced it. The dynamics do not depend on this convention, but quantities that combine the mean of `K` with the means of `B` or `L` (the ratio of `K` to 0.6 x `B`, and net fitness evaluated at the population means) mix two successive generations. `docs/DATA_DICTIONARY.md` describes the convention, and the folder `same_generation_check/` contains a check, run for the first 20 replicates of each condition of Simulations 2 and 3, in which all means are taken from one generation. The ratio of mean `K` to 0.6 x mean `B` changes by at most 0.3% and never exceeds 1, and net fitness at the means reaches the value at which survival is at its upper bound in the same populations. To print the summary from the deposited results:

```bash
python same_generation_check/summarize.py
```

## Figure and table numbering in the article

Script comments and docstrings keep the figure names of an earlier manuscript version. They correspond to the revised manuscript as follows.

| Name in this repository | Revised manuscript |
|---|---|
| (model diagram, `code/make_figure1_model_diagram.py`) | Figure 1 |
| Figure 1 | Figure 2 |
| Figure 2 | Figure 3 |
| Figure 3 | Figure 4 |
| Figure 4 | Figure 5 |
| Figure 1-figure supplements 1 to 5 (`code/generate_supplementary_figures.py` for 1, 2, 3, and 5; `code/visualize_alternative_models.py` for 4) | Figures S1 to S5 |
| Figure 3-figure supplement 1 | Figure S6 |
| (`selection_strength_check/make_figure_s7.py`) | Figure S7 |
| (`selection_strength_check/table_S5.csv`) | Table S5 |
| (`knowledge_limit_check/table_S6.csv`) | Table S6 |

## Key reported results

| Simulation | Result |
|---|---|
| Simulation 1 | Introducing the cooperative-care context increased childhood duration by 32.5% while brain size remained statistically equivalent under the prespecified ±2% bounds. |
| Simulation 2 | With an imposed care-gated ceiling lift, mean treatment brain size increased by approximately 34% relative to its Simulation 1 endpoint. |
| Simulation 3 | Cooperative-care and care-independent energetic conditions reached similar brain sizes but differed in childhood duration. The cooperative-care trajectories are numerically identical to those of Simulation 2 because the raised ceiling never binds. |

## Changes in v1.1.2

- Documented the recording convention described under "Recording of population means" (`docs/DATA_DICTIONARY.md`, the docstring of `code/reported_statistics.py`) and added the folder `same_generation_check/` with the code and results of the check.
- `K_ceiling_frac`, a column of the Simulation 2 and gradual-lift trajectory files, is now documented as invalid: it compares the knowledge of one generation with the brain sizes of the next, position by position. It is not used in the article.
- `code/generate_simulation1_figures.py`: in panel B of Figure 2 (Figure 3 of the revised manuscript), the label of the shaded region was changed from "Learning-storage gap" to "Divergence of S and K", and the axis label from "Change from Phase 1 baseline (%)" to "Change from start of Phase 2 (%)", because the baseline row (generation 10,000) is recorded after the first generation with care. The plotted values are unchanged.
- `code/reported_statistics.py` labels the quantities that use recorded means and prints how often the recorded ratio of `K` to 0.6 x `B` exceeds 1. The statistics that it computes are unchanged.

No simulation code and no data or result file was changed. The simulation scripts and all `Data_S*`, trajectory, and result files are byte-identical to v1.1.1.

## Changes in v1.1.1

- Added `code/reported_statistics.py`, which recomputes the reported statistics from the deposited data, and `code/generate_supplementary_figures.py`, which redraws Figures S1, S2, S3, and S5 from the deposited data. In v1.1.0 no script produced these four figures.
- `selection_strength_check/make_figure_s7.py` and `code/make_figure1_model_diagram.py` now write to `figures/generated/`. In v1.1.0 the first of these overwrote the deposited `Figure_S7.png`, after which `verify_repository.py` reported a checksum mismatch.
- The docstring and the printed summary of `code/equilibrium_analysis.py` were corrected. They stated that populations had reached equilibrium and converted generations to years, which neither the script's own output nor the article supports (Supporting Information, text S1(c)). The statistics that the script computes are unchanged.
- The documentation was updated.

No simulation code and no data or result file was changed. The simulation scripts in `code/`, the patched simulation files of the two added analyses, and all `Data_S*`, trajectory, and result files are byte-identical to v1.1.0 and, where they existed, to v1.0.0.

Comments and docstrings in the simulation scripts date from the original submission. Where they state that an accelerating (convex) social return is required for brain size to be maintained under care, they are superseded by the selection-strength analysis (`selection_strength_check/`) and by the article.

## Origin of the code

The simulation code was adapted in Python from the C++ code published with the Cultural Brain Hypothesis model (Muthukrishna M, Doebeli M, Chudek M, Henrich J. The Cultural Brain Hypothesis: how culture drives brain expansion, sociality, and life history. PLoS Comput Biol. 2018;14:e1006504; S1 Code; https://doi.org/10.1371/journal.pcbi.1006504), which is distributed under the Creative Commons Attribution License. Claude Code (Anthropic) was used to make this adaptation and to write the simulation and analysis code to the author's specifications; the author verified the code and its output.

## Model scope

The simulated populations are synthetic. `B`, `L`, `S`, and `K` are dimensionless model constructs rather than direct measurements of brain volume, life-history milestones, social behavior, or empirical knowledge. `Sub_care` is a dimensionless social-context parameter, not a count of helpers, care time, or calories. `B_max` is an imposed energetic constraint in arbitrary units. The model does not include body size, adiposity, explicit helper strategies, or allocation of energy among brain tissue, somatic growth, and reproduction.

The manipulations identify causal consequences within the specified fitness functions; they do not reconstruct historical causation in a fossil population. Stable internal filenames and selected output keys retain the word `experiment` for backward compatibility with the deposited data.

## Data availability and preservation

All data required to reproduce the manuscript’s statistics and figures are included here. The public repository is https://github.com/tg3ny/cooperative_care_prolonged_development_brain_expansion. Version `v1.1.2` identifies the repository snapshot associated with the revised manuscript. `v1.0.0` is the snapshot associated with the original submission (Zenodo, https://doi.org/10.5281/zenodo.22694519); `v1.1.0` added the two analyses made in revision and the model-diagram script (Zenodo, https://doi.org/10.5281/zenodo.24408976); `v1.1.1` made the changes listed under "Changes in v1.1.1" (Zenodo, https://doi.org/10.5281/zenodo.24422538); `v1.1.2` makes the changes listed under "Changes in v1.1.2". All versions are archived at Zenodo under https://doi.org/10.5281/zenodo.22694518.

## Contact

Tobias Grossmann  
Department of Psychology, University of Virginia  
tg3ny@virginia.edu

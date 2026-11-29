# Data dictionary

All deposited CSV, compressed CSV, and JSON data files are stored in the repository root to match the public GitHub layout. CSV files use a header row, comma delimiters, decimal points, and UTF-8 encoding. Compressed files use standard gzip compression and can be opened directly with `pandas.read_csv`. Simulation units are dimensionless model units unless stated otherwise.

## Primary files

| File | Rows | Purpose |
|---|---:|---|
| `Data_S1_Summary.csv` | 200 | Simulation 1 replicate-level endpoints, 100 control and 100 treatment replicates. |
| `Data_S2_Sensitivity.csv` | 81 | Parameter sweep across social benefit rate `r` and convexity exponent `e`; each cell averages 20 replicates per condition. |
| `Data_S3_Trajectories.csv.gz` | 200,000 | Simulation 1 generation-level trajectories. |
| `Data_S4_Alternative_Models.csv` | 5 | Alternative social-benefit model results (100 replicates per condition per specification; an independent run with its own seeds, so the superlinear row is a re-run of the Simulation 1 model). |
| `Data_S5_Equilibrium_Statistics.csv` | 8 | Phase-boundary equilibrium diagnostics. |
| `Data_S6_Pure_Summary.csv` | 200 | Simulation 2 replicate endpoints for the care-gated ceiling condition. |
| `Data_S7_Mixed_Summary.csv` | 200 | Simulation 3 replicate endpoints for cooperative-care and care-independent energetic routes. The treatment rows are numerically identical to the treatment rows of `Data_S6_Pure_Summary.csv` because the same seeds were used and the raised ceiling (110 or 118) never binds; only the control condition differs (ceiling 70 instead of 50). |
| `Data_S8_Pure_Results.json` | — | Simulation 2 parameters and analysis results. |
| `Data_S9_Mixed_Results.json` | — | Simulation 3 parameters and analysis results. |
| `Data_S10_Ramp_Results.json` | — | Gradual ceiling-lift parameters and analysis results. |
| `experiment2_control_trajectories.csv.gz` | 200,000 | Control trajectories for the instantaneous ceiling-lift analysis used in Figure 3. |
| `experiment2_treatment_trajectories.csv.gz` | 200,000 | Treatment trajectories for the instantaneous ceiling-lift analysis used in Figure 3. |
| `gradual_ceiling_control_trajectories.csv.gz` | 200,000 | Control trajectories for the gradual ceiling-lift analysis used in Figure 3—figure supplement 1. |
| `gradual_ceiling_treatment_trajectories.csv.gz` | 200,000 | Treatment trajectories for the gradual ceiling-lift analysis used in Figure 3—figure supplement 1. |

The two 400,000-row trajectory datasets are divided by condition solely to keep every repository file below GitHub’s browser-upload limit. `code/generate_figures.py` concatenates each control/treatment pair automatically; no observations were removed or altered.

## Common identifiers

- `replicate`: integer replicate identifier within a group, 1–100.
- `group`: simulation condition, `control` or `treatment`.
- `seed`: replicate-specific pseudorandom seed derived from master seed 42 (Simulations 1 to 3 and the ramp analysis). `Data_S4_Alternative_Models.csv` does not record seeds; see `docs/REPRODUCIBILITY.md`.
- `generation`: index of the simulated generation, counted from 0, after which the row was recorded (see "Recording convention").
- `phase`: sequential model phase.

## Trait variables

- `B`, `B_mean`, `B_std`: arbitrary heritable brain-size scalar and its within-population mean and standard deviation; it is not calibrated to brain volume or adjusted for body size.
- `L`, `L_mean`, `L_std`: developmental-duration scalar and its within-population mean and standard deviation; it is not years, growth rate, weaning age, age at maturity, or age at first reproduction.
- `S`, `S_mean`, `S_std`: dimensionless social-learning propensity and its within-population mean and standard deviation; it is not a measured social behavior.
- `K`, `K_mean`, `K_std`: payoff-bearing information derived within each generation; it is not an empirical measure of knowledge.
- `B_max`, `phase3_B_max`: imposed upper energetic constraint on the brain-size scalar in arbitrary units.
- `K_ceiling_frac`: not a valid measure and not used in the article. The simulation computes it after reproduction by comparing, position by position, the knowledge of the generation that has just been selected with the brain sizes of the newly produced agents, which are different individuals. It was intended as the share of agents at the knowledge limit; `same_generation_check/results.csv` gives that share computed within one generation (`share_at_knowledge_limit`).

## Recording convention

In each generation, agents learn, are selected, and the survivors produce the next generation. `Population.step()` in the simulation scripts returns its statistics at the end of this cycle, after reproduction. In every deposited file, the recorded `B`, `L`, and `S` statistics are therefore those of the newly produced generation, and the recorded `K` statistics are those of the generation that produced it (the new generation has not yet learned). The evolutionary dynamics do not depend on this convention. Quantities that combine recorded `K` with recorded `B` or `L` mix two successive generations and are approximate: the ratio `K_mean / (0.6 * B_mean)` can exceed 1 by a small amount (up to 0.5% in the endpoints of Simulations 1 to 3), although no agent holds more knowledge than 0.6 times its brain size. The folder `same_generation_check/` reruns 20 replicates per condition and takes all means from one generation; the differences are small and no reported result changes (Supporting Information, text S1(h)).

Trajectory rows are written when the generation index, counted from 0, is a multiple of 100, after that generation's cycle. The row labeled 10,000 therefore follows the first generation of Phase 2 (in treatment populations, the first generation with care), and the row labeled 100,000 follows the first generation of Phase 3. The last trajectory row of a phase (99,900 or 199,900) precedes the phase endpoint by 99 generations; the endpoints in the summary files (`phase2_*`, `phase3_*`) are recorded after the final generation of the phase (index 99,999 or 199,999).

Prefixes such as `phase2_` and `phase3_` identify the model phase at which an endpoint was measured. Internal source-code names containing `epoch`, `experiment`, or `nutrition_only` are retained for backward compatibility with earlier outputs; the manuscript uses “phase,” “simulation,” and “care-independent energetic route.”

## Derived outcome variables

- `delta_B`, `delta_L`: within-replicate change in brain size or childhood duration across the specified phases.
- `delta_B_percent`, `delta_L_percent`: relative between-condition difference in percent.
- `decoupled` or `decoupling`: whether the prespecified developmental-decoupling criterion was met: childhood extension of at least 10% and absolute brain-size difference below 2%.
- `t_stat_L`, `p_value_L`, `cohens_d`: independent-samples childhood comparison and standardized effect size.
- `p_tost_B`: equivalence-test p-value for brain size under ±2% bounds.

The JSON files contain the complete parameter dictionaries, master seed, replicate count, runtime metadata, and analysis outputs for their respective conditions.

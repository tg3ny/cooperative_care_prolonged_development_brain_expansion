# Same-generation check of the recorded population means

Added in release v1.1.2. Reported in the Supporting Information, text S1(h).

## Why

In each generation of the model, agents learn, are selected, and the survivors produce the next generation. The simulation scripts record population means at the end of this cycle, after reproduction. The recorded means of `B`, `L`, and `S` are therefore those of the newly produced generation, whereas the recorded mean of `K` is that of the generation that produced it, because the new generation has not yet learned.

The evolutionary dynamics do not depend on this convention. Two kinds of reported quantity do combine the recorded mean of `K` with the recorded means of `B` or `L`, and so mix two successive generations:

- the ratio of mean `K` to 0.6 x mean `B` (how close knowledge is to its limit), and
- net fitness evaluated at the population means (used to count populations at the upper bound on survival).

One consequence is visible in the deposited data: the recorded ratio exceeds 1 in 78 of the 200 endpoints of Simulation 1, 92 of 200 of Simulation 2, and 95 of 200 of Simulation 3 (largest value 1.005), although no agent can hold more knowledge than 0.6 times its brain size. The column `K_ceiling_frac` of the Simulation 2 and gradual-lift trajectory files is affected more seriously: it compares the knowledge of one generation with the brain sizes of the next, position by position, and is not a valid measure. It is not used in the article.

## What was done

The first 20 replicates of each condition of Simulations 2 and 3 were rerun with the deposited code (`code/grey_ceiling_simulation.py`, not modified) and the recorded seeds: 20 cooperative-care runs (identical in the two simulations), 20 control runs of Simulation 2, and 20 care-independent runs of Simulation 3. Phases 1 and 2 of these runs are Simulation 1. `run_check.py` wraps `Population.step` and, at the end of Phase 2 and of Phase 3, takes the means of all four quantities from one generation: the generation that learned and was selected in the final step of the phase. The wrapper draws no random number, so the runs are identical to the deposited ones; the reruns reproduce the deposited endpoints (relative differences below 1e-12).

## Files

- `run_check.py`: one run; `python same_generation_check/run_check.py MODE REPLICATE GROUP` with `MODE` `pure` (Simulation 2) or `mixed` (Simulation 3). About 1.5 minutes per run.
- `runs.txt`: the 60 runs.
- `results.csv`: 120 rows, one per run and phase. Columns ending in `_same` are means over one generation; columns ending in `_recorded` are the values that the simulation records and that are deposited.
- `summarize.py`: prints the summary below from `results.csv`.

To repeat all runs on a machine with `xargs`:

```bash
xargs -P 4 -L 1 python same_generation_check/run_check.py < same_generation_check/runs.txt
python same_generation_check/summarize.py --from-runs results/same_generation_check
```

The deposited results were produced with NumPy 2.5.3. Two of the runs (`pure 7 treatment` and `mixed 13 control`) were repeated with Python 3.12 and the versions pinned in `requirements.txt` and gave identical values.

## Results

Across the 100 combinations of population and phase, the means of the two successive generations differed by at most 0.33% in `B` and 0.47% in `L`.

| Phase end | Condition (n = 20) | Mean K / (0.6 x mean B), same generation: mean (min) | Same ratio from recorded means: mean (min to max) | Share of agents at the knowledge limit: mean (min) | Share of agents at the survival bound | Populations with net fitness at the means >= 6.91, same generation / recorded |
|---|---|---|---|---|---|---|
| Phase 2 | Care | 1.0000 (0.9996) | 0.9997 (0.9969 to 1.0033) | 0.998 (0.964) | 0.000 | 0 / 0 |
| Phase 2 | Control | 0.9980 (0.9744) | 0.9977 (0.9752 to 1.0007) | 0.944 (0.421) | 0.000 | 0 / 0 |
| Phase 3 | Cooperative care (Simulations 2 and 3) | 0.9996 (0.9927) | 0.9995 (0.9927 to 1.0028) | 0.989 (0.774) | 0.788 | 16 / 16 |
| Phase 3 | Control (Simulation 2) | 0.9992 (0.9924) | 0.9992 (0.9936 to 1.0013) | 0.972 (0.720) | 0.000 | 0 / 0 |
| Phase 3 | Care-independent (Simulation 3) | 0.9999 (0.9972) | 1.0000 (0.9973 to 1.0010) | 0.992 (0.870) | 0.611 | 12 / 12 |

- Taken from one generation, the ratio never exceeds 1, and it differs from the recorded ratio by at most 0.0033.
- Net fitness at the same-generation means differs from net fitness at the recorded means by at most 0.05, and the populations at or above 6.91 (the value at which survival reaches its upper bound of 0.999) are the same under both.
- No reported result changes. The statements in the article that knowledge was close to its limit and that most populations with a raised ceiling were at the survival bound at the end of Phase 3 hold when all means are taken from one generation.

## Limits

The check covers 20 of the 100 replicates per condition and the endpoints of Phases 2 and 3. It does not cover the sensitivity sweep, the alternative-model analysis, the gradual-lift analysis, or the selection-strength and knowledge-limit analyses, which use the same recording convention.

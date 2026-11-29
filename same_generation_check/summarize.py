#!/usr/bin/env python3
"""Summarize the same-generation check (Supporting Information, text S1(h)).

Usage, from the repository root:

    python same_generation_check/summarize.py                  # reads the deposited results.csv
    python same_generation_check/summarize.py --from-runs DIR  # reads the JSON files written by run_check.py into DIR

With --from-runs, the combined table is written to DIR/results.csv; the deposited results.csv is never overwritten.
"same" marks means taken from one generation (the generation that learned and was selected in the final step of a
phase); "recorded" marks the values that the simulation records and that are deposited (B, L, and S of the next
generation, K of the generation that produced it).
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
BOUND = float(np.log(999.0))          # net fitness at which survival reaches its upper bound of 0.999
CONDITIONS = [("pure", "treatment", "cooperative care (Simulations 2 and 3)"),
              ("pure", "control", "control (Simulation 2)"),
              ("mixed", "control", "care-independent (Simulation 3)")]

parser = argparse.ArgumentParser(description="Summarize the same-generation check.")
parser.add_argument("--from-runs", default=None, help="directory with the JSON files written by run_check.py")
args = parser.parse_args()

if args.from_runs:
    rows = []
    for name in sorted(glob.glob(os.path.join(args.from_runs, "*.json"))):
        run = json.load(open(name))
        for phase, snap in run["snapshots"].items():
            rows.append(dict(mode=run["mode"], replicate=run["replicate"], group=run["group"], seed=run["seed"], phase=phase, **snap))
    d = pd.DataFrame(rows).sort_values(["mode", "group", "replicate", "phase"]).reset_index(drop=True)
    d.to_csv(os.path.join(args.from_runs, "results.csv"), index=False)
else:
    d = pd.read_csv(os.path.join(HERE, "results.csv"))

# ---- 1. the reruns reproduce the deposited endpoints
worst = 0.0
for mode, data_file in (("pure", "Data_S6_Pure_Summary.csv"), ("mixed", "Data_S7_Mixed_Summary.csv")):
    deposited = pd.read_csv(os.path.join(REPO, data_file)).set_index(["replicate", "group"])
    for _, row in d[d["mode"] == mode].iterrows():
        for trait in "BLSK":
            ref = deposited.loc[(row.replicate, row.group), f"{row.phase}_{trait}"]
            worst = max(worst, abs(row[f"{trait}_recorded"] - ref) / abs(ref))
        assert int(deposited.loc[(row.replicate, row.group), "seed"]) == int(row.seed)
runs = d.drop_duplicates(["mode", "replicate", "group"])
print(f"Runs: {len(runs)} ({runs.groupby(['mode', 'group']).size().to_dict()})")
print(f"Recorded endpoints of the reruns vs the deposited summary files: largest relative difference {worst:.1e}")

# ---- 2. differences between the two successive generations
u = d[~((d["mode"] == "mixed") & (d.phase == "phase2"))]          # Phase 2 of a control run is the same in both modes; count it once
print(f"\nPopulation-phase combinations compared: {len(u)}")
for trait in "BLS":
    diff = (u[f"{trait}_same"] - u[f"{trait}_recorded"]).abs()
    print(f"  mean {trait}: largest absolute difference {diff.max():.3f}; largest relative difference {100 * (diff / u[f'{trait}_same']).max():.2f}%")
ratio_diff = (u.K_over_limit_same - u.K_over_limit_recorded).abs()
print(f"  mean K / (0.6 x mean B): same generation {u.K_over_limit_same.min():.4f} to {u.K_over_limit_same.max():.4f}; "
      f"recorded {u.K_over_limit_recorded.min():.4f} to {u.K_over_limit_recorded.max():.4f}; largest difference {ratio_diff.max():.4f}")
print(f"  ratio above 1: same generation {int((u.K_over_limit_same > 1 + 1e-12).sum())} of {len(u)}; recorded {int((u.K_over_limit_recorded > 1).sum())} of {len(u)}; "
      f"largest K / 0.6B of any agent {u.max_agent_K_over_limit.max():.4f}")
nf_diff = (u.net_fitness_at_same_means - u.net_fitness_at_recorded_means).abs()
print(f"  net fitness at the means: largest difference between same-generation and recorded means {nf_diff.max():.3f}")
print(f"  K_ceiling_frac as recorded: {u.K_ceiling_frac_recorded.min():.3f} to {u.K_ceiling_frac_recorded.max():.3f} "
      f"(share of agents at the knowledge limit, same generation: mean {u.share_at_knowledge_limit.mean():.3f})")

# ---- 3. by condition
for phase, title in (("phase2", "End of Phase 2 (generation 100,000)"), ("phase3", "End of Phase 3 (generation 200,000)")):
    print(f"\n{title}")
    for mode, group, label in CONDITIONS:
        if phase == "phase2" and mode == "mixed":
            continue          # identical to the Simulation 2 control at the end of Phase 2
        x = d[(d["mode"] == mode) & (d.group == group) & (d.phase == phase)]
        name = label if phase == "phase3" else {"treatment": "care", "control": "control"}[group]
        same_set = bool(((x.net_fitness_at_same_means >= BOUND) == (x.net_fitness_at_recorded_means >= BOUND)).all())
        print(f"  {name} (n = {len(x)})")
        print(f"    mean K / (0.6 x mean B): same generation {x.K_over_limit_same.mean():.4f} (min {x.K_over_limit_same.min():.4f}, max {x.K_over_limit_same.max():.4f}); "
              f"recorded {x.K_over_limit_recorded.mean():.4f} (min {x.K_over_limit_recorded.min():.4f}, max {x.K_over_limit_recorded.max():.4f})")
        print(f"    share of agents at the knowledge limit: mean {x.share_at_knowledge_limit.mean():.3f} (min {x.share_at_knowledge_limit.min():.3f})")
        print(f"    mean survival probability {x.survival_mean.mean():.4f}; share of agents at the survival bound: mean {x.share_at_survival_bound.mean():.3f}")
        print(f"    populations with net fitness at the means >= {BOUND:.2f}: same generation {int((x.net_fitness_at_same_means >= BOUND).sum())} of {len(x)}, "
              f"recorded {int((x.net_fitness_at_recorded_means >= BOUND).sum())} of {len(x)} (the same populations: {same_set})")

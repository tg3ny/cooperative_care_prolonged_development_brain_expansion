#!/usr/bin/env python3
"""Same-generation check of the recorded population means (added in release v1.1.2).

The simulation scripts record population means at the end of a generation, after reproduction. The recorded means
of B, L, and S are therefore those of the newly produced generation, whereas the recorded mean of K is that of the
generation that produced it, because the new generation has not yet learned. This script reruns one replicate of
the ceiling-lift simulation (code/grey_ceiling_simulation.py, which is not modified) and, at the end of Phase 2
and of Phase 3, also takes the means of all four quantities from one and the same generation: the generation that
learned and was selected in the final step of the phase. The wrapper around Population.step draws no random
number, so each run is identical to the deposited one.

Usage, from the repository root:

    python same_generation_check/run_check.py MODE REPLICATE GROUP [--out DIR]

MODE is "pure" (Simulation 2) or "mixed" (Simulation 3); GROUP is "control" or "treatment". One run takes about
1.5 minutes and writes DIR/MODE_REPLICATE_GROUP.json (default DIR: results/same_generation_check). The 60 runs of
the deposited check are listed in runs.txt, their results are in results.csv, and summarize.py prints the summary
reported in the Supporting Information (text S1(h)).
"""
import argparse
import importlib.util
import json
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)

parser = argparse.ArgumentParser(description="Rerun one replicate and record same-generation means at the end of Phases 2 and 3.")
parser.add_argument("mode", choices=["pure", "mixed"], help="pure = Simulation 2; mixed = Simulation 3")
parser.add_argument("replicate", type=int)
parser.add_argument("group", choices=["control", "treatment"])
parser.add_argument("--out", default=os.path.join(REPO, "results", "same_generation_check"))
args = parser.parse_args()

os.makedirs(args.out, exist_ok=True)
out_file = os.path.join(args.out, f"{args.mode}_{args.replicate}_{args.group}.json")
if os.path.exists(out_file):
    sys.exit(0)

spec = importlib.util.spec_from_file_location("gcs", os.path.join(REPO, "code", "grey_ceiling_simulation.py"))
sim = importlib.util.module_from_spec(spec)
sys.modules["gcs"] = sim
spec.loader.exec_module(sim)

summary = pd.read_csv(os.path.join(REPO, "Data_S6_Pure_Summary.csv"))          # the recorded seeds (the same in Simulations 2 and 3)
seed = int(summary[(summary.replicate == args.replicate) & (summary.group == args.group)].seed.iloc[0])
lifts = {"pure": dict(care_lift=100.0, exogenous_lift=0.0), "mixed": dict(care_lift=80.0, exogenous_lift=20.0)}[args.mode]
params = sim.SimulationParameters(T_phase3=200_000, ceiling_ramp=0, **lifts)
SNAPSHOT_AFTER_STEP = {params.T_phase2: "phase2", params.T_phase3: "phase3"}      # the final step of Phase 2 and of Phase 3
snapshots = {}
original_step = sim.Population.step


def step(self):
    # traits of the generation that learns and is selected in this step
    B0, L0, S0 = self.B.copy(), self.L.copy(), self.S.copy()
    care, B_max = self.Sub_care, self.B_max
    recorded = original_step(self)                       # after this call, self.B, self.L, and self.S belong to the next generation
    self._steps_done = getattr(self, "_steps_done", 0) + 1
    if self._steps_done in SNAPSHOT_AFTER_STEP:
        K0, survival = self.K, self.prev_fitness         # knowledge and survival probability of the generation that held B0, L0, S0
        p = self.params

        def net_fitness(B, L, K):
            return (p.lambda_ * K + care * p.social_rate * (L / p.L_max) ** p.social_exponent * p.L_max
                    - p.alpha * B - p.gamma * B ** 2 - 10.0 / (1.0 + np.exp(-p.k_ceiling * (B - B_max))) - p.beta * L)

        snapshots[SNAPSHOT_AFTER_STEP[self._steps_done]] = dict(
            care=care, B_max=float(B_max),
            B_same=float(B0.mean()), L_same=float(L0.mean()), S_same=float(S0.mean()), K_same=float(K0.mean()),
            B_recorded=recorded["B_mean"], L_recorded=recorded["L_mean"], S_recorded=recorded["S_mean"], K_recorded=recorded["K_mean"],
            K_over_limit_same=float(K0.mean() / (0.6 * B0.mean())),
            K_over_limit_recorded=recorded["K_mean"] / (0.6 * recorded["B_mean"]),
            max_agent_K_over_limit=float((K0 / (0.6 * B0)).max()),
            share_at_knowledge_limit=float(np.mean(K0 >= 0.6 * B0 - 1e-9)),
            K_ceiling_frac_recorded=recorded["K_ceiling_frac"],
            survival_mean=float(survival.mean()),
            share_at_survival_bound=float(np.mean(survival >= 0.999)),
            net_fitness_mean_over_agents=float(net_fitness(B0, L0, K0).mean()),
            net_fitness_at_same_means=float(net_fitness(B0.mean(), L0.mean(), K0.mean())),
            net_fitness_at_recorded_means=float(net_fitness(recorded["B_mean"], recorded["L_mean"], recorded["K_mean"])),
        )
    return recorded


sim.Population.step = step
start = time.time()
result = sim.run_replicate(args.replicate, args.group, seed, params)
record = dict(mode=args.mode, replicate=args.replicate, group=args.group, seed=seed, seconds=round(time.time() - start, 1),
              snapshots=snapshots,
              endpoints={k: result[k] for k in ("phase2_B", "phase2_L", "phase2_S", "phase2_K", "phase3_B", "phase3_L", "phase3_S", "phase3_K")})
with open(out_file + ".tmp", "w") as handle:
    json.dump(record, handle)
os.replace(out_file + ".tmp", out_file)
print("saved", out_file)

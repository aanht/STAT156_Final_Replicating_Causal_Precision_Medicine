"""Generate the super-population, sample 1000 cohorts, and estimate CE1-CE3 in each.

Usage (from the repo root):
    python simulations/run_simulation.py               # scenario 2 = Figure 4
    python simulations/run_simulation.py --scenario 1  # scenario 1 = Figure S1

Writes to simulations/output/:
    super_population_scenario{S}.csv   10,000 simulated patients
    true_effects_scenario{S}.csv       CE1-CE3 in the eligible super-population
    cohort_estimates_scenario{S}.csv   one row per cohort, one column per CE x method
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from estimators import estimate_cohort, true_effects
from simulate_data import simulate_super_population

OUTPUT_DIR = Path(__file__).resolve().parent / "output"


def run(scenario=2, n_patients=10_000, n_cohorts=1000, cohort_size=200, seed=1):
    super_pop = simulate_super_population(n=n_patients, scenario=scenario, seed=seed)
    truth = true_effects(super_pop)

    # Sample cohorts without replacement, then keep only PM-eligible patients
    rng = np.random.default_rng(seed)
    rows = []
    for i in range(n_cohorts):
        cohort = super_pop.iloc[rng.choice(n_patients, cohort_size, replace=False)]
        eligible = cohort[cohort["K_PM"] != "None"]
        rows.append({"Cohort": i + 1, "N_eligible": len(eligible), **estimate_cohort(eligible)})
    estimates = pd.DataFrame(rows)

    OUTPUT_DIR.mkdir(exist_ok=True)
    super_pop.to_csv(OUTPUT_DIR / f"super_population_scenario{scenario}.csv", index=False)
    pd.DataFrame([truth]).to_csv(OUTPUT_DIR / f"true_effects_scenario{scenario}.csv", index=False)
    estimates.to_csv(OUTPUT_DIR / f"cohort_estimates_scenario{scenario}.csv", index=False)
    return super_pop, truth, estimates


def summarize(truth, estimates):
    print("True effects in the eligible super-population:")
    for ce, value in truth.items():
        print(f"  {ce}: {value:7.2f}")
    print(f"\nMean eligible patients per cohort: {estimates['N_eligible'].mean():.1f}")
    print("\nMean absolute error vs. cohort true effect:")
    print(f"  {'':4} " + " ".join(f"{m:>7}" for m in ("TMLE", "Std", "IPW", "Naive")))
    for ce in ("CE1", "CE2", "CE3"):
        maes = [np.mean(np.abs(estimates[f"{ce}_{m}"] - estimates[f"{ce}_True"]))
                for m in ("TMLE", "Std", "IPW", "Naive")]
        print(f"  {ce}: " + " ".join(f"{v:7.2f}" for v in maes))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--scenario", type=int, choices=(1, 2), default=2)
    parser.add_argument("--n-cohorts", type=int, default=1000)
    parser.add_argument("--cohort-size", type=int, default=200)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    _, truth, estimates = run(args.scenario, n_cohorts=args.n_cohorts,
                              cohort_size=args.cohort_size, seed=args.seed)
    summarize(truth, estimates)

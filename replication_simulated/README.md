# Simulation study (Section 4, Figure 4)

Python replication of the simulation in Béal & Latouche (2020). Each step follows the authors' R notebook
[`Analysis_Sim.Rmd`](https://github.com/JonasBeal/Causal_Precision_Medicine) (MIT license), model for model.

## Run

From the repo root, with the project venv:

```
python simulations/run_simulation.py      # simulate + estimate (~15 s)
python simulations/plot_figure4.py        # -> simulations/figures/figure4_replication.png
```

Add `--scenario 1` to both commands to get Supplementary Figure S1 (observed drugs assigned with equal probability).

## Files

| File | What it does |
|---|---|
| `simulate_data.py` | Builds the 10,000-patient super-population (Table 1 coefficients, latent aggressiveness, P(K = k⁰, k¹₁, k¹₂) = ¼, ½, ¼). |
| `estimators.py` | Computes the True, Naive, standardization, IPW and TMLE estimates of CE1–CE3 for one cohort. |
| `run_simulation.py` | Draws 1,000 cohorts of 200 patients, keeps the PM-eligible ones (~127 per cohort), and estimates CE1–CE3 in each. |
| `plot_figure4.py` | Draws Panel A (the super-population) and Panels B–D (estimates, deviations, MAE). |
| `output/` | Super-population, true effects, and per-cohort estimates as CSV. |
| `figures/` | Replicated figures. |

## Results vs. the paper (MAE, scenario 2)

| | TMLE | Std | IPW | Naive |
|---|---|---|---|---|
| CE1 paper / ours | 2.07 / 2.16 | 2.15 / 2.12 | 2.52 / 3.02 | 2.77 / 3.24 |
| CE2 paper / ours | 0.86 / 0.93 | 0.94 / 1.02 | 2.36 / 2.41 | 2.31 / 2.55 |
| CE3 paper / ours | 1.10 / 1.09 | 0.93 / 0.95 | 2.40 / 2.29 | 2.45 / 2.73 |

True super-population effects: CE1 = −39.2, CE2 = −7.0, CE3 = −9.6 (paper: about −40, −7.5, −10).
Numbers differ slightly because Python's random number generator draws different patients than R's `lava`.
The conclusions are the same: Std and TMLE are centered on the truth, while Naive and IPW overstate the benefit of the algorithm.

## Notes on the method

- **Why the naive estimate is biased.** The physician's drug K does not depend on C, but the PM arm (K = r(C)) over-represents C1-mutated patients, because k¹₁ is given half the time. These patients respond best, so comparing raw means overstates the benefit of the algorithm.
- **TMLE ≈ Std here.** On eligible patients the outcome model `Y ~ K*(C_1 + C_2)` is saturated (3 mutation profiles × 3 drugs). The fitted fluctuation coefficients ε are therefore 0 to machine precision. TMLE differs from Std only because the authors' code averages over a different set of rows: the arms being compared rather than all eligible patients.
- **Faithful quirk.** For CE1, the original code's clever covariate for the control arm is `1/(1 - gA)`, which is 1/P(A=1|C) on A = 0 rows. We kept it so our results match the authors'. Because ε = 0, it has no effect on these results.

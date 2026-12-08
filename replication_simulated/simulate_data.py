"""Simulated super-population from Section 4 of Beal & Latouche (2020).

Python port of the `lava` model in the authors' Analysis_Sim.Rmd
(https://github.com/JonasBeal/Causal_Precision_Medicine, MIT license).

Data-generating process (Table 1 of the paper):
    Aggressiveness ~ N(0, 1)                      latent tumour aggressiveness
    C_1, C_2       ~ Bernoulli(0.4), independent  mutation status of two genes
    K              ~ Categorical(k_0, k_1, k_2)   physician's drug, independent of C
    A              = 1{K != k_0}                  treated with a targeted drug

    Y_0 = Y(0, k^0)   =   0 + 10*Aggr           + 15*C_2 + e_0
    Y_1 = Y(1, k^1_1) = -25 + 10*Aggr - 15*C_1  + 10*C_2 + e_1
    Y_2 = Y(1, k^1_2) =   0 + 10*Aggr           - 20*C_2 + e_2
    e_i ~ N(0, 25), independent

PM algorithm r(C): C_1 mutated -> k_1, else C_2 mutated -> k_2, else not eligible.

Scenario 2 (main text, Figure 4): P(K = k_0, k_1, k_2) = (1/4, 1/2, 1/4).
Scenario 1 (Supplementary Figure S1): equal probabilities 1/3 each.
"""

import numpy as np
import pandas as pd

TREATMENT_PROBS = {
    1: {"k_0": 1 / 3, "k_1": 1 / 3, "k_2": 1 / 3},
    2: {"k_0": 1 / 4, "k_1": 1 / 2, "k_2": 1 / 4},
}

RESIDUAL_SD = 5.0  # sqrt(25), the residual variance set with covariance(m, ~Y_0 + Y_1 + Y_2) <- 25


def simulate_super_population(n=10_000, scenario=2, seed=1):
    """Return one row per simulated patient, with all counterfactual outcomes."""
    rng = np.random.default_rng(seed)

    aggressiveness = rng.normal(0.0, 1.0, n)
    c1 = rng.binomial(1, 0.4, n)
    c2 = rng.binomial(1, 0.4, n)

    probs = TREATMENT_PROBS[scenario]
    K = rng.choice(list(probs), size=n, p=list(probs.values()))
    A = (K != "k_0").astype(int)

    y0 = 0 + 10 * aggressiveness + 15 * c2 + rng.normal(0, RESIDUAL_SD, n)
    y1 = -25 + 10 * aggressiveness - 15 * c1 + 10 * c2 + rng.normal(0, RESIDUAL_SD, n)
    y2 = 0 + 10 * aggressiveness - 20 * c2 + rng.normal(0, RESIDUAL_SD, n)

    K_PM = np.where(c1 == 1, "k_1", np.where(c2 == 1, "k_2", "None"))

    return pd.DataFrame({
        "PATIENT_ID": np.arange(1, n + 1),
        "C_1": c1,
        "C_2": c2,
        "K": K,
        "A": A,
        "K_PM": K_PM,
        # PM = 1: the drug actually received matches the algorithm's recommendation
        "PM": (K_PM == K).astype(int),
        "Y_0": y0,
        "Y_1": y1,
        "Y_2": y2,
        # Observed outcome under the physician's drug K
        "Y": np.select([K == "k_1", K == "k_2"], [y1, y2], default=y0),
        # Counterfactual outcome under the algorithm's drug r(C); NaN if not eligible
        "Y_PM": np.select([K_PM == "k_1", K_PM == "k_2"], [y1, y2], default=np.nan),
        # Expected outcome under a uniformly random targeted drug (CE3 control arm)
        "Y_Random": (y1 + y2) / 2,
    })


if __name__ == "__main__":
    df = simulate_super_population()
    print(df.head())
    print(df[["C_1", "C_2", "A", "PM"]].mean())

"""Causal estimators of CE1, CE2 and CE3 for one cohort of PM-eligible patients.

Mirrors `random_cohorts()` in the authors' Analysis_Sim.Rmd, model for model:
    True   uses the counterfactual outcomes (only possible with simulated data)
    Naive  difference in observed mean outcomes between arms
    Std    standardization / g-formula with linear outcome models
    IPW    stabilized inverse probability weighting
    TMLE   targeted maximum likelihood with the same outcome and treatment models

The R models are reproduced with numpy:
    glm(Y ~ K*(C_1 + C_2))            -> OLS on design_K_by_C
    glm(Y ~ A*(C_1 + C_2))            -> OLS on design_A_by_C
    glm(A ~ C_1 + C_2, binomial)      -> logistic regression (IRLS)
    nnet::multinom(K ~ C_1 + C_2)     -> multinomial logistic regression (Newton)
"""

import numpy as np

TREATED_VERSIONS = ("k_1", "k_2")
ALL_VERSIONS = ("k_0", "k_1", "k_2")
METHODS = ("True", "Naive", "Std", "IPW", "TMLE")


# --------------------------------------------------------------------------- #
# Design matrices (R formula equivalents)
# --------------------------------------------------------------------------- #
def design_C(C1, C2):
    """~ C_1 + C_2"""
    return np.column_stack([np.ones_like(C1), C1, C2])


def design_K_by_C(K, C1, C2):
    """~ K*(C_1 + C_2), with k_0 as the reference level."""
    k1 = (K == "k_1").astype(float)
    k2 = (K == "k_2").astype(float)
    return np.column_stack([np.ones_like(C1), k1, k2, C1, C2, k1 * C1, k2 * C1, k1 * C2, k2 * C2])


def design_A_by_C(A, C1, C2):
    """~ A*(C_1 + C_2)"""
    return np.column_stack([np.ones_like(C1), A, C1, C2, A * C1, A * C2])


# --------------------------------------------------------------------------- #
# Model fitting
# --------------------------------------------------------------------------- #
def ols(X, y):
    """Gaussian GLM with identity link = least squares."""
    return np.linalg.lstsq(X, y, rcond=None)[0]


def logistic_probs(X, y, max_iter=50, tol=1e-10):
    """Fitted P(y = 1 | X) from a logistic regression fit by Newton/IRLS."""
    beta = np.zeros(X.shape[1])
    for _ in range(max_iter):
        p = 1 / (1 + np.exp(-(X @ beta)))
        hessian = X.T @ (X * (p * (1 - p))[:, None])
        step = np.linalg.lstsq(hessian, X.T @ (y - p), rcond=None)[0]
        beta += step
        if np.max(np.abs(step)) < tol:
            break
    return 1 / (1 + np.exp(-(X @ beta)))


def multinomial_probs(X, labels, classes, max_iter=100, tol=1e-10):
    """Fitted class probabilities (n x J) from a multinomial logit, first class as reference."""
    n, p = X.shape
    J = len(classes)
    Y = (labels[:, None] == np.asarray(classes)[None, :]).astype(float)
    B = np.zeros((p, J - 1))

    def probs(B):
        eta = np.column_stack([np.zeros(n), X @ B])
        eta -= eta.max(axis=1, keepdims=True)
        expo = np.exp(eta)
        return expo / expo.sum(axis=1, keepdims=True)

    for _ in range(max_iter):
        P = probs(B)
        grad = (X.T @ (Y[:, 1:] - P[:, 1:])).T.reshape(-1)  # class-major blocks
        hessian = np.zeros(((J - 1) * p, (J - 1) * p))
        for j in range(J - 1):
            for l in range(J - 1):
                w = P[:, j + 1] * ((j == l) - P[:, l + 1])
                hessian[j * p:(j + 1) * p, l * p:(l + 1) * p] = X.T @ (X * w[:, None])
        step = np.linalg.lstsq(hessian, grad, rcond=None)[0].reshape(J - 1, p).T
        B += step
        if np.max(np.abs(step)) < tol:
            break
    return probs(B)


def pick_by_version(versions, values_by_version):
    """Row-wise lookup: values_by_version[versions[i]][i]."""
    out = np.full(len(versions), np.nan)
    for k, values in values_by_version.items():
        out[versions == k] = values[versions == k]
    return out


# --------------------------------------------------------------------------- #
# Causal effects for one cohort
# --------------------------------------------------------------------------- #
def estimate_cohort(df):
    """Estimate CE1, CE2, CE3 with every method on a cohort of PM-eligible patients."""
    n = len(df)
    C1 = df["C_1"].to_numpy(float)
    C2 = df["C_2"].to_numpy(float)
    K = df["K"].to_numpy()
    A = df["A"].to_numpy(float)
    K_PM = df["K_PM"].to_numpy()
    PM = df["PM"].to_numpy(float)
    Y = df["Y"].to_numpy(float)
    out = {}

    # ---- True effects: counterfactual outcomes for every patient ----------
    out["CE1_True"] = np.mean(df["Y_PM"] - df["Y_0"])
    out["CE2_True"] = np.mean((df["Y_PM"] - df["Y"])[A == 1])
    out["CE3_True"] = np.mean(df["Y_PM"] - df["Y_Random"])

    # ---- Naive: compare observed outcomes between arms --------------------
    y_pm_arm = Y[PM == 1].mean()
    out["CE1_Naive"] = y_pm_arm - Y[A == 0].mean()
    out["CE2_Naive"] = y_pm_arm - Y[A == 1].mean()
    out["CE3_Naive"] = y_pm_arm - np.mean([Y[K == k].mean() for k in TREATED_VERSIONS if np.any(K == k)])

    # ---- Standardization (g-formula) ---------------------------------------
    # Outcome model by drug version: E[Y | K, C]
    beta_K = ols(design_K_by_C(K, C1, C2), Y)
    predict_K = lambda versions: design_K_by_C(versions, C1, C2) @ beta_K
    Q_KPM = predict_K(K_PM)                     # everyone gets r(C)
    Q_K = predict_K(K)                          # fitted values at observed K
    Q_k = {k: predict_K(np.full(n, k)) for k in TREATED_VERSIONS}
    Q_rand = np.mean([Q_k[k] for k in TREATED_VERSIONS], axis=0)

    # Outcome model by arm: E[Y | A, C]
    beta_A = ols(design_A_by_C(A, C1, C2), Y)
    Q_A0 = design_A_by_C(np.zeros(n), C1, C2) @ beta_A
    Q_A1 = design_A_by_C(np.ones(n), C1, C2) @ beta_A

    out["CE1_Std"] = Q_KPM.mean() - Q_A0.mean()
    out["CE2_Std"] = Q_KPM.mean() - Q_A1.mean()
    out["CE3_Std"] = Q_KPM.mean() - Q_rand.mean()

    # ---- IPW with stabilized weights ---------------------------------------
    X_C = design_C(C1, C2)
    p_A = logistic_probs(X_C, A)                # P(A = 1 | C)
    p_A_marginal = A.mean()
    SW_A = np.where(A == 1, p_A_marginal / p_A, (1 - p_A_marginal) / (1 - p_A))

    p_K = multinomial_probs(X_C, K, ALL_VERSIONS)   # P(K = k | C)
    p_K_marginal = np.array([np.mean(K == k) for k in ALL_VERSIONS])
    g_K = {k: p_K[:, j] for j, k in enumerate(ALL_VERSIONS)}
    SW_K = {k: p_K_marginal[j] / p_K[:, j] for j, k in enumerate(ALL_VERSIONS)}

    weighted_mean = lambda mask, w: np.sum(mask * w * Y) / np.sum(mask * w)
    SW_PM = pick_by_version(K_PM, SW_K)
    y_pm_ipw = weighted_mean(PM, SW_PM)
    y_rand_ipw = np.mean([weighted_mean(K == k, SW_K[k]) for k in TREATED_VERSIONS])

    out["CE1_IPW"] = y_pm_ipw - weighted_mean(1 - A, SW_A)
    out["CE2_IPW"] = y_pm_ipw - weighted_mean(A, SW_A)
    out["CE3_IPW"] = y_pm_ipw - y_rand_ipw

    # ---- TMLE: fluctuate the outcome model with clever covariates ----------
    g_A = np.where(A == 1, p_A, 1 - p_A)        # P(observed arm | C)
    g_KPM = pick_by_version(K_PM, g_K)          # P(K = r(C) | C)

    def fluctuate(rows, H0, H1):
        """Fit Y ~ -1 + H0 + H1 + offset(Q0_K) and return (eps_0, eps_1)."""
        return ols(np.column_stack([H0, H1]), Y[rows] - Q_K[rows])

    # CE1: PM arm (PM == 1) vs control arm (A == 0)
    rows = np.flatnonzero((A == 0) | (PM == 1))
    in_pm = PM[rows] == 1
    H1 = np.where(in_pm, 1 / g_KPM[rows], 0.0)
    # Original code uses 1/(1 - gA) here, which equals 1/P(A=1|C) on A == 0 rows.
    # Kept for fidelity; the fitted eps is ~0 in this simulation, so it has no effect.
    H0 = np.where(~in_pm, 1 / (1 - g_A[rows]), 0.0)
    eps0, eps1 = fluctuate(rows, H0, H1)
    out["CE1_TMLE"] = np.mean((Q_KPM[rows] + eps1 * H1) - (Q_A0[rows] + eps0 * H0))

    # CE2 and CE3: stack the PM arm (flag 1) on top of the treated arm (flag 0)
    rows = np.concatenate([np.flatnonzero(PM == 1), np.flatnonzero(A == 1)])
    is_pm_copy = np.concatenate([np.ones(int(PM.sum()), bool), np.zeros(int(A.sum()), bool)])
    H1 = np.where(is_pm_copy, 1 / g_KPM[rows], 0.0)

    H0 = np.where(~is_pm_copy, 1 / g_A[rows], 0.0)
    eps0, eps1 = fluctuate(rows, H0, H1)
    out["CE2_TMLE"] = np.mean((Q_KPM[rows] + eps1 * H1) - (Q_A1[rows] + eps0 * H0))

    ce3_by_version = []
    for k in TREATED_VERSIONS:
        H0_k = np.where(K[rows] == k, 1 / g_K[k][rows], 0.0)
        eps0, eps1 = fluctuate(rows, H0_k, H1)
        ce3_by_version.append(np.mean((Q_KPM[rows] + eps1 * H1) - (Q_k[k][rows] + eps0 * H0_k)))
    out["CE3_TMLE"] = np.mean(ce3_by_version)

    return out


def true_effects(super_population):
    """True CE1, CE2, CE3 in the whole eligible super-population (dashed lines in Figure 4)."""
    eligible = super_population[super_population["K_PM"] != "None"]
    treated = eligible[eligible["A"] == 1]
    return {
        "CE1": np.mean(eligible["Y_PM"] - eligible["Y_0"]),
        "CE2": np.mean(treated["Y_PM"] - treated["Y"]),
        "CE3": np.mean(eligible["Y_PM"] - eligible["Y_Random"]),
    }

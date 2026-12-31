#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Allometry Analysis V4.2
=======================
Incremental upgrade of V4 (same estimands, same gates).
New in V4.2: manuscript-ready descriptive tables (Table1_Means,
Table2_Theta_I, Table3_Theta_II) generated from the same dataframe as all
inference - no regression coefficients, purely descriptive.

New in this repository build: the manuscript Theta-dynamics figure
(make_theta_dynamics_figure), reproducing Fig. 2 from the same dataframe
and the same window-wise individual OLS fits.

New in V4.1:

  1. CR2 (Bell-McCaffrey) cluster-robust SE as sensitivity for all primary
     fits, next to CR1.
  2. Leave-one-class-out (LOCO) stability check for all 20 primary fits.
  3. Residual diagnostics for all 20 primary fits (Shapiro-Wilk,
     Breusch-Pagan, studentized residuals, leverage) -> Diagnostics sheet.
  4. Formal inter-species test: difference of stage contrasts between
     species, log(trait) ~ logBL * Stage * Species (28 clusters, CR1-t).
  5. Primary fits gain a %-effect column (% change of trait across the
     observed BL window under the fitted power law).
  6. TOST classification is explicit that the "different" class uses the
     unadjusted 95% estimation CI; an FDR-based flag is reported alongside.

Everything else (alignment gate, PROVISIONAL marking, wild-cluster
bootstrap-t contrasts, M0/M1/M2 AICc, reproducibility metadata) is unchanged
from V4. Runtime is unchanged (~1-2 min with default --n-boot 1999).

Example
-------
python Script_2_Allometry_Analysis_V4_2.py \
  --input "Raw data_Allometry.xlsx" --outdir results_v4_2 \
  --alignment unverified --n-boot 1999 --seed 42

The equivalence margins 0.10 / 0.05 remain sensitivity settings, not
biologically validated thresholds (unchanged from V4).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
import scipy
import statsmodels
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.diagnostic import het_breuschpagan
from statsmodels.stats.multitest import multipletests

PARAM_ROWS = {
    "BL": (2, 22), "Ed": (23, 43), "Pod": (44, 64),
    "P1l": (65, 85), "Bd": (86, 106), "Cpd": (107, 127),
}
BLOCKS = {
    "Roach_I": {"cols": list(range(1, 6)), "ages": list("abcde"),
                "species": "Roach", "stage": "I"},
    "Roach_II": {"cols": list(range(7, 16)),
                 "ages": [str(i) for i in range(1, 10)],
                 "species": "Roach", "stage": "II"},
    "Perch_I": {"cols": list(range(17, 23)), "ages": list("abcdef"),
                "species": "Perch", "stage": "I"},
    "Perch_II": {"cols": list(range(24, 32)),
                 "ages": [str(i) for i in range(1, 9)],
                 "species": "Perch", "stage": "II"},
}
TRAITS = ["Ed", "Pod", "P1l", "Bd", "Cpd"]
GROUPS = list(BLOCKS)
SPECIES = ["Roach", "Perch"]
STAGE_COLORS = {"I": "#B44B43", "II": "#356A8A"}
TRAIT_COLORS = {"Ed": "#2E5E8C", "Pod": "#C87D3B", "P1l": "#5B8C5A",
                "Bd": "#A64B42", "Cpd": "#6B6B9E"}


# ---------------------------------------------------------------------------
# Cell-ready configuration (Colab): edit here if needed
# ---------------------------------------------------------------------------
class _Args:
    input = Path("Raw data_Allometry.xlsx")
    outdir = Path("Allometry_V4_2_results")
    alignment = "unverified"   # "confirmed" after protocol verification
    eps = 0.10
    eps_sens = 0.05
    alpha = 0.05
    n_boot = 1999
    seed = 42


def parse_args() -> _Args:
    print("Cell mode: hardcoded settings (input=%s, outdir=%s, alignment=%s, "
          "eps=%.2f/%.2f, n_boot=%d, seed=%d)"
          % (_Args.input, _Args.outdir, _Args.alignment, _Args.eps,
             _Args.eps_sens, _Args.n_boot, _Args.seed))
    return _Args()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def validate_args(a: argparse.Namespace) -> None:
    if not a.input.is_file():
        raise FileNotFoundError(f"Input file not found: {a.input}")
    if not (0 < a.alpha < 0.5):
        raise ValueError("--alpha must be between 0 and 0.5")
    if not (0 < a.eps_sens <= a.eps < 1):
        raise ValueError("Require 0 < eps-sens <= eps < 1")
    if a.n_boot < 99:
        raise ValueError("--n-boot must be at least 99; 1999 or more is recommended")


def load_long(path: Path) -> pd.DataFrame:
    raw = pd.read_excel(path, sheet_name="Sheet 1", header=None)
    if raw.shape[0] < 127 or raw.shape[1] < 32:
        raise ValueError(f"Unexpected raw shape {raw.shape}; expected at least 127 x 32")
    rows = []
    for group, info in BLOCKS.items():
        for age_index, age in enumerate(info["ages"]):
            col = info["cols"][age_index]
            for i in range(20):
                rec = {
                    "Fish_ID": f"{group}_{age}_{i + 1:02d}",
                    "Group": group, "Species": info["species"],
                    "Stage": info["stage"], "Age": age,
                    "Cluster_ID": f"{group}_{age}",
                    "Source_Column_Index_1based": col + 1,
                    "Within_Class_Row": i + 1,
                }
                for param, (r0, _r1) in PARAM_ROWS.items():
                    rec[param] = pd.to_numeric(raw.iloc[r0 + i, col], errors="coerce")
                    rec[f"Source_Cell_{param}"] = (
                        f"{openpyxl.utils.get_column_letter(col + 1)}{r0 + i + 1}"
                    )
                rows.append(rec)
    df = pd.DataFrame(rows)
    expected_n = sum(len(v["ages"]) * 20 for v in BLOCKS.values())
    if len(df) != expected_n or df["Fish_ID"].nunique() != expected_n:
        raise ValueError("Fish_ID construction or parsed row count failed")
    numeric = ["BL"] + TRAITS
    if df[numeric].isna().any().any():
        bad = df.loc[df[numeric].isna().any(axis=1), "Fish_ID"].tolist()
        raise ValueError(f"Missing/non-numeric measurements for: {bad[:10]}")
    if not np.isfinite(df[numeric].to_numpy(dtype=float)).all():
        raise ValueError("Non-finite measurements detected")
    if (df[numeric] <= 0).any().any():
        raise ValueError("Log-log analysis requires strictly positive measurements")
    expected_counts = {g: 20 * len(v["ages"]) for g, v in BLOCKS.items()}
    if df.groupby("Group").size().to_dict() != expected_counts:
        raise ValueError("Unexpected group counts")
    if not (df.groupby("Cluster_ID").size() == 20).all():
        raise ValueError("Every age class must contain exactly 20 fish")
    df["logBL"] = np.log(df["BL"])
    for trait in TRAITS:
        df[f"log_{trait}"] = np.log(df[trait])
    return df


def class_summary(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        for age in BLOCKS[group]["ages"]:
            s = df[(df["Group"] == group) & (df["Age"] == age)]
            rec = {"Group": group, "Species": s["Species"].iloc[0],
                   "Stage": s["Stage"].iloc[0], "Age": age, "n": len(s)}
            for param in ["BL"] + TRAITS:
                rec[f"{param}_mean"] = s[param].mean()
                rec[f"{param}_SD"] = s[param].std(ddof=1)
                rec[f"{param}_min"] = s[param].min()
                rec[f"{param}_max"] = s[param].max()
            rec["mean_logBL"] = s["logBL"].mean()
            rows.append(rec)
    return pd.DataFrame(rows)


def sampling_windows(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group]
        rows.append({
            "Species": s["Species"].iloc[0], "Group": group,
            "Stage": s["Stage"].iloc[0], "n_fish": len(s),
            "n_classes": s["Age"].nunique(), "BL_min_cm": s["BL"].min(),
            "BL_max_cm": s["BL"].max(),
            "Interpretation": "predefined observed sampling window",
        })
    for species in SPECIES:
        s1 = df[df["Group"] == f"{species}_I"]
        s2 = df[df["Group"] == f"{species}_II"]
        rows.append({
            "Species": species, "Group": f"{species}_gap", "Stage": "I-II",
            "n_fish": 0, "n_classes": 0,
            "BL_min_cm": s1["BL"].max(), "BL_max_cm": s2["BL"].min(),
            "Interpretation": ("unobserved sampling gap; NOT a breakpoint CI, "
                               "transition zone, or biological guarantee"),
        })
    return pd.DataFrame(rows)


def alignment_audit(df: pd.DataFrame, status: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    detail = []
    for group in GROUPS:
        for age in BLOCKS[group]["ages"]:
            s = df[(df["Group"] == group) & (df["Age"] == age)]
            for trait in TRAITS:
                r = np.corrcoef(s["logBL"], s[f"log_{trait}"])[0, 1]
                detail.append({"Group": group, "Age": age, "Trait": trait,
                               "n": len(s), "within_class_r_log": r})
    detail_df = pd.DataFrame(detail)
    summary = (detail_df.groupby(["Group", "Trait"], as_index=False)
               .agg(mean_within_r=("within_class_r_log", "mean"),
                    min_within_r=("within_class_r_log", "min"),
                    max_within_r=("within_class_r_log", "max")))
    summary["correlation_diagnostic"] = pd.cut(
        summary["mean_within_r"], [-np.inf, 0.5, 0.7, np.inf],
        labels=["LOW_inspect_protocol", "CHECK_scatter_or_alignment", "higher_correlation"])
    summary["alignment_status"] = status
    summary["interpretation"] = (
        "Correlation cannot prove/disprove alignment; original protocols are decisive. "
        "All individual paired estimates are provisional when status=unverified."
    )
    return detail_df, summary


# ---------------------------------------------------------------------------
# Clustered inference: CR1 (primary) and CR2 (sensitivity, Bell-McCaffrey)
# ---------------------------------------------------------------------------
def cr1_fit(y: np.ndarray, X: np.ndarray, clusters: np.ndarray) -> dict:
    """OLS with CR1 cluster-robust covariance and G-1 reference df."""
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    clusters = np.asarray(clusters)
    n, p = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    beta = XtX_inv @ X.T @ y
    resid = y - X @ beta
    unique, cluster_idx = np.unique(clusters, return_inverse=True)
    G = len(unique)
    if G <= p:
        raise ValueError(f"Too few clusters ({G}) for {p} fitted coefficients")
    scores = np.zeros((G, p))
    for g in range(G):
        scores[g] = X[cluster_idx == g].T @ resid[cluster_idx == g]
    correction = (G / (G - 1)) * ((n - 1) / (n - p))
    cov = correction * XtX_inv @ (scores.T @ scores) @ XtX_inv
    cov = (cov + cov.T) / 2
    return {"beta": beta, "resid": resid, "cov": cov, "n": n, "p": p,
            "G": G, "df": G - 1, "cluster_idx": cluster_idx,
            "XtX_inv": XtX_inv, "rss": float(resid @ resid)}


def cr2_cov(fit: dict, X: np.ndarray, clusters: np.ndarray) -> np.ndarray:
    """CR2 covariance (Bell & McCaffrey 2002): A_g = (I - H_gg)^(-1/2)."""
    X = np.asarray(X, float)
    clusters = np.asarray(clusters)
    n, p = X.shape
    MXX = fit["XtX_inv"]
    e = fit["resid"]
    unique, cidx = np.unique(clusters, return_inverse=True)
    H = X @ MXX @ X.T
    meat = np.zeros((p, p))
    for g in range(len(unique)):
        idx = np.where(cidx == g)[0]
        Hgg = H[np.ix_(idx, idx)]
        eigval, eigvec = np.linalg.eigh(np.eye(len(idx)) - Hgg)
        eigval = np.clip(eigval, 1e-10, None)
        A = eigvec @ np.diag(1.0 / np.sqrt(eigval)) @ eigvec.T
        u = X[idx].T @ (A @ e[idx])
        meat += np.outer(u, u)
    cov = MXX @ meat @ MXX
    return (cov + cov.T) / 2


def coefficient_result(fit: dict, index: int, null: float, alpha: float,
                       cov: np.ndarray | None = None) -> dict:
    b = float(fit["beta"][index])
    cov = fit["cov"] if cov is None else cov
    se = float(np.sqrt(max(cov[index, index], 0)))
    if se <= 0:
        raise ValueError("Non-positive cluster-robust standard error")
    df = fit["df"]
    t_stat = (b - null) / se
    ci95_half = stats.t.ppf(1 - alpha / 2, df) * se
    ci90_half = stats.t.ppf(1 - alpha, df) * se
    return {
        "estimate": b, "SE_CR": se, "df": df, "t_vs_null": t_stat,
        "p_vs_null": 2 * stats.t.sf(abs(t_stat), df),
        "CI95_low": b - ci95_half, "CI95_high": b + ci95_half,
        "CI90_low": b - ci90_half, "CI90_high": b + ci90_half,
    }


# ---------------------------------------------------------------------------
# Primary individual fits (CR1 primary, CR2 sensitivity) + diagnostics + LOCO
# ---------------------------------------------------------------------------
def primary_fits(df: pd.DataFrame, alpha: float, alignment: str) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group]
        X = np.column_stack([np.ones(len(s)), s["logBL"].to_numpy()])
        bl_min, bl_max = float(s["BL"].min()), float(s["BL"].max())
        for trait in TRAITS:
            fit = cr1_fit(s[f"log_{trait}"].to_numpy(), X, s["Cluster_ID"])
            cov2 = cr2_cov(fit, X, s["Cluster_ID"].to_numpy())
            r1 = coefficient_result(fit, 1, null=1.0, alpha=alpha)
            r2 = coefficient_result(fit, 1, null=1.0, alpha=alpha, cov=cov2)
            b = r1["estimate"]
            pct_effect = 100.0 * ((bl_max / bl_min) ** (b - 1.0) - 1.0)
            rows.append({
                "Species": s["Species"].iloc[0], "Group": group,
                "Stage": s["Stage"].iloc[0], "Trait": trait,
                "n_fish": len(s), "n_clusters": fit["G"], "df_t": fit["df"],
                "Estimand": "pooled individual size-associated slope within predefined stage",
                "b": round(b, 4),
                "SE_CR1": round(r1["SE_CR"], 4),
                "CI95_low_CR1": round(r1["CI95_low"], 4),
                "CI95_high_CR1": round(r1["CI95_high"], 4),
                "SE_CR2": round(r2["SE_CR"], 4),
                "CI95_low_CR2": round(r2["CI95_low"], 4),
                "CI95_high_CR2": round(r2["CI95_high"], 4),
                "CI90_low_TOST": round(r1["CI90_low"], 4),
                "CI90_high_TOST": round(r1["CI90_high"], 4),
                "pct_change_trait_over_window": round(pct_effect, 1),
                "p_vs_b1": r1["p_vs_null"], "p_vs_b1_FDR": np.nan,
                "R2_descriptive": 1 - fit["rss"] /
                    float(np.sum((s[f"log_{trait}"] - s[f"log_{trait}"].mean()) ** 2)),
                "alignment_status": alignment,
                "validity": "PROVISIONAL" if alignment == "unverified" else "alignment_confirmed",
            })
    out = pd.DataFrame(rows)
    # Family: 2 stages x 5 traits within each species (10 tests).
    for species in SPECIES:
        idx = out["Species"] == species
        out.loc[idx, "p_vs_b1_FDR"] = multipletests(
            out.loc[idx, "p_vs_b1"], method="fdr_bh")[1]
    return out


def diagnostics_table(df: pd.DataFrame) -> pd.DataFrame:
    """Residual diagnostics for all 20 primary fits (V4.1 addition)."""
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group]
        x = s["logBL"].to_numpy()
        X = np.column_stack([np.ones(len(s)), x])
        MXX = np.linalg.pinv(X.T @ X)
        H = X @ MXX @ X.T
        h = np.diag(H)
        for trait in TRAITS:
            y = s[f"log_{trait}"].to_numpy()
            beta = MXX @ X.T @ y
            e = y - X @ beta
            n = len(y)
            rss = float(e @ e)
            sigma2 = rss / (n - 2)
            stud = e / np.sqrt(sigma2 * np.maximum(1 - h, 1e-12))
            sw_stat, sw_p = stats.shapiro(e)
            bp_stat, bp_p, _f, _fp = het_breuschpagan(e, X)
            rows.append({
                "Group": group, "Stage": s["Stage"].iloc[0], "Trait": trait,
                "n_fish": n, "resid_SD": round(float(np.sqrt(sigma2)), 4),
                "SW_p": round(float(sw_p), 4), "BP_p": round(float(bp_p), 4),
                "max_abs_studentized": round(float(np.abs(stud).max()), 2),
                "max_leverage": round(float(h.max()), 3),
                "leverage_threshold_2p/n": round(4 / n, 3),
                "flag": "CHECK" if (sw_p < 0.01 or bp_p < 0.01 or
                                     np.abs(stud).max() > 4) else "ok",
            })
    return pd.DataFrame(rows)


def loco_table(df: pd.DataFrame) -> pd.DataFrame:
    """Leave-one-class-out: drop each age class, refit slope (V4.1 addition)."""
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group]
        x = s["logBL"].to_numpy()
        clusters = s["Cluster_ID"].to_numpy()
        for trait in TRAITS:
            y = s[f"log_{trait}"].to_numpy()
            b_full = float(np.polyfit(x, y, 1)[0])
            for cls in s["Age"].unique():
                keep = clusters != f"{group}_{cls}"
                b_drop = float(np.polyfit(x[keep], y[keep], 1)[0])
                rows.append({
                    "Group": group, "Stage": s["Stage"].iloc[0], "Trait": trait,
                    "dropped_class": cls, "b_full": round(b_full, 4),
                    "b_without_class": round(b_drop, 4),
                    "delta_b": round(b_drop - b_full, 4),
                })
    out = pd.DataFrame(rows)
    agg = (out.groupby(["Group", "Trait"], as_index=False)
           .agg(max_abs_delta_b=("delta_b", lambda v: float(np.abs(v).max()))))
    cross = (out.assign(crosses_b1=(out["b_without_class"] < 1) != (out["b_full"] < 1))
             .groupby(["Group", "Trait"], as_index=False)["crosses_b1"].sum())
    stab = agg.merge(cross, on=["Group", "Trait"])
    stab["stable"] = (stab["max_abs_delta_b"] < 0.10) & (stab["crosses_b1"] == 0)
    return out.merge(stab, on=["Group", "Trait"])


def between_class_sensitivity(df: pd.DataFrame, alpha: float) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group]
        means = s.groupby("Age", sort=False)[["BL"] + TRAITS].mean()
        means = means.loc[BLOCKS[group]["ages"]]
        x = np.log(means["BL"].to_numpy())
        X = np.column_stack([np.ones(len(x)), x])
        for trait in TRAITS:
            y = np.log(means[trait].to_numpy())
            beta = np.linalg.lstsq(X, y, rcond=None)[0]
            resid = y - X @ beta
            df_resid = len(x) - 2
            mse = float(resid @ resid) / df_resid
            cov = mse * np.linalg.inv(X.T @ X)
            se = float(np.sqrt(cov[1, 1]))
            half = stats.t.ppf(1 - alpha / 2, df_resid) * se
            t_stat = (beta[1] - 1) / se
            rows.append({
                "Species": s["Species"].iloc[0], "Group": group,
                "Stage": s["Stage"].iloc[0], "Trait": trait,
                "n_classes": len(x), "b_between_direct": beta[1],
                "SE_classical": se, "df": df_resid,
                "CI95_low": beta[1] - half, "CI95_high": beta[1] + half,
                "p_vs_b1_descriptive": 2 * stats.t.sf(abs(t_stat), df_resid),
                "definition": "OLS of log(mean trait) on log(mean BL); no trait/BL ratio",
                "role": "sensitivity only; 5-9 class points, not primary inference",
            })
    return pd.DataFrame(rows)


def static_mundlak(df: pd.DataFrame, alpha: float, alignment: str) -> pd.DataFrame:
    rows = []
    for group in GROUPS:
        s = df[df["Group"] == group].copy()
        s["class_mean_logBL"] = s.groupby("Cluster_ID")["logBL"].transform("mean")
        s["within_logBL"] = s["logBL"] - s["class_mean_logBL"]
        X = np.column_stack([np.ones(len(s)), s["within_logBL"],
                             s["class_mean_logBL"]])
        for trait in TRAITS:
            fit = cr1_fit(s[f"log_{trait}"].to_numpy(), X, s["Cluster_ID"])
            within = coefficient_result(fit, 1, null=1.0, alpha=alpha)
            between = coefficient_result(fit, 2, null=1.0, alpha=alpha)
            rows.append({
                "Species": s["Species"].iloc[0], "Group": group,
                "Stage": s["Stage"].iloc[0], "Trait": trait,
                "n_fish": len(s), "n_clusters": fit["G"],
                "b_within_static": within["estimate"], "SE_within_CR1": within["SE_CR"],
                "within_CI95_low": within["CI95_low"],
                "within_CI95_high": within["CI95_high"],
                "b_between_weighted": between["estimate"],
                "SE_between_CR1": between["SE_CR"],
                "between_CI95_low": between["CI95_low"],
                "between_CI95_high": between["CI95_high"],
                "alignment_status": alignment,
                "role": "exploratory" if alignment == "unverified" else "secondary",
                "note": ("Mundlak decomposition does not solve few-cluster inference "
                         "or measurement error in class means"),
            })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Equivalence testing (TOST) for stage II
# ---------------------------------------------------------------------------
def tost_from_fit(row: pd.Series, eps: float) -> dict:
    b, se, df = row["b"], row["SE_CR1"], row["df_t"]
    lower, upper = 1 - eps, 1 + eps
    p_tost = max(stats.t.sf((b - lower) / se, df),
                 stats.t.sf((upper - b) / se, df))
    ci90_inside = row["CI90_low_TOST"] >= lower and row["CI90_high_TOST"] <= upper
    return {"eps": eps, "lower": lower, "upper": upper, "p_TOST": p_tost,
            "CI90_inside": bool(ci90_inside)}


def equivalence_stage2(fits: pd.DataFrame, eps: float, eps_sens: float,
                       alpha: float) -> pd.DataFrame:
    rows = []
    for _, r in fits[fits["Stage"] == "II"].iterrows():
        rec = {"Species": r["Species"], "Group": r["Group"], "Trait": r["Trait"],
               "b": r["b"], "SE_CR1": r["SE_CR1"], "df_t": r["df_t"],
               "CI95_low": r["CI95_low_CR1"], "CI95_high": r["CI95_high_CR1"],
               "CI90_low": r["CI90_low_TOST"], "CI90_high": r["CI90_high_TOST"],
               "alignment_status": r["alignment_status"],
               "p_vs_b1_FDR": r["p_vs_b1_FDR"]}
        for label, margin in [("main", eps), ("sens", eps_sens)]:
            z = tost_from_fit(r, margin)
            rec[f"eps_{label}"] = margin
            rec[f"p_TOST_{label}"] = z["p_TOST"]
            rec[f"CI90_inside_{label}"] = z["CI90_inside"]
        rows.append(rec)
    out = pd.DataFrame(rows)
    for label in ["main", "sens"]:
        out[f"p_TOST_{label}_FDR"] = multipletests(
            out[f"p_TOST_{label}"], method="fdr_bh")[1]
    statuses, diff_unadj_flags, diff_fdr_flags = [], [], []
    for _, r in out.iterrows():
        diff_unadj = bool(r["CI95_high"] < 1 or r["CI95_low"] > 1)
        diff_fdr = bool(r["p_vs_b1_FDR"] < alpha)
        diff_unadj_flags.append(diff_unadj)
        diff_fdr_flags.append(diff_fdr)
        if r["p_TOST_main_FDR"] < alpha and r["CI90_inside_main"]:
            status = f"equivalent_to_b1_within +/-{r['eps_main']:.3g} (FDR-adjusted TOST)"
        elif diff_unadj:
            status = ("different_from_b1 per UNADJUSTED 95% estimation CI; "
                      "equivalence not established (see different_from_b1_after_FDR "
                      "and p_vs_b1_FDR for adjusted testing)")
        else:
            status = "inconclusive; absence of evidence is not isometry"
        statuses.append(status)
    out["different_from_b1_unadj95"] = diff_unadj_flags
    out["different_from_b1_after_FDR"] = diff_fdr_flags
    out["interpretation_main_after_FDR"] = statuses
    out["margin_warning"] = ("Margins are analytical sensitivity settings, not validated "
                             "biological thresholds; justify before confirmatory use")
    return out


# ---------------------------------------------------------------------------
# Predefined-stage slope contrasts: CR1-t + restricted wild-cluster bootstrap-t
# ---------------------------------------------------------------------------
def wild_cluster_slope_contrast(s: pd.DataFrame, trait: str, n_boot: int,
                                seed: int, alpha: float) -> dict:
    """Restricted wild cluster bootstrap-t for H0: bII - bI = 0 (Rademacher weights)."""
    x = s["logBL"].to_numpy()
    stage = (s["Stage"] == "II").astype(float).to_numpy()
    y = s[f"log_{trait}"].to_numpy()
    X = np.column_stack([np.ones(len(s)), x, stage, x * stage])
    X0 = X[:, :3]
    full = cr1_fit(y, X, s["Cluster_ID"])
    obs = coefficient_result(full, 3, null=0.0, alpha=alpha)
    beta0 = np.linalg.lstsq(X0, y, rcond=None)[0]
    fitted0 = X0 @ beta0
    resid0 = y - fitted0
    cluster_idx = full["cluster_idx"]
    G = full["G"]
    n, p = full["n"], full["p"]
    correction = (G / (G - 1)) * ((n - 1) / (n - p))
    h = X @ full["XtX_inv"][:, 3]
    rng = np.random.default_rng(seed)
    t_boot = np.empty(n_boot)
    batch = 250
    done = 0
    while done < n_boot:
        b = min(batch, n_boot - done)
        weights = rng.choice(np.array([-1.0, 1.0]), size=(b, G))
        w = weights[:, cluster_idx]
        y_star = fitted0[None, :] + resid0[None, :] * w
        beta_star = (y_star @ X) @ full["XtX_inv"]
        e_star = y_star - beta_star @ X.T
        he = h[None, :] * e_star
        score_sums = np.column_stack([
            he[:, cluster_idx == g].sum(axis=1) for g in range(G)
        ])
        var_delta = correction * np.sum(score_sums ** 2, axis=1)
        se_delta = np.sqrt(np.maximum(var_delta, np.finfo(float).tiny))
        t_boot[done:done + b] = beta_star[:, 3] / se_delta
        done += b
    p_boot = (1 + np.sum(np.abs(t_boot) >= abs(obs["t_vs_null"]))) / (n_boot + 1)
    return {
        "delta_b_II_minus_I": obs["estimate"], "SE_CR1": obs["SE_CR"],
        "df_t": obs["df"], "CI95_low": obs["CI95_low"],
        "CI95_high": obs["CI95_high"], "p_CR1_t": obs["p_vs_null"],
        "p_wild_cluster_boot_t": p_boot, "n_boot": n_boot,
        "n_clusters": G, "bootstrap_weights": "Rademacher",
        "test": "predefined-stage slope contrast; NOT an unknown change-point test",
    }


def contrast_table(df: pd.DataFrame, n_boot: int, seed: int,
                   alpha: float) -> pd.DataFrame:
    rows = []
    for sp_index, species in enumerate(SPECIES):
        s = df[df["Species"] == species]
        for trait_index, trait in enumerate(TRAITS):
            stream_seed = seed + 1000 * sp_index + trait_index
            rec = {"Species": species, "Trait": trait}
            rec.update(wild_cluster_slope_contrast(
                s, trait, n_boot=n_boot, seed=stream_seed, alpha=alpha))
            rows.append(rec)
    out = pd.DataFrame(rows)
    for col in ["p_CR1_t", "p_wild_cluster_boot_t"]:
        out[f"{col}_FDR"] = np.nan
        for species in SPECIES:
            idx = out["Species"] == species
            out.loc[idx, f"{col}_FDR"] = multipletests(
                out.loc[idx, col], method="fdr_bh")[1]
    return out


# ---------------------------------------------------------------------------
# Inter-species test: difference of stage contrasts (V4.1 addition)
# ---------------------------------------------------------------------------
def species_interaction(df: pd.DataFrame, alpha: float) -> pd.DataFrame:
    """log(trait) ~ logBL * Stage * Species on all individuals, 28 clusters.

    Coefficient of the triple interaction = (bII-bI)_Perch - (bII-bI)_Roach.
    Positive -> perch stage contrast is more negative... see interpretation column.
    """
    rows = []
    for trait in TRAITS:
        s = df
        x = s["logBL"].to_numpy()
        S = (s["Stage"] == "II").astype(float).to_numpy()
        R = (s["Species"] == "Roach").astype(float).to_numpy()
        y = s[f"log_{trait}"].to_numpy()
        X = np.column_stack([np.ones(len(s)), x, S, R, x * S, x * R, x * S * R])
        fit = cr1_fit(y, X, s["Cluster_ID"])
        r = coefficient_result(fit, 6, null=0.0, alpha=alpha)
        rows.append({
            "Trait": trait,
            "delta_b_Perch_minus_Roach": r["estimate"],
            "SE_CR1": r["SE_CR"], "df_t": r["df"],
            "CI95_low": r["CI95_low"], "CI95_high": r["CI95_high"],
            "p_vs_0": r["p_vs_null"],
            "interpretation": ("difference of stage contrasts (II-I) between species; "
                               "<0 means the drop is stronger in perch"),
        })
    out = pd.DataFrame(rows)
    out["p_vs_0_FDR"] = multipletests(out["p_vs_0"], method="fdr_bh")[1]
    return out


# ---------------------------------------------------------------------------
# Descriptive model comparison M0/M1/M2 with AICc (unchanged from V4)
# ---------------------------------------------------------------------------
def gaussian_ic(y: np.ndarray, X: np.ndarray) -> dict:
    n, p = X.shape
    beta = np.linalg.lstsq(X, y, rcond=None)[0]
    rss = float(np.sum((y - X @ beta) ** 2))
    k = p + 1
    base = n * (np.log(2 * np.pi) + 1 + np.log(rss / n))
    aic = base + 2 * k
    aicc = aic + 2 * k * (k + 1) / (n - k - 1)
    bic = base + np.log(n) * k
    return {"AIC": aic, "AICc": aicc, "BIC": bic, "RSS": rss,
            "n": n, "k_including_variance": k}


def model_comparison(df: pd.DataFrame, alpha: float) -> pd.DataFrame:
    rows = []
    for species in SPECIES:
        s = df[df["Species"] == species]
        x = s["logBL"].to_numpy()
        stage = (s["Stage"] == "II").astype(float).to_numpy()
        matrices = {
            "M0_single_line": np.column_stack([np.ones(len(s)), x]),
            "M1_predefined_two_lines": np.column_stack(
                [np.ones(len(s)), x, stage, x * stage]),
            "M2_global_quadratic": np.column_stack([np.ones(len(s)), x, x ** 2]),
        }
        for trait in TRAITS:
            y = s[f"log_{trait}"].to_numpy()
            trait_rows = []
            for model, X in matrices.items():
                rec = {"Species": species, "Trait": trait, "Model": model}
                rec.update(gaussian_ic(y, X))
                rec.update({"p_cluster_F_M0_vs_M1": np.nan,
                            "df_num_M0_vs_M1": np.nan, "df_den_M0_vs_M1": np.nan})
                if model == "M1_predefined_two_lines":
                    fit = cr1_fit(y, X, s["Cluster_ID"])
                    R = np.zeros((2, 4))
                    R[0, 2] = 1
                    R[1, 3] = 1
                    rb = R @ fit["beta"]
                    rvr = R @ fit["cov"] @ R.T
                    F = float(rb.T @ np.linalg.pinv(rvr) @ rb / 2)
                    rec["F_cluster_M0_vs_M1"] = F
                    rec["p_cluster_F_M0_vs_M1"] = stats.f.sf(F, 2, fit["df"])
                    rec["df_num_M0_vs_M1"] = 2
                    rec["df_den_M0_vs_M1"] = fit["df"]
                trait_rows.append(rec)
            best = min(r["AICc"] for r in trait_rows)
            weights = np.array([np.exp(-0.5 * (r["AICc"] - best)) for r in trait_rows])
            weights /= weights.sum()
            for rec, weight in zip(trait_rows, weights):
                rec["Delta_AICc"] = rec["AICc"] - best
                rec["AICc_weight_descriptive"] = weight
                rec["scope"] = ("descriptive individual-level comparison; independence "
                                "likelihood ignores clustering; no breakpoint identification")
                rows.append(rec)
    out = pd.DataFrame(rows)
    out["p_cluster_F_M0_vs_M1_FDR"] = np.nan
    m1 = out["Model"] == "M1_predefined_two_lines"
    for species in SPECIES:
        idx = m1 & (out["Species"] == species)
        out.loc[idx, "p_cluster_F_M0_vs_M1_FDR"] = multipletests(
            out.loc[idx, "p_cluster_F_M0_vs_M1"], method="fdr_bh")[1]
    return out


# ---------------------------------------------------------------------------
# Manuscript-ready descriptive tables (V4.2 addition)
#     Table 1  : class means of BL and the five traits (both species).
#     Table 2  : mean relative proportions Theta = trait/BL, subsample [I].
#     Table 3  : same for subsample [II].
#     No regression coefficients: these tables are purely descriptive.
#     Values come from the same long dataframe used by all inference
#     (single source of truth); no manual number transfer anywhere.
# ---------------------------------------------------------------------------
def manuscript_tables(df: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Builds the three manuscript tables (kept separate for clarity)."""
    d_theta = df.copy()
    for t in TRAITS:
        d_theta[f"Theta_{t}"] = d_theta[t] / d_theta["BL"]

    def block(species, stage, params, decimals):
        s = d_theta if params[0].startswith("Theta") else df
        s = s[s["Species"] == species]
        rows = []
        for age in BLOCKS[f"{species}_{stage}"]["ages"]:
            sub = s[(s["Stage"] == stage) & (s["Age"] == age)]
            rows.append({"Age": age, "n": len(sub),
                         **{p: sub[p].mean() for p in params}})
        out = pd.DataFrame(rows)
        for col in out.columns:
            if col not in ("Age", "n"):
                out[col] = out[col].round(decimals)
        return out

    t1_r = block("Roach", "I", ["BL"] + TRAITS, 2)
    t1_r2 = block("Roach", "II", ["BL"] + TRAITS, 2)
    t1_p = block("Perch", "I", ["BL"] + TRAITS, 2)
    t1_p2 = block("Perch", "II", ["BL"] + TRAITS, 2)
    table1 = pd.concat([pd.concat([t1_r, t1_r2]).add_prefix("Roach_").reset_index(drop=True),
                        pd.concat([t1_p, t1_p2]).add_prefix("Perch_").reset_index(drop=True)],
                       axis=1)

    th = [f"Theta_{t}" for t in TRAITS]
    t2_r = block("Roach", "I", th, 2).add_prefix("Roach_").reset_index(drop=True)
    t2_p = block("Perch", "I", th, 2).add_prefix("Perch_").reset_index(drop=True)
    table2 = pd.concat([t2_r, t2_p], axis=1)
    t3_r = block("Roach", "II", th, 2).add_prefix("Roach_").reset_index(drop=True)
    t3_p = block("Perch", "II", th, 2).add_prefix("Perch_").reset_index(drop=True)
    table3 = pd.concat([t3_r, t3_p], axis=1)
    return {"Table1_Means": table1, "Table2_Theta_I": table2,
            "Table3_Theta_II": table3}


# ---------------------------------------------------------------------------
# Figures (V4.2: Theta-dynamics figure added)
# ---------------------------------------------------------------------------
def make_sampling_figure(df: pd.DataFrame, outpath: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 8))
    rng = np.random.default_rng(2026)
    for ax, species in zip(axes, SPECIES):
        labels, y = [], 0
        for group in [f"{species}_I", f"{species}_II"]:
            for age in BLOCKS[group]["ages"]:
                s = df[(df["Group"] == group) & (df["Age"] == age)]
                jitter = rng.uniform(-0.13, 0.13, len(s))
                ax.scatter(s["BL"], np.full(len(s), y) + jitter, s=13,
                           alpha=0.45, color=STAGE_COLORS[s["Stage"].iloc[0]],
                           edgecolors="none")
                ax.hlines(y, s["BL"].min(), s["BL"].max(),
                          color=STAGE_COLORS[s["Stage"].iloc[0]], linewidth=1.2)
                ax.scatter(s["BL"].mean(), y, s=35, color="black", zorder=3)
                labels.append(f"{s['Stage'].iloc[0]} | {age}")
                y += 1
        s1, s2 = df[df["Group"] == f"{species}_I"], df[df["Group"] == f"{species}_II"]
        ax.axvspan(s1["BL"].max(), s2["BL"].min(), color="#BDBDBD", alpha=0.35,
                   label="observed sampling gap")
        ax.set_yticks(range(len(labels)), labels)
        ax.invert_yaxis()
        ax.set_xlabel("Body length BL (cm)")
        ax.set_title(species)
        ax.grid(axis="x", color="#E5E5E5", linewidth=0.7)
        ax.legend(loc="lower right", frameon=False)
    fig.suptitle("Observed size coverage by predefined stage and age class\n"
                 "Points = fish; horizontal lines = class ranges; black dots = class means")
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(outpath, dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_loglog_figure(df: pd.DataFrame, fits: pd.DataFrame, outpath: Path) -> None:
    fig, axes = plt.subplots(2, 5, figsize=(17, 7))
    for row_index, species in enumerate(SPECIES):
        for col_index, trait in enumerate(TRAITS):
            ax = axes[row_index, col_index]
            for stage in ["I", "II"]:
                group = f"{species}_{stage}"
                s = df[df["Group"] == group]
                r = fits[(fits["Group"] == group) & (fits["Trait"] == trait)].iloc[0]
                ax.scatter(s["logBL"], s[f"log_{trait}"], s=10, alpha=0.25,
                           color=STAGE_COLORS[stage], edgecolors="none")
                xx = np.linspace(s["logBL"].min(), s["logBL"].max(), 60)
                X = np.column_stack([np.ones(len(s)), s["logBL"].to_numpy()])
                beta = np.linalg.lstsq(X, s[f"log_{trait}"], rcond=None)[0]
                ax.plot(xx, beta[0] + beta[1] * xx, color=STAGE_COLORS[stage],
                        linewidth=1.8, label=f"{stage}: b={r['b']:.2f}")
            s1, s2 = df[df["Group"] == f"{species}_I"], df[df["Group"] == f"{species}_II"]
            ax.axvspan(np.log(s1["BL"].max()), np.log(s2["BL"].min()),
                       color="#BDBDBD", alpha=0.25)
            ax.set_title(f"{species}: {trait}")
            ax.legend(frameon=False, fontsize=8)
            if row_index == 1:
                ax.set_xlabel("log BL")
            if col_index == 0:
                ax.set_ylabel("log trait")
    fig.suptitle("Individual log-log scaling within predefined sampling windows\n"
                 "Lines show OLS estimates; inference uses age-class CR1 standard errors. "
                 "Grey = unobserved gap, not an estimated transition zone.")
    fig.tight_layout(rect=[0, 0, 1, 0.91])
    fig.savefig(outpath, dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_theta_dynamics_figure(df: pd.DataFrame, outpath: Path) -> None:
    """Manuscript Fig. 2: class-mean Theta dynamics and fitted power-law curves.

    Dashed lines connect class means of Theta = trait / BL; solid curves are
    Theta_bar(L) = exp(alpha) * L ** (b - 1) from the same window-wise OLS
    fits used for inference. Vertical dotted lines mark observed sampling gaps.
    """
    panel_labels = {"Roach": "A", "Perch": "B"}
    titles = {"Roach": r"Roach $\it{{Rutilus\ rutilus}}$",
              "Perch": r"Perch $\it{{Perca\ fluviatilis}}$"}
    ylims = {"Roach": (0.0, 0.35), "Perch": (0.0, 0.30)}
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
    for ax, species in zip(axes, SPECIES):
        for trait in TRAITS:
            for stage in ["I", "II"]:
                group = f"{species}_{stage}"
                s = df[df["Group"] == group]
                cls = (s.assign(Theta=s[trait] / s["BL"])
                        .groupby("Age", sort=False)
                        .agg(BL_mean=("BL", "mean"), Theta_mean=("Theta", "mean"))
                        .loc[BLOCKS[group]["ages"]])
                ax.plot(cls["BL_mean"], cls["Theta_mean"], linestyle="--",
                        marker="o", markersize=4, linewidth=1.2,
                        color=TRAIT_COLORS[trait], alpha=0.9, zorder=3)
                X = np.column_stack([np.ones(len(s)), s["logBL"]])
                beta = np.linalg.lstsq(X, s[f"log_{trait}"], rcond=None)[0]
                L = np.linspace(s["BL"].min(), s["BL"].max(), 80)
                ax.plot(L, np.exp(beta[0]) * L ** (beta[1] - 1.0),
                        color=TRAIT_COLORS[trait], linewidth=1.7,
                        solid_capstyle="round", zorder=2)
        s1, s2 = df[df["Group"] == f"{species}_I"], df[df["Group"] == f"{species}_II"]
        for x in (s1["BL"].max(), s2["BL"].min()):
            ax.axvline(x, linestyle=":", color="#666666", linewidth=1.2, zorder=1)
        ax.text((s1["BL"].max() + s2["BL"].min()) / 2, 0.97 * ylims[species][1],
                "data gap", rotation=90, ha="center", va="top",
                fontsize=8, color="#666666")
        ax.text(0.02, 0.97, panel_labels[species], transform=ax.transAxes,
                fontsize=13, fontweight="bold", va="top")
        ax.set_title(titles[species], fontsize=12)
        ax.set_xlim(0, None)
        ax.set_ylim(*ylims[species])
        ax.set_xlabel("Body length BL (cm)")
        ax.grid(axis="y", color="#E5E5E5", linewidth=0.7)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Ratio " + "\u0398")
    handles = [plt.Line2D([], [], color=TRAIT_COLORS[t], linewidth=1.7) for t in TRAITS]
    fig.legend(handles, TRAITS, loc="lower center", ncol=5, frameon=False,
               bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=[0, 0.05, 1, 1])
    fig.savefig(outpath, dpi=220, bbox_inches="tight")
    plt.close(fig)


def make_forest_figure(fits: pd.DataFrame, eps: float, outpath: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13, 8))
    for ax, species in zip(axes, SPECIES):
        sub = fits[fits["Species"] == species].copy()
        sub["Stage"] = pd.Categorical(sub["Stage"], ["I", "II"], ordered=True)
        sub["Trait"] = pd.Categorical(sub["Trait"], TRAITS, ordered=True)
        sub = sub.sort_values(["Stage", "Trait"], ascending=[False, False])
        yy = np.arange(len(sub))
        for y, (_, r) in zip(yy, sub.iterrows()):
            color = STAGE_COLORS[str(r["Stage"])]
            ax.plot([r["CI95_low_CR1"], r["CI95_high_CR1"]], [y, y],
                    color=color, linewidth=2)
            ax.scatter(r["b"], y, color=color, s=42, zorder=3)
        ax.axvline(1, color="black", linewidth=1.2, label="isometry: b=1")
        ax.axvline(1 - eps, color="#777777", linestyle=":", linewidth=1)
        ax.axvline(1 + eps, color="#777777", linestyle=":", linewidth=1,
                   label=f"provisional margin ±{eps:g}")
        ax.set_yticks(yy, [f"{r['Group']} | {r['Trait']}" for _, r in sub.iterrows()])
        ax.set_xlabel("Individual size-associated slope b (95% CR1-t CI)")
        ax.set_title(species)
        ax.grid(axis="x", color="#E5E5E5", linewidth=0.7)
        ax.legend(frameon=False, loc="lower right")
    fig.suptitle("Slope estimates by species, predefined stage and trait\n"
                 "A margin is an analysis setting, not a biologically validated threshold")
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(outpath, dpi=220, bbox_inches="tight")
    plt.close(fig)


def readme_table(alignment: str, eps: float, eps_sens: float,
                 n_boot: int, seed: int) -> pd.DataFrame:
    items = [
        ("PRIMARY", "Individual log-log OLS per Species x Stage x Trait; CR1 cluster SE; t(G-1)."),
        ("CR2", "Bell-McCaffrey CR2 SE reported alongside CR1 as small-G sensitivity (same t(G-1) df)."),
        ("VALIDITY", "PROVISIONAL: verify original row alignment before manuscript inference."
         if alignment == "unverified" else
         "User declared row alignment confirmed; retain documentary evidence in the repository."),
        ("ESTIMAND", "Pooled individual size-associated slope within a predefined stage; not longitudinal individual growth."),
        ("BETWEEN", "Sensitivity: direct OLS of log(mean trait) on log(mean BL), without ratios."),
        ("STATIC", "Mundlak within/between decomposition is exploratory when alignment is unverified."),
        ("TOST", "Stage-II family of 10 tests; t(G-1); 90% CI for alpha=0.05; separate 95% estimation CI; BH-FDR."),
        ("MARGINS", f"eps={eps:g} and sensitivity={eps_sens:g}; neither is biologically validated by this code."),
        ("CONTRAST", f"Predefined stage-II minus stage-I slope; CR1-t and {n_boot} restricted wild-cluster bootstrap-t replicates; seed={seed}."),
        ("SPECIES", "Difference of stage contrasts between species: log(trait) ~ logBL*Stage*Species, 28 clusters, CR1-t."),
        ("LOCO", "Leave-one-class-out stability of every primary slope (flag if |delta b| >= 0.10)."),
        ("DIAGNOSTICS", "Residual SD, Shapiro-Wilk, Breusch-Pagan, max studentized residual, max leverage per primary fit."),
        ("GAP", "Only observed sampling windows/gaps are reported. No BL*, intersection, or guaranteed transition bracket."),
        ("MODELS", "M0/M1/M2 AICc comparisons are descriptive; no unknown change-point or mechanism is established."),
        ("REMOVED", "No Delta%/cm filter, MDE-isometry, ratio ANOVA variance detector, or TwoPhase_required label."),
        ("MULTIPLICITY", "Slope tests: 10 per species; contrasts: 5 per species; stage-II equivalence: 10 overall; species interaction: 5 overall."),
        ("MANUSCRIPT_TABLES", "Table1_Means / Table2_Theta_I / Table3_Theta_II: class means from the same dataframe used by inference. Descriptive only; no regression coefficients are reported."),
        ("UNITS", "BL and traits are used in their original units; log slopes are unit-invariant, intercepts are not."),
    ]
    return pd.DataFrame(items, columns=["Item", "Definition_or_warning"])


def write_workbook(outpath: Path, tables: dict[str, pd.DataFrame]) -> None:
    with pd.ExcelWriter(outpath, engine="openpyxl") as writer:
        for name, table in tables.items():
            table.to_excel(writer, sheet_name=name[:31], index=False)
        wb = writer.book
        for ws in wb.worksheets:
            ws.freeze_panes = "A2"
            ws.auto_filter.ref = ws.dimensions
            for cell in ws[1]:
                cell.font = openpyxl.styles.Font(bold=True, color="FFFFFF")
                cell.fill = openpyxl.styles.PatternFill("solid", fgColor="34556B")
                cell.alignment = openpyxl.styles.Alignment(wrap_text=True, vertical="top")
            for column in ws.columns:
                letter = column[0].column_letter
                values = [str(c.value) if c.value is not None else "" for c in column[:200]]
                width = min(max(max((len(v) for v in values), default=0) + 2, 10), 48)
                ws.column_dimensions[letter].width = width
            ws.sheet_view.showGridLines = False


def _code_sha256() -> str:
    p = Path(globals().get("__file__", "Script_2_cell_ready.py"))
    if p.is_file():
        return sha256_file(p)
    return "cell-executed (code not saved to disk; see repository file)"


def main() -> None:
    args = parse_args()
    validate_args(args)
    args.outdir.mkdir(parents=True, exist_ok=True)

    df = load_long(args.input)
    classes = class_summary(df)
    windows = sampling_windows(df)
    within_r, alignment_summary = alignment_audit(df, args.alignment)
    fits = primary_fits(df, args.alpha, args.alignment)
    diag = diagnostics_table(df)
    loco = loco_table(df)
    between = between_class_sensitivity(df, args.alpha)
    static = static_mundlak(df, args.alpha, args.alignment)
    equivalence = equivalence_stage2(fits, args.eps, args.eps_sens, args.alpha)
    contrasts = contrast_table(df, args.n_boot, args.seed, args.alpha)
    species = species_interaction(df, args.alpha)
    models = model_comparison(df, args.alpha)
    m_tables = manuscript_tables(df)
    readme = readme_table(args.alignment, args.eps, args.eps_sens,
                          args.n_boot, args.seed)

    make_sampling_figure(df, args.outdir / "Fig1_Observed_size_coverage.png")
    make_loglog_figure(df, fits, args.outdir / "Fig2_Individual_loglog.png")
    make_theta_dynamics_figure(df, args.outdir / "Fig_Theta_dynamics.png")
    make_forest_figure(fits, args.eps, args.outdir / "Fig3_Slope_forest.png")

    metadata = {
        "analysis_version": "V4.2",
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "analysis_status": ("PROVISIONAL_ALIGNMENT_UNVERIFIED"
                            if args.alignment == "unverified" else "ALIGNMENT_CONFIRMED_BY_USER"),
        "input_file": str(args.input.resolve()),
        "input_sha256": sha256_file(args.input),
        "input_bytes": args.input.stat().st_size,
        "code_file": str(Path(globals().get("__file__", "Script_2_cell_ready.py"))),
        "code_sha256": (_code_sha256()),
        "n_fish": len(df), "n_clusters": df["Cluster_ID"].nunique(),
        "n_groups": df["Group"].nunique(),
        "arguments": {k: str(v) if isinstance(v, Path) else v
                      for k, v in vars(args).items()},
        "software": {
            "python": sys.version.split()[0], "platform": platform.platform(),
            "numpy": np.__version__, "pandas": pd.__version__,
            "scipy": scipy.__version__, "statsmodels": statsmodels.__version__,
            "matplotlib": matplotlib.__version__, "openpyxl": openpyxl.__version__,
        },
        "figures": ["Fig1_Observed_size_coverage.png", "Fig2_Individual_loglog.png",
                    "Fig_Theta_dynamics.png", "Fig3_Slope_forest.png"],
    }
    metadata_table = pd.DataFrame(
        [{"Field": k, "Value": json.dumps(v, ensure_ascii=False)
          if isinstance(v, (dict, list)) else v} for k, v in metadata.items()]
    )
    tables = {
        "README": readme, "Individuals": df, "Class_Summary": classes,
        "Sampling_Windows": windows, "Alignment_Summary": alignment_summary,
        "Within_Class_R": within_r, "Primary_Individual": fits,
        "Diagnostics": diag, "LOCO": loco,
        "Between_Sensitivity": between, "Static_Exploratory": static,
        "Equivalence_StageII": equivalence, "Stage_Contrasts": contrasts,
        "Species_Interaction": species, "Model_Comparison": models,
        "Table1_Means": m_tables["Table1_Means"],
        "Table2_Theta_I": m_tables["Table2_Theta_I"],
        "Table3_Theta_II": m_tables["Table3_Theta_II"],
        "Run_Metadata": metadata_table,
    }
    workbook = args.outdir / "Allometry_Results_V4_1.xlsx"
    write_workbook(workbook, tables)
    (args.outdir / "run_metadata.json").write_text(
        json.dumps(metadata, ensure_ascii=False, indent=2), encoding="utf-8")

    print(f"Loaded {len(df)} fish in {df['Cluster_ID'].nunique()} age-class clusters.")
    if args.alignment == "unverified":
        print("\nWARNING: RESULTS ARE PROVISIONAL. Verify from original protocols that "
              "BL and every trait block use the same fish in the same row order.",
              file=sys.stderr)
    print("\n=== PRIMARY INDIVIDUAL FITS (CR1 primary / CR2 sensitivity) ===")
    print(fits[["Group", "Trait", "b", "SE_CR1", "SE_CR2", "CI95_low_CR1",
                "CI95_high_CR1", "pct_change_trait_over_window",
                "p_vs_b1", "p_vs_b1_FDR", "validity"]].to_string(index=False))
    print("\n=== DIAGNOSTICS (flagged fits) ===")
    flagged = diag[diag["flag"] == "CHECK"]
    print(flagged.to_string(index=False) if len(flagged) else "none flagged")
    print("\n=== LOCO stability ===")
    loco_sum = (loco.groupby(["Group", "Trait"], as_index=False)
                .agg(max_abs_delta_b=("max_abs_delta_b", "first"),
                     crosses_b1=("crosses_b1", "first"),
                     stable=("stable", "first")))
    print(loco_sum.to_string(index=False))
    print("\n=== STAGE-II EQUIVALENCE ===")
    print(equivalence[["Group", "Trait", "b", "CI90_low", "CI90_high",
                       "p_TOST_main", "p_TOST_main_FDR",
                       "interpretation_main_after_FDR"]].to_string(index=False))
    print("\n=== PREDEFINED-STAGE SLOPE CONTRASTS ===")
    print(contrasts[["Species", "Trait", "delta_b_II_minus_I", "CI95_low",
                     "CI95_high", "p_CR1_t_FDR",
                     "p_wild_cluster_boot_t_FDR"]].to_string(index=False))
    print("\n=== SPECIES x STAGE INTERACTION (difference of stage contrasts) ===")
    print(species.to_string(index=False))
    print("\n=== MANUSCRIPT TABLE 1 (class means, preview) ===")
    print(m_tables["Table1_Means"].head(8).to_string(index=False))
    print("\n=== MANUSCRIPT TABLE 2 (Theta means, subsample I, preview) ===")
    print(m_tables["Table2_Theta_I"].to_string(index=False))
    print("\n=== OBSERVED WINDOWS AND GAPS ===")
    print(windows.to_string(index=False))
    print(f"\nSaved workbook, metadata and four figures to: {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
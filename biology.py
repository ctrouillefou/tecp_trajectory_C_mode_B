#!/usr/bin/env python3
# =====================================================================
# biology.py — TECP V10.5
# IDENTICAL to ~/ds3/biology.py EXCEPT compute_photosynthesis
# which accepts an optional P_lim parameter (default 1.0 = backward
# compatible with Trajectory A).
# =====================================================================
import numpy as np


def compute_photosynthesis(P, CO2, Temp, theta, bio_active, M_photo, day, P_lim=1.0):
    """
    Photosynthesis (FiPy expression).
    P_lim: SCALAR in [0, 1] (P-limitation factor, default 1.0 = no limitation).
    Backward-compatible: Trajectory A scripts (no P_lim) still work.
    """
    f_T = np.maximum(0, np.exp(-((Temp.value - P['T_opt']) / P['T_range'])**2))
    Pmax_eff = P['Pmax'] * P_lim    ###P['Pmax'] * (1 + 0.1 * day) * P_lim
    return (
        Pmax_eff
        * (CO2 / (CO2 + P['k_CO2']))
        * f_T
        * theta
        * bio_active
        * M_photo
    )


def compute_respiration(P, Temp, bio_active, M_resp):
    """Plant respiration."""
    resp_factor = np.maximum(0.1, 1 + 0.05 * (Temp.value - P['T_opt']))
    return P['R_maint'] * bio_active * resp_factor * M_resp


def compute_thermal_sources(P, photosynthesis, respiration):
    """Metabolic and radiative heat sources."""
    Q_bio = P['eta_heat'] * respiration
    Q_rad = P['alpha_heat'] * photosynthesis
    return Q_bio, Q_rad


def compute_stress(P, photosynthesis):
    """Stress signal (PHENOMENOLOGICAL rate threshold, NOT a CO2 compensation point)."""
    return np.maximum(0.0, P['P_stress_threshold'] - photosynthesis.value)

def compute_stress_P(P, P_i, M_uptake):
    """P-specific Hill stress (Option B).

    sigma_P = K_crit^n / (P_i^n + K_crit^n)  in (0, 1]

    Returns a SCALAR (mean over M_uptake mask), consistent with
    compute_P_limitation which also returns a scalar.
    NOTE: k_crit_P = K_P is a deliberate choice (same threshold as P_lim),
    NOT a calibration. n_crit_P is phenomenological.

    FIX (2026-11-28, DS102): the previous denominator guard
        K_pow / (P_i_mean**n + K_pow + 1e-30)
    used an ABSOLUTE floor of 1e-30. For n >= 9, K_crit^n < 1e-30
    (K_crit = 3.1e-4 -> K^9 = 2.6e-32, K^10 = 8.2e-36), so the floor
    dominated the denominator and sigma_P collapsed to K^n / 1e-30
    (8.196e-6 at n=10 instead of ~1.0). Rewritten in the ratio form
    1 / (1 + (P_i_mean/K_crit)^n), which is mathematically identical,
    free of under/overflow, and exact for all n.
    """
    K_crit = P['k_crit_P']
    n = P['n_crit_P']
    P_i_arr = np.asarray(P_i.value)
    mask = np.asarray(M_uptake.value) > 0.5
    P_i_mean = float(np.mean(P_i_arr[mask])) if np.any(mask) else 0.0
    if K_crit <= 0.0:
        return 1.0
    r = P_i_mean / K_crit
    return 1.0 / (1.0 + r ** n)

def compute_hill_term(P, S):
    """Hill term from S values."""
    S_safe = np.maximum(0, S.value)
    return (
        S_safe**P['n_hill']
        / (P['Km']**P['n_hill'] + S_safe**P['n_hill'] + 1e-8)
    )

def compute_cooperation(P, hill_term, biomass, soil_mask, tau_base):
    """Cooperation term (divided by TAU_BASE)."""
    return (P['gamma'] * hill_term * biomass.value * soil_mask) / tau_base


def compute_evap(P, theta, Temp, day):
    """Evaporation."""
    return P['evap_coeff'] * (1 + day) * theta * (Temp - 273.0)


def compute_uptake(P, theta, soil_mask):
    """Root uptake (computed but not used in theta equation)."""
    return P['uptake_coeff'] * theta * soil_mask


def compute_transpiration(P, biomass, day, M_transp):
    """Transpiration."""
    return P['transpiration_coeff'] * biomass * (1 + day) * M_transp


def compute_condensation(P, Cv, mesh):
    """Condensation term (returns a CellVariable)."""
    from fipy import CellVariable
    RH = float(np.mean(Cv.value) / 0.03)
    cond_val = max(0, P['k_cond'] * (RH - 0.6))
    return CellVariable(mesh=mesh, value=cond_val)

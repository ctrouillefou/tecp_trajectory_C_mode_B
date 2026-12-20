#!/usr/bin/env python3
# =====================================================================
# phosphorus_v10_5d.py — TECP V10.5d
# Rate functions for P cycle. FiPy-pure expressions (no .value returns).
# Backward compatible with phosphorus.py (V10.5b).
# =====================================================================
import numpy as np


def compute_litter(P, bio, M_photo):
    return P['k_litter'] * bio * M_photo

def compute_turnover(P, bio, M_resp):
    return P['k_turnover'] * bio * M_resp

def compute_decomposition(P, M, W, M_uptake):
    return P['k_dec'] * M * W / (P['K_W'] + W + 1e-30) * M_uptake

def compute_hydrolysis(P, M, W, M_uptake):
    P_org = P['f_org'] * W
    return P['k_hyd'] * M * P_org / (P['K_phyt'] + P_org + 1e-30) * M_uptake

def compute_uptake_plant(P, bio, P_i, M_uptake):
    return P['V_P_plant'] * bio * P_i / (P['K_P_plant'] + P_i + 1e-30) * M_uptake

def compute_uptake_fungus(P, M, P_i, M_uptake):
    return P['V_P_fungus'] * M * P_i / (P['K_P_fungus'] + P_i + 1e-30) * M_uptake

def compute_P_limitation(P, P_i, M_uptake, P_plant=None):
    """P-limitation factor. Option C (Christophe 2026-11-20):

        P_eff = P_i + max(0, P_plant)     (per-cell floor, then mask mean)
        P_lim = P_eff / (P_eff + K_P)

    Backward compatible: if P_plant is None, P_eff = P_i (mode A/C before v1.8).
    This creates the missing WWW loop: transfer -> P_plant -> P_eff -> P_lim -> photo -> bio.
    """
    P_i_arr = np.asarray(P_i.value)
    mask = np.asarray(M_uptake.value) > 0.5
    if not np.any(mask):
        return 0.0
    P_i_mean = float(np.mean(P_i_arr[mask]))
    if P_plant is not None:
        P_plant_arr = np.asarray(P_plant.value)
        # Per-cell floor BEFORE mask mean: physical (floor is local), preserves
        # canopy-vs-soil gradient without averaging away positivity constraints.
        P_plant_floored = np.maximum(0.0, P_plant_arr)
        P_plant_mean = float(np.mean(P_plant_floored[mask]))
        P_eff = P_i_mean + P_plant_mean
    else:
        P_eff = P_i_mean
    return P_eff / (P_eff + P['K_P'] + 1e-30)

def compute_transfer_fungus_to_plant(P, S, P_fungus, M_uptake, hill_term):
    """Signal-mediated P transfer: H(S) gates the transfer (negligible in C2)."""
    return P['k_transfer'] * hill_term * P_fungus * M_uptake
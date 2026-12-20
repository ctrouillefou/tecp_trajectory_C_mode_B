#!/usr/bin/env python3
# =====================================================================
# equations_v10_5d.py — TECP V10.5d
# Extension of equations.py (Trajectory A) with:
#   - CO2 source from OM decomposition ((1-Y_W)*(R_dec+R_hyd/f_org))
#   - B source/sink from W (Y_W) and litter/turnover
#   - W, P_i, P_plant, P_fungus equations
#
# REDUCTION TO A GUARANTEED: all new arguments default to None/0.0.
# =====================================================================
from fipy import TransientTerm, DiffusionTerm, ConvectionTerm


# --- A equations, unchanged ---
def build_theta_eq(transpiration, evap, cond_term):
    return (TransientTerm() ==
            DiffusionTerm(coeff=1e-6) - transpiration - evap + cond_term)

def build_vapor_eq(evap, transpiration, cond_term):
    return (TransientTerm() ==
            DiffusionTerm(coeff=1e-5) + evap + transpiration - cond_term)

def build_temp_eq(Q_bio, Q_rad, cond_term, ceiling_mask, P):
    return (TransientTerm() ==
            DiffusionTerm(coeff=2e-5) + Q_bio + Q_rad
            - P['Lv'] * cond_term - P['P_elt'] * ceiling_mask)

def build_O2_eq(photosynthesis, respiration, O2_cons_eff):
    return (TransientTerm() ==
            DiffusionTerm(coeff=2e-5) + photosynthesis - respiration - O2_cons_eff)

def build_S_eq(S, M, source_S, lambda_S_eff):
    convection_S = ConvectionTerm(coeff=-1e-3 * M.faceGrad, var=S)
    return (TransientTerm(var=S) ==
            DiffusionTerm(coeff=1e-4, var=S) + convection_S
            + source_S - lambda_S_eff * S)

def build_M_eq(M, S, soil_mask, P):
    return (TransientTerm(var=M) ==
            DiffusionTerm(coeff=1e-6, var=M)
            + P['gamma_M'] * S * (1 - M / 1.0) * soil_mask
            - P['delta_M'] * M)


# --- MODIFIED: CO2 (add W-decay source) ---
def build_CO2_eq(photosynthesis, respiration, CO2_prod_eff,
                 R_dec=None, R_hyd=None, f_org=0.01, Y_W=0.0):
    source_W = 0.0
    if R_dec is not None or R_hyd is not None:
        R_dec_ = R_dec if R_dec is not None else 0.0
        R_hyd_ = R_hyd if R_hyd is not None else 0.0
        source_W = (1.0 - Y_W) * (R_dec_ + R_hyd_ / f_org)
    return (TransientTerm() ==
            DiffusionTerm(coeff=2e-5) - photosynthesis + respiration
            + CO2_prod_eff + source_W)


# --- MODIFIED: biomass (Y_W source from W, litter/turnover sink) ---
def build_bio_eq(biomass, photosynthesis, respiration, cooperation_term, P,
                 R_dec=None, R_hyd=None, litter=None, turnover=None):
    source_W = 0.0
    if R_dec is not None or R_hyd is not None:
        R_dec_ = R_dec if R_dec is not None else 0.0
        R_hyd_ = R_hyd if R_hyd is not None else 0.0
        source_W = P['Y_W'] * (R_dec_ + R_hyd_ / P['f_org'])
    sink_W = 0.0
    if litter is not None:   sink_W = sink_W + litter
    if turnover is not None: sink_W = sink_W + turnover
    return (TransientTerm(var=biomass) ==
            P['Y_B'] * photosynthesis - respiration + cooperation_term
            + source_W - sink_W)


# --- W equation ---
def build_W_eq(W, litter, turnover, R_dec, R_hyd, f_org, D_W):
    return (TransientTerm(var=W) ==
            DiffusionTerm(coeff=D_W, var=W)
            + litter + turnover - R_dec - R_hyd / f_org)


# --- P_i equation ---
def build_Pi_eq(P_i, R_hyd, R_dec, uptake_plant, uptake_fungus, f_P, D_P):
    return (TransientTerm(var=P_i) ==
            DiffusionTerm(coeff=D_P, var=P_i)
            + R_hyd + f_P * R_dec - uptake_plant - uptake_fungus)


# --- P_plant equation (NEW) ---
def build_Pplant_eq(P_plant, uptake_plant, litter, turnover, transfer,
                    f_org, D_P_plant):
    return (TransientTerm(var=P_plant) ==
            DiffusionTerm(coeff=D_P_plant, var=P_plant)
            + uptake_plant + transfer - f_org * (litter + turnover))


# --- P_fungus equation (NEW) ---
def build_Pfungus_eq(P_fungus, uptake_fungus, transfer, D_P_fungus):
    return (TransientTerm(var=P_fungus) ==
            DiffusionTerm(coeff=D_P_fungus, var=P_fungus)
            + uptake_fungus - transfer)
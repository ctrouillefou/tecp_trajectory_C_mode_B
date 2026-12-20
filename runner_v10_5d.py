#!/usr/bin/env python3
# =====================================================================
# runner_v10_5d.py — TECP V10.5d core simulation engine
# extensions=True  -> 12 variables (W, P_i, P_plant, P_fungus active)
# extensions=False -> 8 variables (strict reduction to A)
# =====================================================================
import os, csv, inspect
import numpy as np
from fipy import CellVariable
from fipy.solvers import DefaultSolver

import config as cfg
from biology import (
    compute_photosynthesis, compute_respiration, compute_thermal_sources,
    compute_stress, compute_stress_P, compute_hill_term, compute_cooperation,
    compute_evap, compute_uptake, compute_transpiration, compute_condensation,
)
from equations_v10_5d import (
    build_theta_eq, build_vapor_eq, build_temp_eq, build_O2_eq,
    build_CO2_eq, build_S_eq, build_M_eq, build_bio_eq,
    build_W_eq, build_Pi_eq, build_Pplant_eq, build_Pfungus_eq,
)
from phosphorus_v10_5d import (
    compute_litter, compute_turnover, compute_decomposition, compute_hydrolysis,
    compute_uptake_plant, compute_uptake_fungus, compute_P_limitation,
    compute_transfer_fungus_to_plant,
)

B_ROOT_FRACTION = 0.20


def _check_biology_has_P_lim():
    """Fail loud if ~/ds7/biology.py is the A version (no P_lim)."""
    sig = inspect.signature(compute_photosynthesis).parameters
    if 'P_lim' not in sig:
        raise RuntimeError(
            "biology.py has no 'P_lim' parameter — expected V10.5 version. "
            "Copy biology_v10_5.py -> biology.py in ~/ds7/V10_5d/ first.")


def run_simulation(P, scen_init, mesh, masks, DURATION_DAYS, RECORD_STEP,
                   extensions=None, output_dir=None, M0_uniform=False,
                   mode=None, coop_on=True, transfer_on=True):
    _check_biology_has_P_lim()

    # --- Resolve mode and extensions (backward compatible) ---
    if mode is None:
        mode = P.get('mode', 'C')
    if extensions is None:
        extensions = (mode in ('C', 'B'))
    else:
        expected = (mode in ('C', 'B'))
        if extensions != expected:
            raise ValueError(
                f"extensions={extensions} incompatible with mode={mode!r} "
                f"(expected extensions={expected})")
    if mode not in ('A', 'C', 'B'):
        raise ValueError(f"mode={mode!r} invalid; must be 'A', 'C', or 'B'")

    stress_law = 'A' if mode in ('A', 'C') else 'Hill'
    print(f"[runner] mode={mode!r} extensions={extensions} stress_law={stress_law!r}"
          f"coop_on={coop_on} transfer_on={transfer_on}")
    import sys; sys.stdout.flush()

    M_ceil, M_photo, M_resp, M_transp, M_uptake = masks
    soil_mask, ceiling_mask = M_uptake, M_ceil

    O2_cons_eff = P['O2_cons'] * 0.10
    CO2_prod_eff = 0.85 * O2_cons_eff
    scale_ratio = cfg.BASELINE_SPEED / cfg.SPEED
    lambda_S_eff = P['lambda_S'] * scale_ratio
    k_prod_eff = P['k_prod'] * scale_ratio
    k_basal_eff = P['k_basal'] * scale_ratio

    # --- Variables ---
    theta = CellVariable(mesh=mesh, value=0.3, hasOld=True)
    Temp = CellVariable(mesh=mesh, value=298.0, hasOld=True)
    Cv = CellVariable(mesh=mesh, value=0.02, hasOld=True)
    O2 = CellVariable(mesh=mesh, value=0.21, hasOld=True)
    CO2 = CellVariable(mesh=mesh, value=0.0004, hasOld=True)
    bio_init = 0.1 * ((1 - B_ROOT_FRACTION) * np.asarray(M_photo.value)
                      + B_ROOT_FRACTION * np.asarray(M_uptake.value))
    bio = CellVariable(mesh=mesh, value=bio_init, hasOld=True)
    S = CellVariable(mesh=mesh, value=P['S_INIT'], hasOld=True)
    # D4a reduction to A requires M0_uniform=True (A uses M=0.1 everywhere).
    # Trajectory C (D4b, D5, D6) uses M0_uniform=False (mycelium in soil only — design choice).
    if M0_uniform:
        M = CellVariable(mesh=mesh, value=scen_init['M0'], hasOld=True)
    else:
        M = CellVariable(mesh=mesh, value=scen_init['M0'] * np.asarray(M_uptake.value), hasOld=True)

    if extensions:
        W = CellVariable(mesh=mesh, value=scen_init['W0'] * np.asarray(M_uptake.value), hasOld=True)
        P_i = CellVariable(mesh=mesh, value=scen_init['P_i0'] * np.asarray(M_uptake.value), hasOld=True)
        #P_plant = CellVariable(mesh=mesh, value=0.0, hasOld=True)
        P_plant = CellVariable(mesh=mesh, value=P['f_org'] * np.asarray(bio.value), hasOld=True)
        P_fungus = CellVariable(mesh=mesh, value=0.0, hasOld=True)

    N_STEPS = int(DURATION_DAYS * 24 * 3600 / cfg.DT)
    solver = DefaultSolver(tolerance=1e-12, iterations=5000)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    keys = ['time_h', 'mode', 'stress_law',
            'CO2', 'O2', 'Temp', 'theta', 'biomass', 'S', 'M',
            'P_photo', 'R_plant', 'R_dec', 'R_hyd',
            'uptake_plant', 'uptake_fungus', 'transfer', 'Pmax_eff_factor',
            'sigma_P', 'W', 'P_i', 'P_plant', 'P_plant_photo', 'P_plant_soil', 'P_plant_other',
            'P_fungus', 'C_coop', 'C_total', 'P_total', 'litter', 'turnover',
            'P_i_mask', 'P_eff_mask']
    hist = {k: [] for k in keys}

    fout = None
    if output_dir:
        fout = open(os.path.join(output_dir, 'timeseries.csv'), 'w', newline='')
        w = csv.writer(fout); w.writerow(keys)

    for step in range(N_STEPS):
        t = step * cfg.DT
        for v in ([theta, Temp, Cv, O2, CO2, bio, S, M] +
                  ([W, P_i, P_plant, P_fungus] if extensions else [])):
            v.updateOld()
        day = 0.5 + 0.5 * np.sin(2 * np.pi * t / cfg.FORCING_PERIOD)

        cond_term = compute_condensation(P, Cv, mesh)
        evap = compute_evap(P, theta, Temp, day)
        transp = compute_transpiration(P, bio, day, M_transp)
        bio_active = np.maximum(0, bio.value)
        P_lim = (compute_P_limitation(P, P_i, M_uptake, P_plant)
                 if extensions else 1.0)
        photo = compute_photosynthesis(P, CO2, Temp, theta, bio_active,
                                       M_photo, day, P_lim=P_lim)
        resp = compute_respiration(P, Temp, bio_active, M_resp)
        Q_bio, Q_rad = compute_thermal_sources(P, photo, resp)
        if stress_law == 'Hill':
            sigma_P = compute_stress_P(P, P_i, M_uptake)
            source_S = (k_prod_eff * sigma_P + k_basal_eff) * soil_mask
        else:
            sigma_P = 0.0  # unused in A/C, logged for trace
            stress = compute_stress(P, photo)
            source_S = (k_prod_eff * stress + k_basal_eff) * soil_mask
        hill = compute_hill_term(P, S)
        coop = (compute_cooperation(P, hill, bio, soil_mask, cfg.TAU_BASE)
                if coop_on else 0.0 * bio)


        if extensions:
            litter = compute_litter(P, bio, M_photo)
            turnover = compute_turnover(P, bio, M_resp)
            R_dec = compute_decomposition(P, M, W, M_uptake)
            R_hyd = compute_hydrolysis(P, M, W, M_uptake)
            uptake_plant = compute_uptake_plant(P, bio, P_i, M_uptake)
            uptake_fungus = compute_uptake_fungus(P, M, P_i, M_uptake)
            transfer = (compute_transfer_fungus_to_plant(P, S, P_fungus, M_uptake, hill)
                        if transfer_on else 0.0 * P_fungus)

            eq_CO2 = build_CO2_eq(photo, resp, CO2_prod_eff,
                                  R_dec=R_dec, R_hyd=R_hyd,
                                  f_org=P['f_org'], Y_W=P['Y_W'])
            eq_bio = build_bio_eq(bio, photo, resp, coop, P,
                                  R_dec=R_dec, R_hyd=R_hyd,
                                  litter=litter, turnover=turnover)
        else:
            litter = turnover = R_dec = R_hyd = uptake_plant = uptake_fungus = transfer = 0.0
            eq_CO2 = build_CO2_eq(photo, resp, CO2_prod_eff)
            eq_bio = build_bio_eq(bio, photo, resp, coop, P)

        eq_theta = build_theta_eq(transp, evap, cond_term)
        eq_vapor = build_vapor_eq(evap, transp, cond_term)
        eq_temp = build_temp_eq(Q_bio, Q_rad, cond_term, ceiling_mask, P)
        eq_O2 = build_O2_eq(photo, resp, O2_cons_eff)
        eq_S = build_S_eq(S, M, source_S, lambda_S_eff)
        eq_M = build_M_eq(M, S, soil_mask, P)

        eq_theta.solve(var=theta, dt=cfg.DT, solver=solver)
        eq_vapor.solve(var=Cv, dt=cfg.DT, solver=solver)
        eq_temp.solve(var=Temp, dt=cfg.DT, solver=solver)
        eq_O2.solve(var=O2, dt=cfg.DT, solver=solver)
        eq_CO2.solve(var=CO2, dt=cfg.DT, solver=solver)
        eq_S.solve(var=S, dt=cfg.DT, solver=solver)
        eq_M.solve(var=M, dt=cfg.DT, solver=solver)
        eq_bio.solve(var=bio, dt=cfg.DT, solver=solver)

        if extensions:
            eq_W = build_W_eq(W, litter, turnover, R_dec, R_hyd, P['f_org'], P['D_W'])
            eq_Pi = build_Pi_eq(P_i, R_hyd, R_dec, uptake_plant, uptake_fungus, P['f_P'], P['D_P'])
            eq_Pplant = build_Pplant_eq(P_plant, uptake_plant, litter, turnover, transfer, P['f_org'], P['D_P_plant'])
            eq_Pfungus = build_Pfungus_eq(P_fungus, uptake_fungus, transfer, P['D_P_fungus'])
            eq_W.solve(var=W, dt=cfg.DT, solver=solver)
            eq_Pi.solve(var=P_i, dt=cfg.DT, solver=solver)
            eq_Pplant.solve(var=P_plant, dt=cfg.DT, solver=solver)
            eq_Pfungus.solve(var=P_fungus, dt=cfg.DT, solver=solver)

        if step % RECORD_STEP == 0:
            def m(v): return float(np.mean(v.value))
            def m_masked(v, mask):
                mask_arr = np.asarray(mask.value) > 0.5
                arr = np.asarray(v.value)
                return float(np.mean(arr[mask_arr])) if np.any(mask_arr) else 0.0

            if extensions:
                P_plant_photo = m_masked(P_plant, M_photo)
                P_plant_soil  = m_masked(P_plant, M_uptake)
                # 'other' = everywhere except M_photo and M_uptake
                other_mask = ((np.asarray(M_photo.value) <= 0.5) &
                              (np.asarray(M_uptake.value) <= 0.5))
                P_plant_other = (float(np.mean(np.asarray(P_plant.value)[other_mask]))
                                 if np.any(other_mask) else 0.0)
            else:
                P_plant_photo = P_plant_soil = P_plant_other = 0.0
            if extensions:
                P_i_mask = m_masked(P_i, M_uptake)
                P_eff_arr = (np.asarray(P_i.value)
                             + np.maximum(0.0, np.asarray(P_plant.value)))
                mask_up = np.asarray(M_uptake.value) > 0.5
                P_eff_mask = (float(np.mean(P_eff_arr[mask_up]))
                              if np.any(mask_up) else 0.0)
            else:
                P_i_mask = P_eff_mask = 0.0


            row = {
                'time_h': t / 3600.0,
                'mode': mode, 'stress_law': stress_law,
                'CO2': m(CO2), 'O2': m(O2),
                'Temp': m(Temp), 'theta': m(theta), 'biomass': m(bio),
                'S': m(S), 'M': m(M),
                'P_photo': m(photo), 'R_plant': m(resp),
                'R_dec': float(m(R_dec)) if extensions else 0.0,
                'R_hyd': float(m(R_hyd)) if extensions else 0.0,
                'uptake_plant': float(m(uptake_plant)) if extensions else 0.0,
                'uptake_fungus': float(m(uptake_fungus)) if extensions else 0.0,
                'transfer': float(m(transfer)) if extensions else 0.0,
                'Pmax_eff_factor': float(P_lim) if extensions else 1.0,
                'sigma_P': float(sigma_P) if stress_law == 'Hill' else 0.0,
                'W': m(W) if extensions else 0.0,
                'P_i': m(P_i) if extensions else 0.0,
                'P_plant': m(P_plant) if extensions else 0.0,
                'P_plant_photo': P_plant_photo,
                'P_plant_soil':  P_plant_soil,
                'P_plant_other': P_plant_other,
                'P_fungus': m(P_fungus) if extensions else 0.0,
                'C_coop': float(m(coop)) if extensions else 0.0,
                'P_i_mask': P_i_mask,
                'P_eff_mask': P_eff_mask,
                'litter':   float(m(litter))   if extensions else 0.0,
                'turnover': float(m(turnover)) if extensions else 0.0,
                'C_total': m(CO2) + m(bio) / P['Y_B'] + (m(W) if extensions else 0.0),
                'P_total': (m(P_i) + m(P_plant) + m(P_fungus)
                            + P['f_org'] * m(W)) if extensions else 0.0,
            }
            for k in keys: hist[k].append(row[k])
            if fout: w.writerow([row[k] for k in keys])

        if step % 1000 == 0:
            print(f"[{'EXT' if extensions else 'RED'}] {step}/{N_STEPS} "
                  f"CO2={m(CO2):.3e} bio={m(bio):.4f} "
                  f"P_i={m(P_i) if extensions else 0.0:.3e}")

    if fout: fout.close()

    # A2 check : P_plant physic (stock ≥ 0)
    if extensions:
        min_Pp = float(np.min(P_plant.value))
        if min_Pp < -1e-12:
            print(f"[A2-WARN] min(P_plant) = {min_Pp:.3e} < 0 (structural drift)")
        else:
            print(f"[A2-OK]   min(P_plant) = {min_Pp:.3e}")

    summary = {
        'CO2_start': hist['CO2'][0], 'CO2_end': hist['CO2'][-1],
        'biomass_start': hist['biomass'][0], 'biomass_end': hist['biomass'][-1],
        'C_total_start': hist['C_total'][0], 'C_total_end': hist['C_total'][-1],
        'P_total_start': hist['P_total'][0], 'P_total_end': hist['P_total'][-1],
        'R_hyd_total': float(np.trapezoid(hist['R_hyd'], hist['time_h'])),
        'R_dec_total': float(np.trapezoid(hist['R_dec'], hist['time_h'])),
        'transfer_total': float(np.trapezoid(hist['transfer'], hist['time_h'])),
    }
    return hist, summary
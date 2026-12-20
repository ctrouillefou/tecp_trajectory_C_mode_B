#!/usr/bin/env python3
# =====================================================================
# load_params_v10_5d.py (v3)
# - Load base A params from params_real_A.json
# - Overlay V10.5d params from params_v10_5d.json
# - Apply C2 overrides (exact policy of ~/ds3/run_simulation.py, user-provided):
#     Pmax          = P_base['Pmax'] * 2.0
#     R_maint       = P_base['R_maint'] / 1.0        (no-op)
#     gamma         = cfg.GAMMA = 0.002              (no-op vs json)
#     transp_coeff  = P_base['uptake_coeff'] * 0.9   (override json)
#     evap_coeff    = P_base['evap_coeff'] / 10.0    (override json)
# - Apply mode validation (v1.4 refactor)
# =====================================================================
import json, os

BASE_A = os.path.join(os.path.dirname(__file__), 'params_real_A.json')
PHOS = os.path.join(os.path.dirname(__file__), 'params_v10_5d.json')


def load():
    with open(BASE_A) as f: P_base = json.load(f)
    with open(PHOS) as f: P_phos = json.load(f)
    guard = P_phos.pop('_c2_guard')
    P_phos = {k: v for k, v in P_phos.items() if not k.startswith('_')}

    y_b_disk = P_base.get('Y_B')
    y_b_forced = guard['Y_B']
    print(f"[params] Y_B on disk = {y_b_disk} -> forced to {y_b_forced}")
    if y_b_disk is not None and abs(y_b_disk - y_b_forced) > 1e-12:
        print(f"[params] WARNING: Y_B={y_b_disk} overridden")

    P = {**P_base, **P_phos}

    # --- Guard overrides ---
    P['Y_B'] = y_b_forced
    P['S_INIT'] = guard['S_INIT']

    # --- C2 overrides (exact policy from ~/ds3/run_simulation.py) ---
    P['Pmax'] = P_base['Pmax'] * guard['Pmax_factor']       # ×2
    P['R_maint'] = P_base['R_maint'] / guard['R_maint_div']  # ÷1 (no-op)
    P['gamma'] = 0.002
    P['k_CO2'] = guard['k_CO2']  # = 1e-3, forced like A's test_porte1bis_matter.py
    P['transpiration_coeff'] = P_base['uptake_coeff'] * 0.9
    P['evap_coeff'] = P_base['evap_coeff'] / 10.0

    # --- mode validation (v1.4 refactor) ---
    P['mode'] = guard.get('mode', 'C')
    if P['mode'] not in ('A', 'C', 'B'):
        raise ValueError(f"Invalid mode={P['mode']!r}, must be 'A', 'C', or 'B'")
    print(f"[params] mode         = {P['mode']!r}")

    # --- Assertions ---
    assert abs(P['Y_B'] - 1.0) < 1e-12, f"Y_B={P['Y_B']} ≠ 1.0"
    assert abs(P['f_P'] - P['f_org']) < 1e-12, f"f_P={P['f_P']} ≠ f_org={P['f_org']}"
    assert abs(P['S_INIT'] - 1e-5) < 1e-15, f"S_INIT={P['S_INIT']} ≠ 1e-5"
    assert abs(P['Pmax'] - 5.555555555555556e-06) < 1e-15, \
        f"Pmax={P['Pmax']} ≠ 5.5556e-6 (C2 requires Pmax×2)"

    print(f"[params] Pmax         = {P['Pmax']:.6e}  (base×2)")
    print(f"[params] transpiration= {P['transpiration_coeff']:.6e}  (uptake×0.9)")
    print(f"[params] evap         = {P['evap_coeff']:.6e}  (json÷10)")
    return P
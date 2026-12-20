#!/usr/bin/env python3
# =====================================================================
# test_activation_B_3j.py — Mode B activation test (step 6, VM1)
#
# NOT a rescue test. bio_ratio > 1.2 is reserved for 30-64j runs.
#
# Two scenarios (all else equal except P_i0):
#   deficiency (P_i0=3.1e-5) : sigma_P -> 1, S rises, transfer > 0
#   reference  (P_i0=3.1e-3) : sigma_P -> ~0, S ~k_basal, transfer ~0
#
# PASS criteria (8 checks, all must hold):
#   1. All states finite (no NaN/inf)
#   2. Deficiency: sigma_P.min > 0.99  (P_i << K_crit)
#   3. Reference : sigma_P.max < 1e-2  (P_i >> K_crit, discriminates)
#   4. Deficiency: S(3j) / S(0) > 10   (signal activated)
#   5. Deficiency: transfer(3j) > 1e-15 (coupling active)
#   6. Transfer discrimination: defi.end / ref.end > 1e3
#   7. Deficiency: bio(3j) / bio(0) > 0.5 (no biological collapse)
#   8. Reference : bio(3j) / bio(0) > 0.5
#
# Output structure:
#   test_B_activation/test_B_activation_summary.json
#   test_B_activation/test_B_activation_deficiency/
#   test_B_activation/test_B_activation_reference/
# =====================================================================
import os, json, sys
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS = 3
SCENARIOS = {
    'deficiency': {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1},
    'reference':  {'P_i0': 3.1e-3, 'W0': 0.3, 'M0': 0.1},
}

OUT_DIR     = 'test_B_activation'
OUT_SUMMARY = f'{OUT_DIR}/test_B_activation_summary.json'
OUT_DEFI    = f'{OUT_DIR}/test_B_activation_deficiency'
OUT_REF     = f'{OUT_DIR}/test_B_activation_reference'
OUT_PATHS   = {'deficiency': OUT_DEFI, 'reference': OUT_REF}


def analyse(hist, summary, P, scen_name):
    t = np.array(hist['time_h']) * 3600.0
    keys_for_finite = ['CO2', 'O2', 'biomass', 'S', 'sigma_P',
                       'transfer', 'P_i', 'P_plant', 'P_fungus']
    all_finite = all(
        np.all(np.isfinite(np.array(hist[k])))
        for k in keys_for_finite if k in hist
    )
    sigma_P = np.array(hist['sigma_P'])
    S_arr   = np.array(hist['S'])
    tr_arr  = np.array(hist['transfer'])
    bio_arr = np.array(hist['biomass'])
    P_fung  = np.array(hist['P_fungus'])

    S_init = float(S_arr[0]);  S_end = float(S_arr[-1])
    tr_end = float(tr_arr[-1])
    bio_ratio = float(bio_arr[-1] / bio_arr[0]) if bio_arr[0] > 0 else float('nan')

    Kcrit = P['k_crit_P']; n_S = P['n_hill']; Km_S = P['Km']
    H_S_end = (S_end**n_S / (Km_S**n_S + S_end**n_S + 1e-8)) if S_end > 0 else 0.0

    P_i_in_mask = SCENARIOS[scen_name]['P_i0']
    sigma_expected_t0 = 1.0 / (1.0 + (P_i_in_mask / Kcrit)**P['n_crit_P'])
    sigma_actual_t0 = float(sigma_P[0])

    return {
        'scenario': scen_name,
        'scen_params': SCENARIOS[scen_name],
        'mode': 'B',
        'n_records': len(t),
        'all_finite': bool(all_finite),
        'sigma_P': {
            'min': float(sigma_P.min()),
            'max': float(sigma_P.max()),
            't0':  sigma_actual_t0,
            'expected_t0': float(sigma_expected_t0),
        },
        'S': {
            'init': S_init, 'end': S_end,
            'ratio': (S_end / S_init) if S_init > 0 else float('inf'),
        },
        'H_S_end': float(H_S_end),
        'transfer': {
            'end': tr_end,
            'max': float(tr_arr.max()),
            'cumulated': float(np.trapezoid(tr_arr, t)),
        },
        'P_fungus': {
            'init': float(P_fung[0]), 'end': float(P_fung[-1]),
            'max': float(P_fung.max()),
        },
        'biomass': {
            'init': float(bio_arr[0]), 'end': float(bio_arr[-1]),
            'ratio': bio_ratio,
        },
        'P_plant_min':  float(min(hist['P_plant'])),
        'P_fungus_min': float(min(hist['P_fungus'])),
        'P_total_drift': {
            'start': summary['P_total_start'], 'end': summary['P_total_end'],
            'rel': abs(summary['P_total_end'] - summary['P_total_start'])
                   / max(abs(summary['P_total_start']), 1e-30),
        },
    }


def verdict(defi, ref):
    checks = {
        'all_finite':              defi['all_finite'] and ref['all_finite'],
        'sigma_P_defi_high':       defi['sigma_P']['min'] > 0.99,
        'sigma_P_ref_low':         ref['sigma_P']['max']  < 1e-2,
        'S_defi_rises':            defi['S']['ratio'] > 10.0,
        'transfer_defi_active':    defi['transfer']['end'] > 1e-15,
        'transfer_discriminated': (defi['transfer']['end'] /
                           max(ref['transfer']['end'], 1e-30)) > 1e3,
        'bio_defi_ok':             defi['biomass']['ratio'] > 0.5,
        'bio_ref_ok':              ref['biomass']['ratio']  > 0.5,
    }
    return checks, all(checks.values())


def main():
    P = load()
    P['mode'] = 'B'
    # Pre-flight: mode B prerequisites
    assert P.get('mode') in ('A', 'C', 'B'), f"mode={P.get('mode')!r} invalid"
    assert 'k_crit_P' in P and 'n_crit_P' in P, "k_crit_P/n_crit_P missing"
    from biology import compute_stress_P  # noqa: F401
    print(f"[preflight] mode={P['mode']}  k_crit_P={P['k_crit_P']:.3e}  "
          f"n_crit_P={P['n_crit_P']}")

    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    os.makedirs(OUT_DIR, exist_ok=True)

    results = {}
    for name, scen in SCENARIOS.items():
        out = OUT_PATHS[name]
        print(f"\n=== SCENARIO: {name}  {scen} ===")
        hist, summary = run_simulation(P, scen, mesh, masks,
                                       DURATION_DAYS=DURATION_DAYS,
                                       RECORD_STEP=1, extensions=True,
                                       output_dir=out)
        results[name] = analyse(hist, summary, P, name)

    checks, overall = verdict(results['deficiency'], results['reference'])
    final = {'checks': checks, 'overall_pass': overall, 'scenarios': results}
    with open(OUT_SUMMARY, 'w') as f:
        json.dump(final, f, indent=2)

    print("\n=== ACTIVATION VERDICT ===")
    for k, v in checks.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\nOVERALL: {'PASS' if overall else 'FAIL'}")

    d, r = results['deficiency'], results['reference']
    print(f"\n  sigma_P  defi: t0={d['sigma_P']['t0']:.3e} "
          f"(expected {d['sigma_P']['expected_t0']:.3e}), "
          f"min={d['sigma_P']['min']:.3e}")
    print(f"  sigma_P  ref : t0={r['sigma_P']['t0']:.3e} "
          f"(expected {r['sigma_P']['expected_t0']:.3e}), "
          f"max={r['sigma_P']['max']:.3e}")
    print(f"  S  defi: {d['S']['init']:.3e} -> {d['S']['end']:.3e} "
          f"(ratio {d['S']['ratio']:.2f}), H(S)={d['H_S_end']:.3e}")
    print(f"  S  ref : {r['S']['init']:.3e} -> {r['S']['end']:.3e} "
          f"(ratio {r['S']['ratio']:.2f}), H(S)={r['H_S_end']:.3e}")
    print(f"  transfer defi: end={d['transfer']['end']:.3e}  "
          f"cumul={d['transfer']['cumulated']:.3e}")
    print(f"  transfer ref : end={r['transfer']['end']:.3e}  "
          f"cumul={r['transfer']['cumulated']:.3e}")
    print(f"  bio ratio defi: {d['biomass']['ratio']:.4f}  "
          f"ref: {r['biomass']['ratio']:.4f}")
    print(f"  P_total drift: defi={d['P_total_drift']['rel']:.3e}  "
          f"ref={r['P_total_drift']['rel']:.3e}")

    sys.exit(0 if overall else 1)


if __name__ == '__main__':
    main()

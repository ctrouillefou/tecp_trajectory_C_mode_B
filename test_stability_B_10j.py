#!/usr/bin/env python3
# =====================================================================
# test_stability_B_10j.py — Mode B closed-loop stability (VM2)
#
# Monitor S, transfer, bio for oscillations and divergence.
# Mode B, deficiency. RECORD_STEP=1 (7200 records, fine resolution).
# PASS criteria:
#   - all states finite
#   - bio does not crash (bio_10j/bio_0 > 0.5)
#   - S rises smoothly (< 10% sign flips in dS/dt)
#   - bio evolves smoothly (< 10% sign flips in dbio/dt)
#   - S_max stays bounded (< 1.0, no divergence)
# =====================================================================
import os, json
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

DURATION_DAYS = 10
SCEN = {'P_i0': 3.1e-5, 'W0': 0.3, 'M0': 0.1}
RECORD_STEP = 1


def analyse(hist):
    bio = np.array(hist['biomass'])
    S = np.array(hist['S'])
    transfer = np.array(hist['transfer'])
    P_fungus = np.array(hist['P_fungus'])
    checks = {}
    for k in ['biomass', 'S', 'P_i', 'P_plant', 'P_fungus', 'transfer', 'sigma_P']:
        arr = np.array(hist[k])
        checks[f'finite_{k}'] = bool(np.all(np.isfinite(arr)))
    # Smoothness (oscillation detection)
    dS = np.diff(S); dbio = np.diff(bio)
    sc_S = int(np.sum(np.diff(np.sign(dS)) != 0))
    sc_bio = int(np.sum(np.diff(np.sign(dbio)) != 0))
    checks['S_smooth']   = sc_S   < len(dS) // 10
    checks['bio_smooth'] = sc_bio < len(dbio) // 10
    checks['bio_no_crash'] = bool(bio[-1] > 0.5 * bio[0])
    checks['S_bounded']    = bool(S.max() < 1.0)
    return {
        'checks': checks,
        'overall_pass': all(checks.values()),
        'bio': {'t0': float(bio[0]), 't10j': float(bio[-1]),
                'ratio': float(bio[-1]/bio[0])},
        'S':   {'t0': float(S[0]), 't10j': float(S[-1]),
                'max': float(S.max()), 'sign_changes_dS': sc_S},
        'transfer': {'t0': float(transfer[0]), 't10j': float(transfer[-1]),
                     'max': float(transfer.max())},
        'P_fungus': {'t0': float(P_fungus[0]), 't10j': float(P_fungus[-1])},
        'bio_sign_changes': sc_bio,
    }


def main():
    P = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})
    out = 'stability_B_10j'
    print(f"=== Stability B 10j (mode B, deficiency) ===")
    hist, summary = run_simulation(P, SCEN, mesh, masks,
                                    DURATION_DAYS=DURATION_DAYS,
                                    RECORD_STEP=RECORD_STEP,
                                    extensions=True, mode='B',
                                    output_dir=out)
    r = analyse(hist)
    with open(os.path.join(out, 'stability_summary.json'), 'w') as f:
        json.dump(r, f, indent=2)
    print(f"\nOVERALL: {'PASS' if r['overall_pass'] else 'FAIL'}")
    for k, v in r['checks'].items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  bio:   {r['bio']['t0']:.4e} -> {r['bio']['t10j']:.4e}  "
          f"ratio={r['bio']['ratio']:.4f}")
    print(f"  S:     {r['S']['t0']:.3e} -> {r['S']['t10j']:.3e}  "
          f"max={r['S']['max']:.3e}  dS_sign_flips={r['S']['sign_changes_dS']}")
    print(f"  transfer: {r['transfer']['t0']:.3e} -> {r['transfer']['t10j']:.3e}")
    print(f"  P_fungus: {r['P_fungus']['t0']:.3e} -> {r['P_fungus']['t10j']:.3e}")


if __name__ == '__main__':
    main()
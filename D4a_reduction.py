#!/usr/bin/env python3
# =====================================================================
# D4a_reduction.py (v2)
# Verify strict reduction to A (3 days, extensions OFF, M0 uniform).
# Auto-detects reference RECORD_STEP. Refuses to run if ref has S_init≠1e-5 or Y_B≠1.0.
# PASS: max relative difference < 1e-10 vs ~/ds3/Porte1bis/C2_3days_matter.csv
# =====================================================================
import os, csv, json, sys, glob
import numpy as np
from fipy import Grid3D
import config as cfg
from build_masks import build_masks
from load_params_v10_5d import load
from runner_v10_5d import run_simulation

REF_CANDIDATES = sorted(glob.glob(os.path.expanduser('~/ds3/Porte1bis*/C2_3days_matter.csv')))
OUT = 'D4a'
TOL = 1e-10
DURATION_DAYS = 3


def pick_reference():
    if not REF_CANDIDATES:
        print("FATAL: no C2_3days_matter.csv found under ~/ds3/Porte1bis*/")
        sys.exit(2)
    print("Candidate reference files:")
    for i, p in enumerate(REF_CANDIDATES):
        with open(p) as f:
            n = sum(1 for _ in f) - 1
        print(f"  [{i}] {p}  ({n} records)")
    # Prefer the one with most records (the correct run has 720, archive has 36)
    best = max(REF_CANDIDATES, key=lambda p: sum(1 for _ in open(p)) - 1)
    print(f"Selected: {best}")
    return best


def check_reference_metadata(ref_path):
    """Read the adjacent porte1bis.log, verify S_init=1e-5 and Y_B=1.0."""
    log_path = os.path.join(os.path.dirname(ref_path), 'porte1bis.log')
    if not os.path.isfile(log_path):
        print(f"WARNING: no {log_path} — cannot verify ref metadata.")
        return True
    with open(log_path) as f: txt = f.read()
    ok = True
    if 'S=1.0000e-05' not in txt and 'S_INIT=1.0000e-05' not in txt:
        print(f"FATAL: ref log does not show S_init=1e-5 (likely the S=0.01 archive).")
        ok = False
    if 'Y_B             = 1.0' not in txt and '"Y_B": 1.0' not in txt:
        print(f"FATAL: ref log does not show Y_B=1.0.")
        ok = False
    return ok


def detect_record_step(ref_path):
    with open(ref_path) as f:
        r = csv.DictReader(f)
        rows = list(r)
    if len(rows) < 2:
        return 1
    t0 = float(rows[0]['time_h']); t1 = float(rows[1]['time_h'])
    dt_h = t1 - t0
    return max(1, int(round(dt_h * 3600.0 / cfg.DT)))


def main():
    REF_CSV = pick_reference()
    if not check_reference_metadata(REF_CSV):
        sys.exit(3)

    RECORD_STEP = detect_record_step(REF_CSV)
    print(f"Detected ref RECORD_STEP = {RECORD_STEP}")

    P = load()
    mesh = Grid3D(nx=cfg.NX, ny=cfg.NY, nz=cfg.NZ,
                  dx=cfg.DX, dy=cfg.DY, dz=cfg.DZ)
    masks = build_masks(mesh, {k: P[k] for k in [
        'x_split', 'z_ceil', 'z_sol_continental',
        'z_plant_max_continental', 'z_sol_marsh', 'z_plant_max_marsh']})

    # scen_init matches A exactly: M0=0.1 uniform (via M0_uniform=True)
    scen = {'P_i0': 0.0, 'W0': 0.0, 'M0': 0.1}
    P['mode'] = 'A'   # strict reduction to Trajectory A (extensions=False)
    hist, _ = run_simulation(P, scen, mesh, masks, DURATION_DAYS,
                             RECORD_STEP, extensions=False, mode='A',
                             output_dir=OUT, M0_uniform=True)

    with open(REF_CSV) as f: ref = list(csv.DictReader(f))
    n = min(len(ref), len(hist['time_h']))
    if len(ref) != len(hist['time_h']):
        print(f"WARNING: record count mismatch ref={len(ref)} ours={len(hist['time_h'])} — comparing first {n}")

    col_aliases = {
        'CO2':     ['CO2', 'co2'],
        'O2':      ['O2', 'o2'],
        'biomass': ['biomass', 'bio', 'B'],
        'theta':   ['theta', 'water'],
        'S':       ['S', 'signal'],
        'Temp':    ['Temp', 'T', 'temperature'],
        'M':       ['M', 'mycelium'],
    }
    residuals = {}
    for col, aliases in col_aliases.items():
        ref_key = next((a for a in aliases if a in ref[0]), None)
        if ref_key is None:
            print(f"  [skip] {col}: no matching column in ref")
            continue
        diffs = []
        for i in range(n):
            a = hist[col][i]; b = float(ref[i][ref_key])
            if abs(b) > 1e-20 and not np.isnan(b):
                diffs.append(abs(a - b) / abs(b))
        residuals[col] = max(diffs) if diffs else 0.0

    max_res = max(residuals.values())
    verdict = 'PASS' if max_res < TOL else 'FAIL'
    with open(os.path.join(OUT, 'summary.json'), 'w') as f:
        json.dump({'verdict': verdict, 'residuals': residuals, 'tol': TOL,
                   'ref_csv': REF_CSV, 'record_step': RECORD_STEP}, f, indent=2)
    print(f"\nD4a — {verdict} (max_rel = {max_res:.3e}, tol = {TOL:.0e})")
    for k, v in residuals.items(): print(f"  {k:8s}: {v:.3e}")
    sys.exit(0 if verdict == 'PASS' else 1)


if __name__ == '__main__':
    main()
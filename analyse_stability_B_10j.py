#!/usr/bin/env python3
# =====================================================================
# analyse_stability_B_10j.py — post-hoc analysis of existing CSV
#
# Reads stability_B_10j/timeseries.csv (already produced, 2400 records)
# and produces stability_summary.json (fixed: no np.bool_ leak).
# =====================================================================
import os, csv, json
import numpy as np

CSV = 'stability_B_10j/timeseries.csv'
OUT = 'stability_B_10j/stability_summary.json'


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    keys = rows[0].keys()
    return {k: np.array([float(r[k]) for r in rows]) for k in keys if k not in ('mode', 'stress_law')}


def analyse(hist):
    bio = hist['biomass']
    S = hist['S']
    transfer = hist['transfer']
    P_fungus = hist['P_fungus']

    checks = {}
    for k in ['biomass', 'S', 'P_i', 'P_plant', 'P_fungus',
              'transfer', 'sigma_P']:
        arr = hist[k]
        checks[f'finite_{k}'] = bool(np.all(np.isfinite(arr)))

    dS = np.diff(S)
    dbio = np.diff(bio)
    sc_S = int(np.sum(np.diff(np.sign(dS)) != 0))
    sc_bio = int(np.sum(np.diff(np.sign(dbio)) != 0))
    checks['S_smooth']     = bool(sc_S   < len(dS)   // 10)
    checks['bio_smooth']   = bool(sc_bio < len(dbio) // 10)
    checks['bio_no_crash'] = bool(bio[-1] > 0.5 * bio[0])
    checks['S_bounded']    = bool(S.max() < 1.0)

    return {
        'checks': checks,
        'overall_pass': bool(all(checks.values())),
        'bio': {
            't0': float(bio[0]), 't10j': float(bio[-1]),
            'ratio': float(bio[-1] / bio[0]),
            'sign_changes_dbio': sc_bio,
        },
        'S': {
            't0': float(S[0]), 't10j': float(S[-1]),
            'max': float(S.max()),
            'sign_changes_dS': sc_S,
        },
        'transfer': {
            't0': float(transfer[0]), 't10j': float(transfer[-1]),
            'max': float(transfer.max()),
        },
        'P_fungus': {
            't0': float(P_fungus[0]), 't10j': float(P_fungus[-1]),
        },
    }


def main():
    hist = load_csv(CSV)
    r = analyse(hist)
    with open(OUT, 'w') as f:
        json.dump(r, f, indent=2)
    print(f"OVERALL: {'PASS' if r['overall_pass'] else 'FAIL'}")
    for k, v in r['checks'].items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"\n  bio:     {r['bio']['t0']:.4e} -> {r['bio']['t10j']:.4e}  "
          f"ratio={r['bio']['ratio']:.4f}  dbio_flips={r['bio']['sign_changes_dbio']}")
    print(f"  S:       {r['S']['t0']:.3e} -> {r['S']['t10j']:.3e}  "
          f"max={r['S']['max']:.3e}  dS_flips={r['S']['sign_changes_dS']}")
    print(f"  transfer: {r['transfer']['t0']:.3e} -> {r['transfer']['t10j']:.3e}")
    print(f"  P_fungus: {r['P_fungus']['t0']:.3e} -> {r['P_fungus']['t10j']:.3e}")


if __name__ == '__main__':
    main()
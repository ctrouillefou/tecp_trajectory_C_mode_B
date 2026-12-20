#!/usr/bin/env python3
# =====================================================================
# decompose_bio_budget.py — décompose Δbio en 6 contributions additives
#
# Uses the identity (from build_bio_eq):
#   d(bio)/dt = Y_B·photo − resp + coop + Y_W·(R_dec + R_hyd/f_org)
#               − litter − turnover
# Therefore:
#   Δbio = ∫Y_B·photo − ∫resp + ∫coop + ∫Y_W·(R_dec + R_hyd/f_org)
#          − ∫litter − ∫turnover
#
# The KEY question: does Y_W·(R_dec + R_hyd/f_org) dominate the M0 effect,
# or does photo (via P_eff → P_lim) dominate? This decides the article title.
# =====================================================================
import csv, json
import numpy as np

Y_B   = 1.0
Y_W   = 0.30
f_org = 0.01


def load_csv(path):
    with open(path) as f:
        rows = list(csv.DictReader(f))
    return {
        k: np.array([float(r[k]) for r in rows])
        for k in rows[0].keys() if k not in ('mode', 'stress_law')
    }


def decompose(path, label):
    h = load_csv(path)
    t = h['time_h'] * 3600.0
    return {
        'label': label,
        'delta_bio':        float(h['biomass'][-1] - h['biomass'][0]),
        'src_photo':        float(Y_B * np.trapezoid(h['P_photo'], t)),
        'src_resp':         float(-np.trapezoid(h['R_plant'], t)),
        'src_coop':         float(np.trapezoid(h['C_coop'], t)),
        'src_W_dec_direct': float(Y_W * np.trapezoid(h['R_dec'] + h['R_hyd']/f_org, t)),
        'src_litter':       float(-np.trapezoid(h['litter'], t)),
        'src_turnover':     float(-np.trapezoid(h['turnover'], t)),
    }


def diff_contribution(a, b, what='B_minus_A'):
    """Effect of M0 (C1−C0) or of Hill (B1−C1)."""
    keys = ['delta_bio', 'src_photo', 'src_resp', 'src_coop',
            'src_W_dec_direct', 'src_litter', 'src_turnover']
    return {k: a[k] - b[k] for k in keys}


def closure_check(r):
    expected = (r['src_photo'] + r['src_resp'] + r['src_coop']
                + r['src_W_dec_direct'] + r['src_litter'] + r['src_turnover'])
    return r['delta_bio'] - expected


def main():
    scenarios = {
        'C0': 'plan_2x2_30j/C0/timeseries.csv',
        'C1': 'plan_2x2_30j/C1/timeseries.csv',
        'B0': 'plan_2x2_30j/B0/timeseries.csv',
        'B1': 'plan_2x2_30j/B1/timeseries.csv',
    }
    raw = {k: decompose(p, k) for k, p in scenarios.items()}

    print("\n=== Raw Δbio decomposition (30 days, per scenario) ===")
    hdr = ['scenario', 'Δbio', 'photo', 'resp', 'coop', 'W_dec_direct',
           'litter', 'turnover', 'closure']
    print('  ' + ' | '.join(f'{h:>12s}' for h in hdr))
    for k, r in raw.items():
        print(f"  {k:>8s} | " + ' | '.join(
            f"{v:>12.4e}" for v in [r['delta_bio'], r['src_photo'],
            r['src_resp'], r['src_coop'], r['src_W_dec_direct'],
            r['src_litter'], r['src_turnover']]
        ) + f" | {closure_check(r):>12.2e}")

    # Effect of M0 (C1 − C0): the ×2.29 amplitude
    m0_effect = diff_contribution(raw['C1'], raw['C0'])
    # Effect of Hill (B1 − C1): the ×1.122 amplitude
    hill_effect = diff_contribution(raw['B1'], raw['C1'])

    def w_dec_share(effect):
        return effect['src_W_dec_direct'] / effect['delta_bio'] if abs(effect['delta_bio']) > 0 else float('nan')

    def photo_share(effect):
        return effect['src_photo'] / effect['delta_bio'] if abs(effect['delta_bio']) > 0 else float('nan')

    print("\n=== Effect of M0 (C1 − C0) ===")
    for k, v in m0_effect.items():
        print(f"  {k:>20s}: {v:>14.4e}")
    print(f"\n  Share of M0 effect: W_dec_direct = {w_dec_share(m0_effect):+.1%}, "
          f"photo = {photo_share(m0_effect):+.1%}")

    print("\n=== Effect of Hill (B1 − C1) ===")
    for k, v in hill_effect.items():
        print(f"  {k:>20s}: {v:>14.4e}")
    print(f"\n  Share of Hill effect: W_dec_direct = {w_dec_share(hill_effect):+.1%}, "
          f"photo = {photo_share(hill_effect):+.1%}, "
          f"coop = {hill_effect['src_coop']/hill_effect['delta_bio']:+.1%}")

    # Verdict for title
    w_dec_share_m0 = abs(w_dec_share(m0_effect))
    if w_dec_share_m0 > 0.30:
        verdict = "Y_W·R_dec_direct > 30% of M0 effect → 'organic-matter recycling' mandatory (not 'phosphorus')"
    elif w_dec_share_m0 > 0.10:
        verdict = "Y_W·R_dec_direct 10-30% → 'nutrient recycling' recommended over 'phosphorus'"
    else:
        verdict = "Y_W·R_dec_direct < 10% → 'phosphorus recycling' defensible"
    print(f"\n=== TITLE VERDICT ===\n  {verdict}")

    with open('decompose_bio_budget.json', 'w') as f:
        json.dump({'raw': raw, 'm0_effect': m0_effect, 'hill_effect': hill_effect,
                   'verdict': verdict}, f, indent=2)


if __name__ == '__main__':
    main()
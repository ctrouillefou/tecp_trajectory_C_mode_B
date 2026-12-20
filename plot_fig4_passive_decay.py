#!/usr/bin/env python3
# Fig. 4 : décroissance passive — sigma_P(B1) vs contre-épreuve sigma_cf(C1)
# Usage : python3 plot_fig4_passive_decay.py [--dir cf_C1B1_30j]
import os, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

K_CRIT, N = 3.1e-4, 6

def hill(p):
    return 1.0 / (1.0 + (np.asarray(p) / K_CRIT) ** N)

def t05(t, s):
    d = s - 0.5
    idx = np.where(np.diff(np.sign(d)) != 0)[0]
    if not len(idx):
        return np.nan
    i = int(idx[0])
    return float(t[i] + (0.5 - d[i]) * (t[i+1] - t[i]) / (d[i+1] - d[i]))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default='cf_C1B1_30j')
    ap.add_argument('--out', default='figures/fig4_passive_decay')
    a = ap.parse_args()
    c1 = pd.read_csv(os.path.join(a.dir, 'C1', 'timeseries.csv'))
    b1 = pd.read_csv(os.path.join(a.dir, 'B1', 'timeseries.csv'))
    t = c1['time_h']
    sig_cf = hill(c1['P_i_mask'])
    sig_b1 = b1['sigma_P']
    tc, tb = t05(t, sig_cf), t05(t, sig_b1)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(t, sig_b1, '#2ca02c', lw=1.5, label='B1 (controller on)')
    axes[0].plot(t, sig_cf, 'k--', lw=1.5, label='counterfactual (C1 P_i)')
    axes[0].axhline(0.5, color='gray', lw=0.8, ls=':')
    for x, lab in [(tb, 'B1'), (tc, 'cf')]:
        axes[0].axvline(x, color='gray', lw=0.8)
    axes[0].set_xlabel('time (h)'); axes[0].set_ylabel('sigma_P')
    axes[0].set_title(f'50% crossing: B1 {tb:.1f} h, cf {tc:.1f} h '
                      f'(delta {abs(tb-tc):.1f} h)')
    axes[0].legend(fontsize=8)
    axes[1].plot(t, c1['P_i_mask'], 'k--', lw=1.5, label='C1 (mask mean)')
    axes[1].plot(t, b1['P_i_mask'], '#2ca02c', lw=1.5, label='B1 (mask mean)')
    axes[1].axhline(K_CRIT, color='red', lw=1, label=f'K_crit = {K_CRIT:.1e}')
    axes[1].set_xlabel('time (h)'); axes[1].set_ylabel('P_i (uptake mask)')
    axes[1].set_title(f'P_i(30d): {c1["P_i_mask"].iloc[-1]:.3e} (C1) vs '
                      f'{b1["P_i_mask"].iloc[-1]:.3e} (B1)  (+0.7 %)')
    axes[1].legend(fontsize=8)
    fig.suptitle('Passive decay of the stress signal', fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    print(f't05 B1={tb:.2f} h  cf={tc:.2f} h  delta={abs(tb-tc):.2f} h ; '
          f'sigma(30d) B1={sig_b1.iloc[-1]:.4f}  cf={sig_cf[-1]:.4f}')

if __name__ == '__main__':
    main()

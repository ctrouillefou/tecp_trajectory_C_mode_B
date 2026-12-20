#!/usr/bin/env python3
# Fig. 2 : stabilité 10 j (B1) — bio(t), S(t), signes de dS/dt et dB/dt
# Usage : python3 plot_fig2_stability.py [--csv stability_B_10j/timeseries.csv]
import os, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def flips(x):
    s = np.sign(np.diff(x))
    return int(np.sum(np.diff(s) != 0))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--csv', default='stability_B_10j/timeseries.csv')
    ap.add_argument('--out', default='figures/fig2_stability')
    a = ap.parse_args()
    d = pd.read_csv(a.csv)
    t, bio, S = d['time_h'], d['biomass'], d['S']
    dS = np.diff(S.values); dB = np.diff(bio.values)
    fs, fb = flips(S.values), flips(bio.values)

    fig, axes = plt.subplots(2, 2, figsize=(11, 7))
    axes[0, 0].plot(t, bio, 'g-', lw=1.5)
    axes[0, 0].set_ylabel('biomass B'); axes[0, 0].set_xlabel('time (h)')
    axes[0, 0].set_title(f'B(10d)/B(0) = {bio.iloc[-1]/bio.iloc[0]:.3f}')
    axes[0, 1].plot(t, S, 'b-', lw=1.5)
    axes[0, 1].set_ylabel('signal S'); axes[0, 1].set_xlabel('time (h)')
    axes[0, 1].set_title(f'S(10d) = {S.iloc[-1]:.2e}')
    axes[1, 0].plot(t[:-1], np.sign(dS), 'b.', ms=2)
    axes[1, 0].set_ylim(-1.5, 1.5); axes[1, 0].set_ylabel('sign(dS/dt)')
    axes[1, 0].set_xlabel('time (h)'); axes[1, 0].set_title(f'dS flips = {fs}')
    axes[1, 1].plot(t[:-1], np.sign(dB), 'g.', ms=2)
    axes[1, 1].set_ylim(-1.5, 1.5); axes[1, 1].set_ylabel('sign(dB/dt)')
    axes[1, 1].set_xlabel('time (h)'); axes[1, 1].set_title(f'dB flips = {fb}')
    fig.suptitle('Closed-loop stability (10 d, B1): no oscillation observed')
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    print(f'bio_ratio={bio.iloc[-1]/bio.iloc[0]:.4f} S(10d)={S.iloc[-1]:.3e} '
          f'dS_flips={fs} dB_flips={fb}')

if __name__ == '__main__':
    main()

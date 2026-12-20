#!/usr/bin/env python3
# Fig. 3 : 2x2 — bio(t) pour C0/C1/B0/B1 + waterfall des 6 canaux
# Usage : python3 plot_fig3_2x2.py [--dir plan_2x2_30j] [--dec decompose_bio_budget.json]
import os, argparse, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CH = ['src_photo', 'src_resp', 'src_coop', 'src_W_dec_direct',
      'src_litter', 'src_turnover']
CHLAB = ['photo', 'resp', 'coop', 'direct', 'litter', 'turnover']
COL = {'C0': '#999999', 'C1': '#1f77b4', 'B0': '#d62728', 'B1': '#2ca02c'}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dir', default='plan_2x2_30j')
    ap.add_argument('--dec', default='decompose_bio_budget.json')
    ap.add_argument('--out', default='figures/fig3_2x2')
    a = ap.parse_args()

    fig = plt.figure(figsize=(12, 5))
    ax1 = fig.add_subplot(1, 2, 1)
    for sc in ['C0', 'C1', 'B0', 'B1']:
        p = os.path.join(a.dir, sc, 'timeseries.csv')
        d = pd.read_csv(p)
        ax1.plot(d['time_h'], d['biomass'], color=COL[sc], lw=1.5, label=sc)
    ax1.set_xlabel('time (h)'); ax1.set_ylabel('biomass B')
    ax1.set_title('30-day trajectories')
    ax1.legend(loc='best', fontsize=8)

    with open(a.dec) as f:
        dec = json.load(f)
    ax2 = fig.add_subplot(1, 2, 2)
    x = np.arange(len(CH))
    for gi, (grp, col) in enumerate([('m0_effect', '#1f77b4'),
                                     ('hill_effect', '#2ca02c')]):
        vals = [dec[grp][c] for c in CH]
        ax2.bar(x + 0.35 * gi, vals, width=0.3, color=col,
                label=f'{grp} (net {dec[grp]["delta_bio"]:+.1e})')
    ax2.set_xticks(x + 0.17); ax2.set_xticklabels(CHLAB, fontsize=7, rotation=25)
    ax2.set_ylabel('channel contribution'); ax2.legend(fontsize=8)
    ax2.set_title('Six-channel decomposition')
    fig.suptitle('2x2 design: B1/C1 = 1.122, B1/B0 = 2.240, C1/C0 = 2.287, '
                 'I = 0.98', fontsize=11)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    for sc in ['C0', 'C1', 'B0', 'B1']:
        d = pd.read_csv(os.path.join(a.dir, sc, 'timeseries.csv'))
        print(f'{sc}: bio_ratio={d["biomass"].iloc[-1]/d["biomass"].iloc[0]:.4f}')

if __name__ == '__main__':
    main()

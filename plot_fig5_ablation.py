#!/usr/bin/env python3
# Fig. 5 : ablation causale — échelle des runs + réconciliation comptabilité
# Usage : python3 plot_fig5_ablation.py [--json ablation_30j/ablation_summary.json]
import os, argparse, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', default='ablation_30j/ablation_summary.json')
    ap.add_argument('--out', default='figures/fig5_ablation')
    a = ap.parse_args()
    with open(a.json) as f:
        res = json.load(f)
    r = {k: v['bio_ratio'] for k, v in res.items()}

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    order1 = ['C1_ref', 'bothOff', 'coopOff', 'transferOff', 'B1_ref']
    vals1 = [0.5607, r['B1_bothOff'], r['B1_coopOff'],
             r['B1_transferOff'], 0.6290]
    axes[0].bar(order1, vals1, color='#1f77b4', width=0.55)
    axes[0].set_ylabel('bio_ratio (30 d)'); axes[0].set_ylim(0.5, 0.68)
    axes[0].set_title('High M0 ladder: coop 82-83 %, transfer 14-15 %, '
                      'S->M 3 %')
    for i, v in enumerate(vals1):
        axes[0].text(i, v + 0.004, f'{v:.3f}', ha='center', fontsize=7)
    order0 = ['C0_ref', 'B0_coopOff', 'B0_ref']
    vals0 = [0.2452, r['B0_coopOff'], 0.2807]
    axes[1].bar(order0, vals0, color='#2ca02c', width=0.55)
    axes[1].set_ylabel('bio_ratio (30 d)'); axes[1].set_ylim(0.2, 0.32)
    axes[1].set_title('Low M0 ladder: coop 92.7 %')
    for i, v in enumerate(vals0):
        axes[1].text(i, v + 0.005, f'{v:.3f}', ha='center', fontsize=7)
    fig.suptitle('Causal ablation of the mode-B gain', fontsize=12)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    print('bio_ratio:', json.dumps(r, indent=2))

if __name__ == '__main__':
    main()

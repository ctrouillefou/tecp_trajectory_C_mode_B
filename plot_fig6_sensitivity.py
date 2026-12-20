#!/usr/bin/env python3
# Fig. 6 : sensibilités unifactorielles — gain B1/C1 vs gamma, K_crit, P_i0
# Usage : python3 plot_fig6_sensitivity.py [--json sens3_30j/sens3_summary.json]
import os, argparse, json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

REF = 0.5607291016787933

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--json', default='sens3_30j/sens3_summary.json')
    ap.add_argument('--out', default='figures/fig6_sensitivity')
    a = ap.parse_args()
    with open(a.json) as f:
        r = json.load(f)

    def gain(name, ref_ratio=REF):
        return 100.0 * (r[name]['bio_ratio'] / ref_ratio - 1.0)

    figs = [
        ('gamma', [('gamma_x0.50', 0.001), ('REF', 0.002), ('gamma_x2.00', 0.004)],
         'cooperation gain gamma', REF),
        ('K_crit', [('Kcrit_x0.50', 1.55e-4), ('REF', 3.1e-4), ('Kcrit_x2.00', 6.2e-4)],
         'stress threshold K_crit', REF),
        ('P_i0', [('Pi0_severe_B1', 1e-5), ('REF', 3.1e-5), ('Pi0_mild_B1', 1e-4)],
         'initial P_i0', REF),
    ]
    ref_ratios = {'P_i0': {1e-5: r['Pi0_severe_C1']['bio_ratio'],
                           3.1e-5: REF, 1e-4: r['Pi0_mild_C1']['bio_ratio']}}
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    for ax, (pname, pts, xlab, _) in zip(axes, figs):
        xs, ys, ss = [], [], []
        for tag, x in pts:
            if tag == 'REF':
                y = 12.2
            else:
                rr = ref_ratios.get(pname, {}).get(x, REF)
                y = 100.0 * (r[tag]['bio_ratio'] / rr - 1.0)
            xs.append(x); ys.append(y)
            ss.append(r[tag]['sigma_P_t30j'] if tag != 'REF' else 0.1069)
        ax.plot(xs, ys, 'o-', color='#1f77b4', lw=1.5)
        for x, y, s in zip(xs, ys, ss):
            ax.annotate(f'{y:.1f} %\nσ={s:.2f}',
                        xy=(x, y),
                        xytext=(0, 6),
                        textcoords='offset points',
                        ha='center', va='bottom', fontsize=7)
        ax.margins(y=0.25)
        ax.set_xlabel(xlab); ax.set_ylabel('gain B1/C1 (%)')
        ax.axhline(12.2, color='gray', ls=':', lw=0.8)
        if pname == 'gamma':
            ax.set_xscale('log', base=2)
        else:
            ax.set_xscale('log')
    fig.suptitle('One-factor sensitivities: positive but parameter-dependent '
                 'gain', fontsize=11)
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    for pname, pts, xlab, _ in figs:
        print(pname, ':', ', '.join(
            f'{t}={100.0*(r[t]["bio_ratio"]/(ref_ratios.get(pname, {}).get(x, REF))-1.0):.1f}%'
            if t != 'REF' else 'REF=+12.2%' for t, x in pts))

if __name__ == '__main__':
    main()

#!/usr/bin/env python3
# Fig. 1 : discrimination du contrôleur (test 3 j, deficiency vs reference)
# Usage : python3 plot_fig1_activation.py --defi <csv> --ref <csv>
import os, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

KM = 0.01

def hill(S):
    return S**2 / (KM**2 + S**2)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--defi', required=True,
                    help='CSV deficiency (ex. test_B_activation/deficiency/timeseries.csv)')
    ap.add_argument('--ref', required=True,
                    help='CSV reference (ex. test_B_activation/reference/timeseries.csv)')
    ap.add_argument('--out', default='figures/fig1_activation')
    a = ap.parse_args()
    d = pd.read_csv(a.defi); r = pd.read_csv(a.ref)

    sd, sr = float(d['sigma_P'].iloc[-1]), float(r['sigma_P'].iloc[-1])
    Sd, Sr = float(d['S'].iloc[-1]), float(r['S'].iloc[-1])
    hd, hr = hill(Sd), hill(Sr)
    td, tr = float(d['transfer'].iloc[-1]), float(r['transfer'].iloc[-1])
    bd = float(d['biomass'].iloc[-1] / d['biomass'].iloc[0])
    br = float(r['biomass'].iloc[-1] / r['biomass'].iloc[0])

    panels = [('sigma_P', sd, sr), ('S', Sd, Sr),
              ('H(S)', hd, hr), ('transfer', td, tr)]
    fig, axes = plt.subplots(1, 4, figsize=(14, 3.6))
    for ax, (name, vd, vr) in zip(axes, panels):
        ax.bar(['deficiency', 'reference'], [max(vd, 1e-30), max(vr, 1e-30)],
               color=['#b22222', '#4682b4'], width=0.55)
        ax.set_yscale('log'); ax.set_ylabel(name); ax.margins(y=0.25)
        ax.set_title(f'ratio = {vd / max(vr, 1e-30):.2e}')
        for i, v in enumerate([vd, vr]):
            ax.text(i, max(v, 1e-30) * 1.6, f'{v:.2e}', ha='center', fontsize=8)
    fig.suptitle(f'Controller discrimination (3 d).  bio(3d): '
                 f'defi {bd:.3f} vs ref {br:.3f}')
    fig.tight_layout()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    fig.savefig(a.out + '.png', dpi=300); fig.savefig(a.out + '.pdf')
    print(f'sigma_P {sd:.3e}/{sr:.3e} ; S {Sd:.3e}/{Sr:.3e} ; '
          f'H(S) {hd:.3e}/{hr:.3e} ; transfer {td:.3e}/{tr:.3e} ; '
          f'bio {bd:.3f}/{br:.3f}')

if __name__ == '__main__':
    main()

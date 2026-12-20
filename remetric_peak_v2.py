#!/usr/bin/env python3
# remetric_peak_v2.py — pic CO2 interpolé (parabole 3 points), 12^3 vs 17^3
# Lancer depuis ~/tecp/trajectory_A_corrected/
# 17^3 : mapping label->dir depuis sensitivity.log (audit_timeseries.csv)
# 12^3 : glob TrajA_C2_12cubed_30d_crew_0.100_{label}_*/audit_timeseries.csv
import os, re, sys, glob
import numpy as np
import pandas as pd

LABELS = ['baseline', 'Pmax_x0.80', 'Pmax_x1.20', 'Y_B_x0.80']
LOG = 'sensitivity.log'

def peak_interp(t_h, CO2):
    i = int(np.argmax(CO2))
    lo, hi = max(0, i - 1), min(len(CO2) - 1, i + 1)
    if hi - lo < 2:
        return float(t_h[i]), float(CO2[i])
    a = np.polyfit(t_h[lo:hi + 1], CO2[lo:hi + 1], 2)
    tp = float(-a[1] / (2.0 * a[0]))
    return tp, float(np.polyval(a, tp))

def load_csv(path):
    d = pd.read_csv(path)
    return np.asarray(d['time_h']), np.asarray(d['CO2'])

if not os.path.exists(LOG):
    sys.exit(f'Missing {LOG}')
log = open(LOG).read()
labels = re.findall(r'\[\d+/\d+\]\s+(\S+)', log)
dirs   = re.findall(r'Results saved in:\s+(\S+)', log)
pairs  = dict(zip(labels, dirs))
print(f'[17^3] {len(pairs)} runs mappés depuis {LOG}')

rows = []
for lab in LABELS:
    d17 = pairs.get(lab)
    if d17 is None or not os.path.isdir(d17):
        print(f'WARN {lab}: dir 17^3 introuvable'); continue
    p17 = os.path.join(d17, 'audit_timeseries.csv')
    if not os.path.exists(p17):
        print(f'WARN {lab}: {p17} absent'); continue
    t17, c17 = load_csv(p17)
    cand12 = sorted(glob.glob(
        f'TrajA_C2_12cubed_30d_crew_0.100_{lab}_*/audit_timeseries.csv'))
    if not cand12:
        print(f'WARN {lab}: aucun CSV 12^3'); continue
    t12, c12 = load_csv(cand12[-1])
    tp17, cp17 = peak_interp(t17, c17)
    tp12, cp12 = peak_interp(t12, c12)
    rows.append((lab, tp12, tp17, 100.0 * (tp12 - tp17) / tp17,
                 cp12, cp17, 100.0 * (cp12 - cp17) / cp17))

print(f"{'label':<12}{'tp12_h':>9}{'tp17_h':>9}{'d_tp%':>9}"
      f"{'cmax12':>12}{'cmax17':>12}{'d_cmax%':>9}")
for r in rows:
    print(f"{r[0]:<12}{r[1]:9.2f}{r[2]:9.2f}{r[3]:9.2f}"
          f"{r[4]:12.4e}{r[5]:12.4e}{r[6]:9.2f}")

m = max(abs(r[3]) for r in rows)
verdict = 'PASS' if m < 2 else ('WARN' if m < 5 else 'ALARM')
print(f"\nVERDICT (pic interpolé) : {verdict} — max |d_tp| = {m:.2f} %")
pd.DataFrame(rows, columns=['label', 'tp12_h', 'tp17_h', 'd_tp_pct',
                            'cmax12', 'cmax17', 'd_cmax_pct']).to_csv(
    'remetric_peak_v2.csv', index=False)

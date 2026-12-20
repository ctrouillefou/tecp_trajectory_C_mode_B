#!/usr/bin/env python3
# d4b_modeB_carbon.py — Etape 0 : bilan carbone mode B (post-hoc, aucun run)
# Lit plan_2x2_30j/B1/timeseries.csv ; verifie dC_total/dt = Q_crew + C_coop.
import os, json
import numpy as np
from load_params_v10_5d import load

CSV = os.environ.get('B1_CSV', 'plan_2x2_30j/B1/timeseries.csv')
P = load()
Q_crew = 0.85 * P['O2_cons'] * 0.10          # s^-1, constant

def col(name):
    return np.asarray(hist[name])
import pandas as pd
hist = pd.read_csv(CSV)
t_s = col('time_h') * 3600.0
C_total = col('C_total'); C_coop = col('C_coop')

drift = float(C_total[-1] - C_total[0])
int_Q = Q_crew * (t_s[-1] - t_s[0])
int_coop = float(np.trapezoid(C_coop, t_s))
expected = int_Q + int_coop
residual = drift - expected
rel = abs(residual) / max(abs(expected), 1e-30)
apparent_if_coop_excluded = drift - int_Q     # residu apparent sans C_coop

print(f"drift C_total(30j)          = {drift:+.6e}")
print(f"int Q_crew                  = {int_Q:+.6e}")
print(f"int C_coop                 = {int_coop:+.6e}")
print(f"expected drift (Q+C_coop)   = {expected:+.6e}")
print(f"residual                    = {residual:+.6e}   rel = {rel:.4%}")
print(f"apparent residual w/o C_coop = {apparent_if_coop_excluded:+.6e} "
      f"({apparent_if_coop_excluded/abs(C_total[0]):.2%} of C_total(0))")
with open('d4b_modeB_summary.json', 'w') as f:
    json.dump(dict(drift=drift, int_Q=int_Q, int_coop=int_coop,
                   expected=expected, residual=residual,
                   rel_residual=rel,
                   apparent_no_coop=apparent_if_coop_excluded), f, indent=2)

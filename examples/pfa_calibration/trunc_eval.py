#!/usr/bin/python3
"""Truncated PFA layers (wall instead of the closed part) against the calibrated full layer and the IBM reference."""
import numpy as np
from scipy.interpolate import CubicSpline
R = np.load('ref.npz'); ka = 0.118942
def stat(d):
    s = np.loadtxt(d + '/stat.dat'); k = np.argsort(s[:, 0]); y, U = s[k, 0], s[k, 1]; U = 0.5*(U + U[::-1]); n = len(y)//2 + 1; return y[:n], U[:n]
ys, Us = stat('smooth'); zp = np.linspace(40, 150, 200); sm = CubicSpline(ys*180, Us)(zp)
print(f'IBM fine: dU+ {(sm - np.interp(zp, R["fine_rough_d"]*180, R["fine_rough_U"])).mean():.2f}')
for d in ('pfa_fit0vm2', 'pfa_fit0cvm2', 'pfa_trunc', 'pfa_trunc2', 'pfa_trunc_slip'):
    try: y, U = stat(d); c = np.load(d + '/case.npz')
    except Exception: print(d, ': not finished'); continue
    H = float(c['H']); off = float(c['off']) if 'off' in c else float(c['kavg']); z = y*H - off
    print(f'{d:13s}: dU+ {(sm - CubicSpline(z*180, U)(zp)).mean():.2f}   U+ at 0.1, 0.3, 0.5, 1.0 k_avg above the melt-down plane: ' + ' '.join(f'{float(CubicSpline(z, U)(q*ka)):.2f}' for q in (0.1, 0.3, 0.5, 1.0)) + f'   wall {off*180:.1f} wall units below the plane')
print('IBM fine      :          U+ at the same heights: ' + ' '.join(f'{np.interp(q*ka, R["fine_rough_d"], R["fine_rough_U"]):.2f}' for q in (0.1, 0.3, 0.5, 1.0)))

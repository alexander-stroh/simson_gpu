#!/usr/bin/python3
"""PFA functions fitted to the immersed-boundary run (fine CaNS run) instead of the geometry.
Step 0:  fit.py init <out.txt>
   drag per unit volume of the reference from its mean momentum balance, f(d) = 1 + d/dz(nu dU/dz - <u'w'>) (>0),
   B = c_D s_f/2 from the geometry (coeff.txt, c_D = 1.5) limited to B U^2 <= 0.8 f, A = (f - B U^2)/U; where the reference
   velocity is below UMIN (the closed part of the layer) A = ABIG.
Step n:  fit.py iter <previous coefficient file> <previous run dir> <out.txt> [relax=1]
   A_new = A (U_pfa/U_ref)^relax where U_ref > UMIN (too slow -> less resistance), B scaled the same way (since fit4).
Columns of the files: d (above the roughness base), A, B in reference units (u_tau/delta, 1/delta)."""
import sys
import numpy as np
R = np.load('ref.npz'); H, ka, kmax, nu = 1.118942, 0.118942, 0.22544, 1/180.
UMIN, ABIG = 0.03, 10000*nu/ka**2
dr = R['fine_rough_d'] + ka; Ur = R['fine_rough_U']; uw = R['fine_rough_uw']
d = np.linspace(0, 1.25*kmax, 126)
def smooth(q, n=3): return np.convolve(np.pad(q, n, mode='edge'), np.ones(2*n + 1)/(2*n + 1), 'valid')
if sys.argv[1] == 'init':
    tau = nu*np.gradient(Ur, dr) - uw; f = np.maximum(1 + np.gradient(tau, dr), 0.0); f = np.interp(d, dr, smooth(f, 1)); U = np.interp(d, dr, Ur)
    c = np.loadtxt('coeff.txt'); B = np.interp(d, c[:, 0], c[:, 6], right=0.0)
    B = np.minimum(B, 0.8*f/np.maximum(U, 1e-9)**2); A = np.where(U > UMIN, (f - B*U**2)/np.maximum(U, 1e-9), ABIG); A = np.clip(A, 0, ABIG)
    A[d > kmax*1.05] = 0; B[d > kmax*1.05] = 0
    print(f'drag of the layer per unit area {np.trapz(f, d):.3f}; peak f {f.max():.1f} at d/k_avg = {d[f.argmax()]/ka:.2f}')
else:
    c = np.loadtxt(sys.argv[2]); A, B = c[:, 1].copy(), c[:, 2].copy(); relax = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    s = np.loadtxt(sys.argv[3] + '/stat.dat'); k = np.argsort(s[:, 0]); y = s[k, 0]*H; Up = 0.5*(s[k, 1] + s[k, 1][::-1]); Up = np.interp(d, y, Up); U = np.interp(d, dr, Ur)
    m = (U > UMIN) & (A < ABIG); r = np.clip(Up/np.maximum(U, 1e-9), 0.5, 2.0)**relax; A[m] *= smooth(r, 1)[m]; B[m] *= smooth(r, 1)[m]   # B too: it carries most of the drag near the crests
    lay = (d > 0.8*ka) & (d < 1.2*kmax); print(f'previous run {sys.argv[3]}: rms (U_pfa - U_ref) in the layer {np.sqrt(np.mean((Up - U)[lay]**2)):.3f}, max {np.abs(Up - U)[lay].max():.3f} u_tau')
np.savetxt(sys.argv[-1] if sys.argv[1] == 'init' else sys.argv[4], np.c_[d, A, B], fmt='%.6e', header='d  A  B (reference units)')

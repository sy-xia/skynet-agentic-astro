"""Final SN 2026ahvu analysis from the fixed-ensemble light curve:
linear decline rates per band (weighted LSQ), colour evolution, I-band trend,
and figure. Usage: python sn_final.py <ensemble_lightcurve.csv> <out_prefix>"""
import sys, json, numpy as np
from astropy.table import Table
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
L = Table.read(sys.argv[1]); pre = sys.argv[2]
T0 = 61346.18  # discovery MJD (ATLAS)
res = {}
for f in 'BVRI':
    s = L[L['filter'] == f]
    x = s['mjd'] - s['mjd'].mean(); w = 1 / s['emag'] ** 2
    A = np.vstack([np.ones_like(x), x]).T; W = np.diag(w)
    cov = np.linalg.inv(A.T @ W @ A); p = cov @ A.T @ W @ s['mag']
    chi2 = float(np.sum(w * (s['mag'] - A @ p) ** 2)); dof = len(s) - 2
    scale = max(1.0, np.sqrt(chi2 / dof)) if dof > 0 else 1.0
    res[f] = dict(n_epochs=len(s), slope_mag_per_day=round(float(p[1]), 4), slope_err=round(float(np.sqrt(cov[1, 1]) * scale), 4),
                  chi2=round(chi2, 2), dof=dof, mjd_range=[float(s['mjd'].min()), float(s['mjd'].max())])
col = {}
eps = sorted(set(L['epoch']))
for ep in eps:
    d = {r['filter']: r for r in L[L['epoch'] == ep]}
    c = {}
    for a, b in (('B', 'V'), ('V', 'R'), ('V', 'I'), ('R', 'I')):
        if a in d and b in d: c[f'{a}-{b}'] = [round(float(d[a]['mag'] - d[b]['mag']), 4), round(float(np.hypot(d[a]['emag'], d[b]['emag'])), 4)]
    col[int(ep)] = dict(mjd=float(np.mean([r['mjd'] for r in d.values()])), **c)
bv = [(v['mjd'], *v['B-V']) for v in col.values() if 'B-V' in v]
bvx = np.array([b[0] for b in bv]); bvy = np.array([b[1] for b in bv]); bve = np.array([b[2] for b in bv])
wb = 1 / bve ** 2; A = np.vstack([np.ones_like(bvx), bvx - bvx.mean()]).T
cv = np.linalg.inv(A.T @ np.diag(wb) @ A); pb = cv @ A.T @ np.diag(wb) @ bvy
res['B-V_slope_mag_per_day'] = [round(float(pb[1]), 4), round(float(np.sqrt(cv[1, 1])), 4)]
res['colours'] = col
I = res['I']; res['I_brightening_significance_sigma'] = round(-I['slope_mag_per_day'] / I['slope_err'], 2)
json.dump(res, open(f'{pre}_final.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'colours'}, indent=1)); print(json.dumps(col, indent=1))
# figure
fig, ax = plt.subplots(1, 2, figsize=(12, 4.8))
off = dict(B=1.0, V=0.5, R=0.0, I=-0.5); cc = dict(B='C0', V='C2', R='C3', I='C1')
for f in 'BVRI':
    s = L[L['filter'] == f]; t = s['mjd'] - T0
    ax[0].errorbar(t, s['mag'] + off[f], s['emag'], fmt='o', c=cc[f], ms=6, capsize=2,
                   label=f"{f}{off[f]:+.1f}  ({res[f]['slope_mag_per_day']:+.3f}±{res[f]['slope_err']:.3f} mag/d)")
    xx = np.linspace(t.min() - 0.2, t.max() + 0.2, 10); ww = 1 / s['emag'] ** 2
    tbar = np.average(t, weights=ww); mbar = np.average(s['mag'], weights=ww)
    ax[0].plot(xx, mbar + res[f]['slope_mag_per_day'] * (xx - tbar) + off[f], c=cc[f], lw=0.8, alpha=0.6)
ax[0].invert_yaxis(); ax[0].set_xlabel('days since discovery (MJD 61346.18)'); ax[0].set_ylabel('mag + offset')
ax[0].set_title('SN 2026ahvu — PROMPT-MO-1 (0.41 m), fixed-ensemble photometry'); ax[0].legend(fontsize=8, loc='center right')
for key, mk, c in (('B-V', 'o', 'k'), ('V-I', 's', 'C1'), ('V-R', '^', 'C3')):
    pts = [(v['mjd'] - T0, *v[key]) for v in col.values() if key in v]
    if pts: p = np.array(pts); ax[1].errorbar(p[:, 0], p[:, 1], p[:, 2], fmt=mk + '-', c=c, label=key, capsize=2)
ax[1].set_xlabel('days since discovery'); ax[1].set_ylabel('colour (mag, not dereddened)'); ax[1].legend(); ax[1].set_title('Colour evolution')
fig.tight_layout(); fig.savefig(f'{pre}_final_lightcurve.png', dpi=130)

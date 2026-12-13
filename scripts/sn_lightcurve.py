"""Combine per-frame SN 2026ahvu photometry into per-epoch BVRI magnitudes.
Quality cuts: FWHM < 6", comparison-star ZP scatter < 0.05 mag, >= 6 comparison stars.
Epoch value = inverse-variance mean of the surviving frames; error = max(formal, half the frame spread).
Usage: python sn_lightcurve.py <out_prefix> <frames_csv...>"""
import sys, numpy as np
from astropy.table import Table, vstack
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
pre, files = sys.argv[1], sys.argv[2:]
t = vstack([Table.read(f) for f in files])
t['epoch'] = np.round(t['mjd'] - 0.3).astype(int)   # group by night
ok = (t['fwhm_arcsec'] < 6) & (t['zp_scatter'] < 0.05) & (t['n_comp'] >= 6)
t['used'] = ok
rows = []
for ep in np.unique(t['epoch']):
    for f in 'BVRI':
        s = t[(t['epoch'] == ep) & (t['filter'] == f) & ok]
        if len(s) == 0: continue
        w = 1 / s['emag'] ** 2; m = np.sum(w * s['mag']) / w.sum(); e = 1 / np.sqrt(w.sum())
        if len(s) > 1: e = max(e, 0.5 * (s['mag'].max() - s['mag'].min()))
        rows.append(dict(epoch=int(ep), filter=f, mjd=round(float(np.mean(s['mjd'])), 4), mag=round(float(m), 4), emag=round(float(e), 4), n_frames=len(s)))
lc = Table(rows); lc.write(f'{pre}_lightcurve.csv', overwrite=True); t.write(f'{pre}_allframes.csv', overwrite=True)
print(lc)
# colours per epoch
for ep in np.unique(lc['epoch']):
    d = {r['filter']: (r['mag'], r['emag']) for r in lc[lc['epoch'] == ep]}
    if 'B' in d and 'V' in d: print(ep, 'B-V = %.3f +- %.3f' % (d['B'][0] - d['V'][0], np.hypot(d['B'][1], d['V'][1])),
                                     ' V-I = %.3f' % (d['V'][0] - d['I'][0]) if 'I' in d else '')
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
off = dict(B=1.0, V=0.5, R=0.0, I=-0.5); col = dict(B='C0', V='C2', R='C3', I='C1')
for f in 'BVRI':
    s = lc[lc['filter'] == f]
    ax[0].errorbar(s['mjd'] - 61346.18, s['mag'] + off[f], s['emag'], fmt='o-', c=col[f], label=f'{f}{off[f]:+.1f}')
ax[0].invert_yaxis(); ax[0].set_xlabel('days since discovery (MJD 61346.18)'); ax[0].set_ylabel('mag (offset)'); ax[0].legend(); ax[0].set_title('SN 2026ahvu — PROMPT-MO-1 BVRI')
for ep in np.unique(lc['epoch']):
    d = {r['filter']: r for r in lc[lc['epoch'] == ep]}
    if 'B' in d and 'V' in d:
        ax[1].errorbar(d['V']['mjd'] - 61346.18, d['B']['mag'] - d['V']['mag'], np.hypot(d['B']['emag'], d['V']['emag']), fmt='o', c='k', label='B−V' if ep == lc['epoch'][0] else None)
    if 'V' in d and 'I' in d:
        ax[1].errorbar(d['V']['mjd'] - 61346.18, d['V']['mag'] - d['I']['mag'], np.hypot(d['V']['emag'], d['I']['emag']), fmt='s', c='C1', label='V−I' if ep == lc['epoch'][0] else None)
ax[1].set_xlabel('days since discovery'); ax[1].set_ylabel('colour (mag)'); ax[1].legend(); ax[1].set_title('Colour evolution')
fig.tight_layout(); fig.savefig(f'{pre}_lightcurve.png', dpi=120)

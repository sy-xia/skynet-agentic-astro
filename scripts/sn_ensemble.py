"""Fixed-ensemble differential photometry for SN 2026ahvu.
For each filter, the comparison ensemble = Gaia GSPC stars measured (S/N>25, unsaturated)
in >= 75% of the frames that pass the image-quality cut (FWHM < 6"). Per frame:
ZP = weighted mean of (std - inst) over the ensemble members present, after
3-sigma clipping of stars whose per-frame residual deviates from that star's
mean residual (i.e. star-by-star differential, not absolute). Frames with
ensemble-residual rms > 0.05 mag are flagged as non-photometric.
Usage: python sn_ensemble.py <out_prefix> <frames_csv...>"""
import sys, json, numpy as np
from astropy.table import Table, vstack
pre, files = sys.argv[1], sys.argv[2:]
fr = vstack([Table.read(f) for f in files]); cp = vstack([Table.read(f.replace('.csv', '_comps.csv')) for f in files])
good_img = set(fr['file'][fr['fwhm_arcsec'] < 6])
out = []; ens_info = {}
for filt in 'BVRI':
    F = fr[(fr['filter'] == filt)]
    C = cp[(cp['filter'] == filt) & (cp['source_id'] > 0) & (cp['einst'] < 0.04)]
    gfiles = [f for f in F['file'] if f in good_img]
    cnt = {}
    for sid, f in zip(C['source_id'], C['file']):
        if f in gfiles: cnt[sid] = cnt.get(sid, 0) + 1
    ens = [s for s, n in cnt.items() if n >= 0.75 * len(gfiles)]
    # per-star mean offset (std - inst) over all good frames -> remove colour/aperture terms star by star
    resid = {}
    for f in gfiles:
        c = C[(C['file'] == f) & np.isin(C['source_id'], ens)]
        for sid, d in zip(c['source_id'], c['std'] - c['inst']): resid.setdefault(sid, []).append(d)
    starmean = {s: np.median(v) for s, v in resid.items()}
    ens_info[filt] = dict(n_ensemble=len(ens), n_good_frames=len(gfiles))
    for row in F:
        f = row['file']; c = C[(C['file'] == f) & np.isin(C['source_id'], ens)]
        if len(c) < 3: continue
        # differential ZP: frame offset relative to each star's mean offset
        dzs = np.array([(d - starmean[s]) for s, d in zip(c['source_id'], c['std'] - c['inst'])])
        w = 1 / np.array(c['einst']) ** 2; keep = np.ones(len(dzs), bool)
        for _ in range(4):
            m = np.sum(w[keep] * dzs[keep]) / w[keep].sum(); rms = np.std(dzs[keep]); keep = np.abs(dzs - m) < max(3 * rms, 0.03)
        zp_rel = np.sum(w[keep] * dzs[keep]) / w[keep].sum(); rms = float(np.std(dzs[keep])); ezp = rms / np.sqrt(keep.sum())
        # absolute anchor: median over ensemble of each star's mean offset
        zp = float(np.median(list(starmean.values())) + zp_rel)
        sn = cp[(cp['file'] == f) & (cp['source_id'] == -1)][0]
        mag = sn['inst'] + zp; emag = float(np.hypot(sn['einst'], ezp))
        out.append(dict(file=f, filter=filt, mjd=float(row['mjd']), mag=round(float(mag), 4), emag=round(emag, 4), zp=round(zp, 4),
                        ens_rms=round(rms, 4), n_ens=int(keep.sum()), fwhm=float(row['fwhm_arcsec']),
                        photometric=bool(rms < 0.05 and f in good_img)))
T = Table(out); T.write(f'{pre}_ensemble_frames.csv', overwrite=True)
# per-epoch combination
T['epoch'] = np.round(T['mjd'] - 0.3).astype(int); rows = []
for ep in np.unique(T['epoch']):
    for f in 'BVRI':
        s = T[(T['epoch'] == ep) & (T['filter'] == f) & T['photometric']]
        if len(s) == 0: continue
        w = 1 / s['emag'] ** 2; m = np.sum(w * s['mag']) / w.sum(); e = 1 / np.sqrt(w.sum())
        if len(s) > 1: e = max(e, 0.5 * abs(s['mag'].max() - s['mag'].min()))
        rows.append(dict(epoch=int(ep), filter=f, mjd=round(float(np.mean(s['mjd'])), 4), mag=round(float(m), 4), emag=round(float(e), 4), n_frames=len(s)))
L = Table(rows); L.write(f'{pre}_ensemble_lightcurve.csv', overwrite=True)
print(ens_info); print(T['file', 'filter', 'mag', 'emag', 'ens_rms', 'n_ens', 'photometric']); print(L)
json.dump(ens_info, open(f'{pre}_ensemble_info.json', 'w'))

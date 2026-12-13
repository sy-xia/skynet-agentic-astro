"""NGC 2477 B/V photometry from Skynet PROMPT-MO-1 frames, calibrated to
Gaia DR3 synthetic Johnson photometry (GSPC), with Gaia DR3 astrometric
membership.

Usage: python ngc2477_photometry.py <raw_dir> <gaia_csv> <out_dir>
"""
import sys, glob, json
import numpy as np
import sep
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u

raw, gaia_csv, out = sys.argv[1:4]
SAT = 30000.0          # ADU (peak+sky) above which a star is treated as non-linear
RAP, RIN, ROUT = 8.0, 15.0, 25.0   # px (0.596"/px): aperture 4.8", annulus 9-15"

g = Table.read(gaia_csv)
G = SkyCoord(np.array(g['ra'], float) * u.deg, np.array(g['dec'], float) * u.deg)
gB = np.array(np.ma.filled(g['b_jkc_mag'], np.nan), float)
gV = np.array(np.ma.filled(g['v_jkc_mag'], np.nan), float)

frames = []
for f in sorted(glob.glob(f'{raw}/*.fits')):
    H = fits.getheader(f); d = np.ascontiguousarray(fits.getdata(f).astype(np.float32))
    w = WCS(H)
    bkg = sep.Background(d, bw=64, bh=64, fw=3, fh=3)
    s = d - bkg.back()
    o = sep.extract(s, 3.0, err=bkg.rms(), minarea=6, deblend_cont=0.002)
    o = o[(o['a'] > 0.9) & (o['x'] > RAP) & (o['x'] < d.shape[1] - RAP) & (o['y'] > RAP) & (o['y'] < d.shape[0] - RAP)]
    x, y, _ = sep.winpos(s, o['x'], o['y'], np.full(len(o), 2.9))
    flux, ferr, flag = sep.sum_circle(s, x, y, RAP, err=bkg.rms(), gain=H['GAIN'],
                                      bkgann=(RIN, ROUT))
    ok = flux > 0
    x, y, flux, ferr, peak = x[ok], y[ok], flux[ok], ferr[ok], (o['peak'] + bkg.back()[o['y'].astype(int), o['x'].astype(int)])[ok]
    ra, dec = w.all_pix2world(x, y, 0)
    c = SkyCoord(ra * u.deg, dec * u.deg)
    idx, sep2d, _ = c.match_to_catalog_sky(G)
    m = sep2d < 1.5 * u.arcsec
    # astrometric offset check
    dra = ((c.ra - G[idx].ra) * np.cos(G[idx].dec.rad)).to(u.arcsec).value[m]
    dde = (c.dec - G[idx].dec).to(u.arcsec).value[m]
    inst = -2.5 * np.log10(flux / H['EXPTIME'])
    einst = 1.0857 * ferr / flux
    frames.append(dict(file=f.split('/')[-1], filt=H['FILTER'], exp=H['EXPTIME'], am=H['AIRMASS'],
                       date=H['DATE-OBS'], gidx=np.where(m, idx, -1), inst=inst, einst=einst,
                       sat=peak > SAT, ra=ra, dec=dec,
                       astrom=(float(np.median(dra)), float(np.median(dde)),
                               float(1.4826 * np.median(np.abs(np.hypot(dra - np.median(dra), dde - np.median(dde))))), int(m.sum()))))

# ---- per-frame zero point + common colour term per filter ------------------
# Standard B,V of calibrators come from Gaia synthetic photometry.
log = {}
for filt, std, other in (('B', gB, gV), ('V', gV, gB)):
    rows = []
    for k, fr in enumerate(frames):
        if fr['filt'] != filt: continue
        sel = (fr['gidx'] >= 0) & ~fr['sat'] & (fr['einst'] < 0.02)
        gi = fr['gidx'][sel]
        okc = np.isfinite(gB[gi]) & np.isfinite(gV[gi])
        for j, gj in zip(np.where(sel)[0][okc], gi[okc]):
            rows.append((k, std[gj] - fr['inst'][j], gB[gj] - gV[gj]))
    rows = np.array(rows)
    ks = sorted(set(rows[:, 0].astype(int)))
    # model: (std - inst) = ZP_k + ct*(B-V); iterative 3-sigma clipped least squares
    keep = np.ones(len(rows), bool)
    for it in range(6):
        A = np.zeros((len(rows), len(ks) + 1))
        for n, k in enumerate(ks): A[rows[:, 0] == k, n] = 1
        A[:, -1] = rows[:, 2]
        sol, *_ = np.linalg.lstsq(A[keep], rows[keep, 1], rcond=None)
        res = rows[:, 1] - A @ sol
        sig = 1.4826 * np.median(np.abs(res[keep]))
        keep = np.abs(res) < 3 * sig
    ct = sol[-1]
    cov = np.linalg.inv(A[keep].T @ A[keep]) * sig ** 2
    zps = {k: (sol[n], np.sqrt(cov[n, n])) for n, k in enumerate(ks)}
    for k in ks:
        frames[k]['zp'], frames[k]['ezp'] = zps[k]
        frames[k]['ct'] = ct
    log[filt] = dict(colour_term=round(float(ct), 4), colour_term_err=round(float(np.sqrt(cov[-1, -1])), 4),
                     scatter_mag=round(float(sig), 4), n_cal=int(keep.sum()), n_frames=len(ks),
                     zps={frames[k]['file']: round(float(zps[k][0]), 4) for k in ks})

# ---- combine: per Gaia source, weighted mean over unsaturated frames --------
# (calibrated mag = inst + zp + ct*(B-V)); iterate colour since it enters both.
nG = len(g)
def combine(filt):
    num = np.zeros(nG); den = np.zeros(nG); n = np.zeros(nG, int)
    for fr in frames:
        if fr['filt'] != filt: continue
        sel = (fr['gidx'] >= 0) & ~fr['sat']
        gi = fr['gidx'][sel]; m0 = fr['inst'][sel] + fr['zp']; e = np.hypot(fr['einst'][sel], fr['ezp'])
        np.add.at(num, gi, m0 / e ** 2); np.add.at(den, gi, 1 / e ** 2); np.add.at(n, gi, 1)
    with np.errstate(invalid='ignore', divide='ignore'):
        return num / den, 1 / np.sqrt(den), n
b0, eb, nb = combine('B'); v0, ev, nv = combine('V')
ctB = frames[[f['filt'] for f in frames].index('B')]['ct']; ctV = frames[[f['filt'] for f in frames].index('V')]['ct']
# solve B = b0 + ctB*(B-V), V = v0 + ctV*(B-V)  =>  (B-V)(1-ctB+ctV) = b0-v0
BV = (b0 - v0) / (1 - ctB + ctV)
Bm = b0 + ctB * BV; Vm = v0 + ctV * BV

t = Table()
for c in ('source_id', 'ra', 'dec', 'parallax', 'parallax_error', 'pmra', 'pmra_error', 'pmdec', 'pmdec_error',
          'ruwe', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag', 'b_jkc_mag', 'v_jkc_mag'):
    t[c] = g[c]
t['B'] = Bm; t['eB'] = eb; t['nB'] = nb; t['V'] = Vm; t['eV'] = ev; t['nV'] = nv; t['BV'] = BV
t['eBV'] = np.hypot(eb, ev)
det = np.isfinite(t['B']) & np.isfinite(t['V'])
t = t[det]

# ---- Gaia astrometric membership -----------------------------------------
pmra = np.array(t['pmra'], float); pmde = np.array(t['pmdec'], float); plx = np.array(t['parallax'], float)
ok = np.isfinite(pmra) & np.isfinite(plx) & (np.array(t['ruwe'], float) < 1.4)
# cluster centroid in PM from a robust 2D mode near the known locus, refined by clipped mean
c0 = np.array([-2.4, 0.85])
for it in range(5):
    dpm = np.hypot(pmra - c0[0], pmde - c0[1])
    core = ok & (dpm < 0.4)
    c0 = np.array([np.median(pmra[core]), np.median(pmde[core])])
plx0 = np.median(plx[core])
sig_int = 0.12  # mas/yr intrinsic PM dispersion (≈1 km/s at 1.4 kpc ~0.15 mas/yr)
epm = np.hypot(np.hypot(np.array(t['pmra_error'], float), np.array(t['pmdec_error'], float)), sig_int)
dpm = np.hypot(pmra - c0[0], pmde - c0[1])
member = ok & (dpm < np.maximum(0.35, 3 * epm)) & (np.abs(plx - plx0) < 3 * np.hypot(np.array(t['parallax_error'], float), 0.05))
field = ok & (dpm > 1.5)
t['member'] = member; t['field'] = field; t['dpm'] = dpm

t.write(f'{out}/ngc2477_BV_photometry.csv', overwrite=True)
summary = dict(frames=[dict(file=f['file'], filt=f['filt'], exp=f['exp'], airmass=round(f['am'], 3),
                            astrom_offset_arcsec=[round(f['astrom'][0], 3), round(f['astrom'][1], 3)],
                            astrom_rms_arcsec=round(f['astrom'][2], 3), n_gaia_match=f['astrom'][3],
                            zp=round(float(f['zp']), 4), ezp=round(float(f['ezp']), 4)) for f in frames],
               calibration=log, n_stars_BV=int(len(t)), n_members=int(member.sum()), n_field=int(field.sum()),
               cluster_pm=[round(float(c0[0]), 3), round(float(c0[1]), 3)], cluster_plx_median=round(float(plx0), 4),
               cluster_plx_mean_members=round(float(np.mean(plx[member])), 4),
               cluster_plx_sem_members=round(float(np.std(plx[member]) / np.sqrt(member.sum())), 4))
json.dump(summary, open(f'{out}/ngc2477_photometry_summary.json', 'w'), indent=1)
print(json.dumps({k: v for k, v in summary.items() if k != 'frames'}, indent=1))
for fr in summary['frames']: print(fr)

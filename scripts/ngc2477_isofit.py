"""Isochrone fit to the NGC 2477 (B-V, V) CMD of Gaia-selected members.

Free parameters: log age, [M/H], E(B-V), (m-M)_0 ; A_V = 3.1 E(B-V).
Statistic: sum over members of min(d^2, CAP) where d is the error-scaled
distance in the CMD to the nearest point of the densified isochrone (robust
against binaries / field contaminants). Uncertainties from bootstrap over stars.
The Gaia parallax is NOT used in the fit; it is kept as an independent check.
Usage: python ngc2477_isofit.py <phot_csv> <parsec.dat> <out_dir>
"""
import sys, json
import numpy as np
from scipy.spatial import cKDTree
from astropy.table import Table
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

phot, iso_file, out = sys.argv[1:4]
RV, SC, SV, CAP = 3.1, 0.035, 0.07, 9.0      # colour/mag error floors (mag), cap on d^2
rng = np.random.default_rng(42)

t = Table.read(phot)
asbool = lambda c: (np.array(c).astype(str) == 'True') if np.array(c).dtype.kind in 'US' else np.array(c, bool)
mem = asbool(t['member']) & np.isfinite(t['B']) & np.isfinite(t['V']) & (np.array(t['eBV']) < 0.08) & (np.array(t['V']) < 18.5)
BV = np.array(t['BV'])[mem]; V = np.array(t['V'])[mem]
eBV = np.hypot(np.array(t['eBV'])[mem], SC); eV = np.hypot(np.array(t['eV'])[mem], SV)
print('stars in fit:', mem.sum())

hdr = [l for l in open(iso_file) if l.startswith('# Zini')][0][1:].split()
iso = np.genfromtxt(iso_file, comments='#', names=hdr)
ages = np.unique(np.round(iso['logAge'], 3)); mets = np.unique(np.round(iso['MH'], 2))

def densify(a, m):
    s = iso[(np.round(iso['logAge'], 3) == a) & (np.round(iso['MH'], 2) == m) & (iso['label'] >= 1) & (iso['label'] <= 7)]
    c = s['Bmag'] - s['Vmag']; v = s['Vmag']
    pts = [np.c_[c[:1], v[:1]]]
    for i in range(1, len(s)):
        step = np.hypot((c[i] - c[i - 1]) / SC, (v[i] - v[i - 1]) / SV)
        if step > 15:  # big jump (phase change) -> don't bridge
            pts.append(np.c_[c[i:i + 1], v[i:i + 1]]); continue
        n = max(1, int(np.ceil(step / 0.3)))
        f = np.linspace(0, 1, n + 1)[1:]
        pts.append(np.c_[c[i - 1] + f * (c[i] - c[i - 1]), v[i - 1] + f * (v[i] - v[i - 1])])
    p = np.vstack(pts)
    return p

trees = {}
for a in ages:
    for m in mets:
        p = densify(a, m)
        trees[(a, m)] = (cKDTree(np.c_[p[:, 0] / SC, p[:, 1] / SV]), p)

def cost(a, m, E, DM, idx=None):
    tree, _ = trees[(a, m)]
    c0 = BV - E; v0 = V - DM - RV * E
    if idx is not None: c0, v0, ec, ev = c0[idx], v0[idx], eBV[idx], eV[idx]
    else: ec, ev = eBV, eV
    _, j = tree.query(np.c_[c0 / SC, v0 / SV])
    p = trees[(a, m)][1][j]
    d2 = ((c0 - p[:, 0]) / ec) ** 2 + ((v0 - p[:, 1]) / ev) ** 2
    return np.minimum(d2, CAP).sum()

def grid_fit(Es, DMs, ages_, mets_, idx=None):
    best = (np.inf, None)
    for a in ages_:
        for m in mets_:
            for E in Es:
                for DM in DMs:
                    c = cost(a, m, E, DM, idx)
                    if c < best[0]: best = (c, (a, m, E, DM))
    return best

# coarse then fine
c1, p1 = grid_fit(np.arange(0.10, 0.50, 0.01), np.arange(9.8, 11.8, 0.04), ages, mets)
print('coarse', c1, p1)
Ef = np.arange(p1[2] - 0.04, p1[2] + 0.0401, 0.005); Df = np.arange(p1[3] - 0.15, p1[3] + 0.1501, 0.01)
c2, p2 = grid_fit(Ef, Df, ages, mets)
print('fine', c2, p2)

# cost landscape vs age & metallicity (profiled over E, DM)
prof = {}
for a in ages:
    for m in mets:
        prof[(float(a), float(m))] = grid_fit(Ef, Df, [a], [m])[0]

# bootstrap
boots = []
NBOOT = int(__import__('os').environ.get('NBOOT', 40))
for b in range(NBOOT):
    idx = rng.integers(0, len(V), len(V))
    cb, pb = grid_fit(np.arange(p2[2] - 0.04, p2[2] + 0.0401, 0.01), np.arange(p2[3] - 0.16, p2[3] + 0.1601, 0.02),
                      [a for a in ages if abs(a - p2[0]) <= 0.1001], mets, idx)
    boots.append(pb)
boots = np.array(boots, float)
res = dict(n_stars=int(mem.sum()), best=dict(logAge=float(p2[0]), MH=float(p2[1]), EBV=round(float(p2[2]), 3),
                                             DM0=round(float(p2[3]), 3), AV=round(RV * float(p2[2]), 3),
                                             dist_pc=round(float(10 ** (p2[3] / 5 + 1)), 0)),
           bootstrap_std=dict(logAge=round(float(boots[:, 0].std()), 3), MH=round(float(boots[:, 1].std()), 3),
                              EBV=round(float(boots[:, 2].std()), 3), DM0=round(float(boots[:, 3].std()), 3)),
           bootstrap_median=dict(logAge=float(np.median(boots[:, 0])), MH=float(np.median(boots[:, 1])),
                                 EBV=round(float(np.median(boots[:, 2])), 3), DM0=round(float(np.median(boots[:, 3])), 3)),
           cost_best=round(float(c2), 2),
           profile_age_MH={f'{k[0]:.3f},{k[1]:+.2f}': round(float(v), 1) for k, v in prof.items()})
json.dump(res, open(f'{out}/ngc2477_isofit.json', 'w'), indent=1)
np.save(f'{out}/ngc2477_isofit_boot.npy', boots)
print(json.dumps({k: v for k, v in res.items() if k != 'profile_age_MH'}, indent=1))

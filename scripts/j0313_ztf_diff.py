"""Differential ZTF r photometry of ZTF J0313+5206 against an ensemble of steady stars on the same field/CCD
quadrant (field 777, ccd 3, q 1). Removes per-exposure zero-point errors, so the nightly systematic sigma_sys
can be re-measured and the Dec 16 / Dec 19 dense nights tested without it.
Input: IRSA light curves of 40 Gaia DR4 stars (G 15.5-19) within 3 arcmin (data/ztf/j0313_field/stars) and the target. Output: analysis/j0313_ztf_diff.json."""
import json, numpy as np, pandas as pd
from astropy.time import Time
from scipy.optimize import brentq
RA, DEC = 48.25225, 52.11286
import glob
f = pd.concat([pd.read_csv(x) for x in glob.glob('data/ztf/j0313_field/stars/*.csv') + ['data/ztf/ZTFJ0313+5206_r.csv']])
f = f[(f.mjd > 58180) & (f.mjd < 58880)].drop_duplicates(['oid', 'expid'])
f = f[(f.field == 777) & (f.ccdid.astype(str).isin(['3', '0x3'])) & (f.qid.astype(str).isin(['1', '0x1'])) & (f.catflags == 0)]
sep = f.groupby('oid').apply(lambda d: 3600 * np.hypot((d.ra.median() - RA) * np.cos(np.radians(DEC)), d.dec.median() - DEC), include_groups=False)
toid = sep.idxmin(); O = dict(target_oid=int(toid), target_sep_arcsec=round(float(sep.min()), 2))
ref = (f.mjd > Time('2018-03-01').mjd) & (f.mjd < Time('2019-07-01').mjd)
st = f[ref].groupby('oid').agg(n=('mag', 'size'), med=('mag', 'median'), rms=('mag', lambda m: 1.4826 * np.median(np.abs(m - m.median()))), err=('magerr', 'median'))
comp = st[(st.index != toid) & (st.n >= 100) & (st.med > 15.5) & (st.med < 19.5) & (st.rms < 1.5 * st.err + 0.01)]
O['n_comp'] = int(len(comp)); O['comp_mag_range'] = [round(float(comp.med.min()), 2), round(float(comp.med.max()), 2)]
c = f[f.oid.isin(comp.index)].copy(); c['d'] = c.mag - c.oid.map(comp.med); c['w'] = 1 / (c.magerr**2 + 0.01**2)
zp = c.groupby('expid').apply(lambda d: pd.Series(dict(off=np.average(d.d, weights=d.w), n=len(d))), include_groups=False)
z = f[f.oid == toid].merge(zp, left_on='expid', right_index=True)
z = z[(z.n >= 5) & (z.limitmag >= z.mag + 1.0)].copy()
z['magc'] = z.mag - z.off
r0 = z[(z.mjd > Time('2018-03-01').mjd) & (z.mjd < Time('2019-07-01').mjd)]
for col, nm in (('mag', 'raw'), ('magc', 'diff')):
    m0 = r0[col].median(); z[nm] = 10**(-0.4 * (z[col] - m0))
z['rele'] = z['diff'] * z.magerr * 0.921; z['night'] = np.floor(z.mjd - 0.5)
def wm(d, col):
    w = 1 / d.rele**2; return pd.Series(dict(t0=d.mjd.min(), n=len(d), rel=(d[col] * w).sum() / w.sum(), err=w.sum()**-0.5,
                                             off=d.off.mean()))
def ssys(N):
    g = lambda s: (((N.rel - np.median(N.rel))**2 / (N.err**2 + s**2)).sum() / (len(N) - 1)) - 1
    return 0.0 if g(0) <= 0 else brentq(g, 0, 0.5)
for nm in ('raw', 'diff'):
    N = z.groupby('night').apply(lambda d: wm(d, nm), include_groups=False).reset_index()
    q = N[(N.t0 < Time('2019-07-01').mjd) & (N.t0 > Time('2018-03-01').mjd) & (N.n >= 2)]
    s = ssys(q); O[nm] = dict(sigma_sys=round(s, 4), n_nights=int(len(q)))
    W = N[(N.t0 > Time('2019-12-10').mjd) & (N.t0 < Time('2020-01-10').mjd)]
    O[nm]['nights'] = [dict(t=Time(r.t0, format='mjd').iso[:16], n=int(r.n), rel=round(r.rel, 3), stat=round(r.err, 3),
                           tot=round(float(np.hypot(r.err, s)), 3), zp_off=round(r.off, 3)) for r in W.itertuples()]
json.dump(O, open('analysis/j0313_ztf_diff.json', 'w'), indent=1, default=float); print(json.dumps(O, indent=1, default=float))

# faint comparison stars (r 18.4-19.4): their own nightly systematic and their Dec 16 / Dec 19 levels, to tell a
# generic faint-star systematic (seeing, crowding) from intrinsic low-level variability of the white dwarf
c['night'] = np.floor(c.mjd - 0.5); c['dc'] = c.d - c.expid.map(zp.off)
rows = []
for oid, d in c[c.oid.map(comp.med).between(18.4, 19.4)].groupby('oid'):
    d = d.copy(); d['rel'] = 10**(-0.4 * (d.dc - d.dc[(d.mjd > Time('2018-03-01').mjd) & (d.mjd < Time('2019-07-01').mjd)].median()))
    d['rele'] = d.rel * d.magerr * 0.921
    N = d.groupby('night').apply(lambda x: pd.Series(dict(t0=x.mjd.min(), n=len(x), rel=np.average(x.rel, weights=x.rele**-2),
                                                         err=(x.rele**-2).sum()**-0.5)), include_groups=False)
    q = N[(N.t0 < Time('2019-07-01').mjd) & (N.n >= 2)]
    if len(q) < 10: continue
    g16 = N[(N.t0 > 58833) & (N.t0 < 58834)]; g19 = N[(N.t0 > 58836) & (N.t0 < 58837)]
    rows.append(dict(oid=int(oid), mag=round(float(comp.med[oid]), 2), sigma_sys=round(ssys(q), 4),
                     dec16=round(float(g16.rel.iloc[0]), 3) if len(g16) else None, dec19=round(float(g19.rel.iloc[0]), 3) if len(g19) else None))
R = pd.DataFrame(rows); O['faint_comps'] = dict(n=len(R), sigma_sys_median=round(float(R.sigma_sys.median()), 4),
    sigma_sys_range=[round(float(R.sigma_sys.min()), 4), round(float(R.sigma_sys.max()), 4)],
    dec16=dict(median=round(float(R.dec16.median()), 3), sd=round(float(R.dec16.std()), 3)),
    dec19=dict(median=round(float(R.dec19.median()), 3), sd=round(float(R.dec19.std()), 3)), stars=rows)
json.dump(O, open('analysis/j0313_ztf_diff.json', 'w'), indent=1, default=float); print(json.dumps(O['faint_comps'], indent=1, default=float))

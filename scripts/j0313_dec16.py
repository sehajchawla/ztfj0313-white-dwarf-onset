"""ZTF J0313+5206, 2019 Dec 16 dense r run (51 exposures, 03:33-04:06 UTC): within-run trend, in raw and
differential photometry (ensemble zero point from comparison stars on the same exposures), compared with the
same statistic for every faint comparison star (r 18.4-19.4) on the same exposures, and with the target's
own Dec 19 run. Output analysis/j0313_dec16.json."""
import glob, json, numpy as np, pandas as pd
from astropy.time import Time
f = pd.concat([pd.read_csv(x) for x in glob.glob('data/ztf/j0313_field/stars/*.csv') + ['data/ztf/ZTFJ0313+5206_r.csv']])
f = f[(f.mjd > 58180) & (f.mjd < 58880) & (f.field == 777) & (f.catflags == 0)].drop_duplicates(['oid', 'expid'])
f = f[f.ccdid.astype(str).isin(['3', '0x3']) & f.qid.astype(str).isin(['1', '0x1'])]
ref = (f.mjd > Time('2018-03-01').mjd) & (f.mjd < Time('2019-07-01').mjd)
st = f[ref].groupby('oid').agg(n=('mag', 'size'), med=('mag', 'median'), err=('magerr', 'median'),
                               rms=('mag', lambda m: 1.4826 * np.median(np.abs(m - m.median()))))
TOID = 777203100021023
comp = st[(st.index != TOID) & (st.n >= 100) & (st.med > 15.5) & (st.med < 19.5) & (st.rms < 1.5 * st.err + 0.01)]
c = f[f.oid.isin(comp.index)].copy(); c['d'] = c.mag - c.oid.map(comp.med); c['w'] = 1 / (c.magerr**2 + 0.01**2)
zp = c.groupby('expid').apply(lambda d: np.average(d.d, weights=d.w), include_groups=False)
f['magc'] = f.mag - f.expid.map(zp)
def run(oid, t0, t1, col):
    d = f[(f.oid == oid) & (f.mjd > t0) & (f.mjd < t1)].sort_values('mjd')
    if oid == TOID: d = d[d.limitmag >= d.mag + 1]
    if len(d) < 30: return None
    rel = 10**(-0.4 * (d[col] - st.med[oid])); e = rel * d.magerr * 0.921; k = len(d) // 3
    x = (d.mjd - d.mjd.mean()).to_numpy() * 1440
    A = np.vstack([np.ones_like(x), x]).T / e.to_numpy()[:, None]; cov = np.linalg.inv(A.T @ A)
    p = cov @ A.T @ (rel.to_numpy() / e.to_numpy()); res = (rel - (p[0] + p[1] * x)) / e
    span = x[-1] - x[0]
    return dict(n=len(d), span_min=round(float(span), 1), first3=round(float(rel.iloc[:k].mean()), 3), last3=round(float(rel.iloc[-k:].mean()), 3),
                rise_over_run=round(float(p[1] * span), 3), rise_err=round(float(np.sqrt(cov[1, 1]) * span), 3),
                z=round(float(p[1] / np.sqrt(cov[1, 1])), 2), chi2nu_linear=round(float((res**2).sum() / (len(d) - 2)), 2))
O = {}
for lab, (t0, t1) in dict(dec16=(58833.14, 58833.18), dec19=(58836.14, 58836.22)).items():
    O[lab] = dict(raw=run(TOID, t0, t1, 'mag'), diff=run(TOID, t0, t1, 'magc'))
    cs = [r for o in comp.index[comp.med.between(18.4, 19.4)] if (r := run(o, t0, t1, 'magc'))]
    zs = np.array([r['z'] for r in cs]); rs = np.array([r['rise_over_run'] for r in cs])
    O[lab]['faint_comps'] = dict(n=len(cs), z_sd=round(float(zs.std()), 2), z_max_abs=round(float(np.abs(zs).max()), 2),
                                 rise_sd=round(float(rs.std()), 3), rise_median=round(float(np.median(rs)), 3))
json.dump(O, open('analysis/j0313_dec16.json', 'w'), indent=1); print(json.dumps(O, indent=1))

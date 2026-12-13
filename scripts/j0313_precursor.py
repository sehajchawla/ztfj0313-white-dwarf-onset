"""Was ZTF J0313+5206 fading before the 2019 Dec event? Monthly medians of ZTF g and r (raw and differential
against the ensemble zero point), the same for faint comparison stars (r band, r 18.4-19.4), and the Gaia
visit medians. Reference: 2018 Mar - 2019 Feb (well before the event). Output analysis/j0313_precursor.json."""
import glob, json, numpy as np, pandas as pd
from astropy.time import Time
O = {}
z = pd.concat([pd.read_csv(f'data/ztf/ZTFJ0313+5206_{b}.csv') for b in 'gr'])
z = z[(z.catflags == 0) & (z.field == 777) & (z.limitmag >= z.mag + 1.0)].copy()
z['month'] = pd.to_datetime(Time(z.mjd, format='mjd').datetime64).to_period('M')
REF0, REF1 = Time('2018-03-01').mjd, Time('2019-03-01').mjd
# differential zero points (r only; comparison stars fetched in r)
f = pd.concat([pd.read_csv(x) for x in glob.glob('data/ztf/j0313_field/stars/*.csv')])
f = f[(f.field == 777) & (f.catflags == 0) & f.ccdid.astype(str).isin(['3', '0x3']) & f.qid.astype(str).isin(['1', '0x1'])].drop_duplicates(['oid', 'expid'])
st = f[(f.mjd > REF0) & (f.mjd < REF1)].groupby('oid').agg(n=('mag', 'size'), med=('mag', 'median'), err=('magerr', 'median'),
      rms=('mag', lambda m: 1.4826 * np.median(np.abs(m - m.median()))))
comp = st[(st.n >= 50) & (st.med > 15.5) & (st.med < 19.5) & (st.rms < 1.5 * st.err + 0.01)]
c = f[f.oid.isin(comp.index)].copy(); c['d'] = c.mag - c.oid.map(comp.med); c['w'] = 1 / (c.magerr**2 + 0.01**2)
zp = c.groupby('expid').apply(lambda d: np.average(d.d, weights=d.w), include_groups=False)
rows = {}
for b in ('zg', 'zr'):
    d = z[z.filtercode == b].copy()
    if b == 'zr': d['magc'] = d.mag - d.expid.map(zp).fillna(0)
    ref = d[(d.mjd > REF0) & (d.mjd < REF1)]
    for col in (['mag', 'magc'] if b == 'zr' else ['mag']):
        m0 = ref[col].median(); d['rel'] = 10**(-0.4 * (d[col] - m0))
        M = d[d.mjd < Time('2020-03-01').mjd].groupby('month').agg(n=('rel', 'size'), rel=('rel', 'median'),
               err=('rel', lambda x: 1.2533 * 1.4826 * np.median(np.abs(x - x.median())) / np.sqrt(len(x))))
        rows[f'{b}_{col}'] = {str(k): dict(n=int(v.n), rel=round(v.rel, 3), err=round(v.err, 3)) for k, v in M.iterrows() if v.n >= 3}
O['ztf_monthly'] = rows
# faint comparison stars, same treatment (differential), monthly medians -> spread per month
fc = c[c.oid.map(comp.med).between(18.4, 19.4)].copy(); fc['dc'] = fc.d - fc.expid.map(zp)
fc['month'] = pd.to_datetime(Time(fc.mjd, format='mjd').datetime64).to_period('M')
r0 = fc[(fc.mjd > REF0) & (fc.mjd < REF1)].groupby('oid').dc.median(); fc['rel'] = 10**(-0.4 * (fc.dc - fc.oid.map(r0)))
CM = fc.groupby(['oid', 'month']).rel.median().unstack()
O['faint_comps_monthly'] = {str(k): dict(median=round(float(CM[k].median()), 3), sd=round(float(CM[k].std()), 3), n=int(CM[k].notna().sum()))
                            for k in CM.columns if CM[k].notna().sum() >= 5}
json.dump(O, open('analysis/j0313_precursor.json', 'w'), indent=1)
for k in ('zg_mag', 'zr_mag', 'zr_magc'):
    print(k, {m: v['rel'] for m, v in O['ztf_monthly'][k].items() if m >= '2019-01'})
print('comps', {m: (v['median'], v['sd']) for m, v in O['faint_comps_monthly'].items() if m >= '2019-01'})

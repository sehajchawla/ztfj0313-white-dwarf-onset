"""Long-term behaviour of ZTF J0313+5206, 2018-2025, in ZTF g and r differential photometry (ensemble zero point
from ~35 steady stars on the same field/CCD quadrant), with the same statistic for faint comparison stars, plus
Gaia (2014-2019) and ATLAS o/c (2015-2026) season medians. Tests (1) the precursor fade from 2019 Aug and (2) the
2025 dimming. Baseline 2018 Mar - 2019 Jul. Output analysis/j0313_longterm.json."""
import glob, json, sys, numpy as np, pandas as pd
from astropy.time import Time
sys.argv = ['x']; sys.path.insert(0, 'scripts'); import inject_v2 as I
B0, B1 = Time('2018-03-01').mjd, Time('2019-07-01').mjd; TOID = {'zr': 777203100021023}
yr = lambda m: Time(np.asarray(m, float), format='mjd').decimalyear
PER = [(2018.15, 2018.5), (2018.5, 2019.0), (2019.0, 2019.5), (2019.5, 2019.6), (2019.6, 2019.96), (2019.96, 2020.2),
       (2020.5, 2021.0), (2021.0, 2021.5), (2021.5, 2022.0), (2022.0, 2022.5), (2022.5, 2023.0), (2023.0, 2023.5),
       (2023.5, 2024.0), (2024.0, 2024.5), (2024.5, 2025.0), (2025.0, 2025.5), (2025.5, 2026.0)]
def mederr(x): return 1.2533 * 1.4826 * np.median(np.abs(x - np.median(x))) / np.sqrt(len(x))
O = {'ztf': {}}
for b, s in (('zg', 'g'), ('zr', 'r')):
    if len(glob.glob(f'data/ztf/j0313_field/full/*_{s}.csv')) < 20: print('skip', b); continue
    f = pd.concat([pd.read_csv(x) for x in glob.glob(f'data/ztf/j0313_field/full/*_{s}.csv')] + [pd.read_csv(f'data/ztf/ZTFJ0313+5206_{s}.csv')])
    f = f[(f.field == 777) & (f.catflags == 0) & f.ccdid.astype(str).isin(['3', '0x3']) & f.qid.astype(str).isin(['1', '0x1'])].drop_duplicates(['oid', 'expid'])
    T = pd.read_csv(f'data/ztf/ZTFJ0313+5206_{s}.csv'); toid = int(T[T.field == 777].oid.mode()[0])
    st = f[(f.mjd > B0) & (f.mjd < B1)].groupby('oid').agg(n=('mag', 'size'), med=('mag', 'median'), err=('magerr', 'median'),
          rms=('mag', lambda m: 1.4826 * np.median(np.abs(m - m.median()))))
    comp = st[(st.index != toid) & (st.n >= 30) & (st.med > 15.5) & (st.med < 19.5) & (st.rms < 1.5 * st.err + 0.01)]
    c = f[f.oid.isin(comp.index)].copy(); c['d'] = c.mag - c.oid.map(comp.med); c['w'] = 1 / (c.magerr**2 + 0.01**2)
    zp = c.groupby('expid').apply(lambda d: pd.Series(dict(off=np.average(d.d, weights=d.w), n=len(d))), include_groups=False)
    def series(oid, cut):
        d = f[f.oid == oid].merge(zp, left_on='expid', right_index=True); d = d[d.n >= 5]
        if cut: d = d[d.limitmag >= d.mag + 1]
        d = d.assign(mc=d.mag - d.off, yr=yr(d.mjd)); m0 = d[(d.mjd > B0) & (d.mjd < B1)].mc.median()
        return d.assign(rel=10**(-0.4 * (d.mc - m0)))
    tgt = series(toid, True); res = {}
    fcs = [series(o, False) for o in comp.index[comp.med.between(18.3, 19.5)]]
    for lo, hi in PER:
        x = tgt[(tgt.yr >= lo) & (tgt.yr < hi)].rel
        cm = [np.median(s_[(s_.yr >= lo) & (s_.yr < hi)].rel) for s_ in fcs if ((s_.yr >= lo) & (s_.yr < hi)).sum() >= 5]
        if len(x) >= 5:
            res[f'{lo:.2f}-{hi:.2f}'] = dict(n=int(len(x)), rel=round(float(np.median(x)), 3), err=round(float(mederr(x)), 3),
                                          comps_median=round(float(np.median(cm)), 3) if cm else None, comps_sd=round(float(np.std(cm)), 3) if cm else None, n_comps=len(cm))
    # precursor: median of NIGHTLY means in 2019 Aug 1 - Nov 30 (nightly means first, so dense runs count once;
    # the Dec 16 run is outside this window), for the target and for each faint comparison star
    def nightly_median(d_, lo='2019-08-01', hi='2019-12-01'):
        w_ = d_[(d_.mjd > Time(lo).mjd) & (d_.mjd < Time(hi).mjd)]; N_ = w_.groupby(np.floor(w_.mjd - 0.5)).rel.mean()
        return (float(np.median(N_)), float(1.2533 * np.std(N_) / np.sqrt(len(N_))), int(len(N_))) if len(N_) >= 3 else None
    pt = nightly_median(tgt); pc = [x for x in (nightly_median(s_) for s_ in fcs) if x]
    prec = dict(target_median=round(pt[0], 3), target_err=round(pt[1], 3), n_nights=pt[2],
                comps_median=round(float(np.median([x[0] for x in pc])), 3), comps_sd=round(float(np.std([x[0] for x in pc])), 3), n_comps=len(pc))
    # 2025 episode: median of nightly means in 2024 Jul-Nov (before) vs 2025 Jan-Sep (ZTF data end 2025 Sep)
    def nm_block(lo, hi):
        a_ = nightly_median(tgt, lo, hi); c_ = [x for x in (nightly_median(s_, lo, hi) for s_ in fcs) if x]
        return dict(target_median=round(a_[0], 3), target_err=round(a_[1], 3), n_nights=a_[2],
                    comps_median=round(float(np.median([x[0] for x in c_])), 3), comps_sd=round(float(np.std([x[0] for x in c_])), 3))
    ep = dict(before_2024_jul_nov=nm_block('2024-07-01', '2024-12-01'), during_2025_jan_sep=nm_block('2025-01-01', '2025-10-01'))
    a0, a1 = nightly_median(tgt, '2024-07-01', '2024-12-01'), nightly_median(tgt, '2025-01-01', '2025-10-01')
    ep['drop'] = round(float(1 - a1[0] / a0[0]), 3)   # from unrounded medians
    ep['drop_err'] = round(float((a1[0] / a0[0]) * np.hypot(a1[1] / a1[0], a0[1] / a0[0])), 3)
    # monthly medians of nightly means in 2024-2025, to show the sampling (ZTF has a seasonal gap)
    tm = tgt[(tgt.mjd >= Time('2024-07-01').mjd)].copy(); tm['night'] = np.floor(tm.mjd - 0.5).astype(int)
    nm = tm.groupby('night').rel.mean(); mon = Time(nm.index.to_numpy() + 0.5, format='mjd').strftime('%Y-%m')
    ep['monthly'] = {m_: dict(n=int(c_), rel=round(float(v_), 3)) for m_, v_, c_ in zip(*(lambda g_: (g_.median().index, g_.median().values, g_.size().values))(nm.groupby(mon)))}
    O['ztf'][b] = dict(n_comp_ensemble=int(len(comp)), n_faint_comps=len(fcs), periods=res, precursor_aug_nov_2019=prec, episode_2025=ep)
    if b == 'zr': tgt[['mjd', 'rel', 'magerr']].to_csv('analysis/j0313_ztf_r_diff.csv', index=False)
    else: tgt[['mjd', 'rel', 'magerr']].to_csv('analysis/j0313_ztf_g_diff.csv', index=False)
# Gaia
t = I.load(445943327607739520); t = t[(t.g_flux > 0) & (t.g_n_obs >= 5)].copy(); t['mjd'] = t.g_obs_time + 2455197.5 - 2400000.5
t['g'] = t.g_flux / np.median(t.g_flux[t.mjd < B1]); t['yr'] = yr(t.mjd); rms = 1.4826 * np.median(np.abs(t.g[t.mjd < B1] - 1))
O['gaia'] = {f'{lo}-{hi}': dict(n=int(((t.yr >= lo) & (t.yr < hi)).sum()), mean=round(float(t.g[(t.yr >= lo) & (t.yr < hi)].mean()), 4),
             err=round(float(rms / np.sqrt(((t.yr >= lo) & (t.yr < hi)).sum())), 4))
             for lo, hi in ((2014.5, 2016), (2016, 2017), (2017, 2018), (2018, 2019), (2019, 2019.55), (2019.55, 2019.9), (2019.95, 2020.1))}
O['gaia_rms_per_transit'] = round(float(rms), 4)
# ATLAS
a = pd.read_csv('data/atlas/lc_445943327607739520.txt', sep=r'\s+'); a.columns = [x.lstrip('#') for x in a.columns]
a = a[(a.err == 0) & (a['chi/N'] < 3) & (a.duJy > 0) & (a.duJy < 3 * a.duJy.median())]; a['yr'] = yr(a.MJD)
F = 3631e6 * 10**(-0.4 * (18.93 + 0.12)); O['atlas'] = {}
for b in 'oc':
    d = a[a.F == b]; ref = d[(d.MJD > Time('2016-01-01').mjd) & (d.MJD < B1)].uJy.median(); d = d.assign(rel=(F + d.uJy) / (F + ref))
    O['atlas'][b] = {f'{lo:.2f}-{hi:.2f}': dict(n=int(((d.yr >= lo) & (d.yr < hi)).sum()), rel=round(float(d.rel[(d.yr >= lo) & (d.yr < hi)].median()), 3),
                     err=round(float(mederr(d.rel[(d.yr >= lo) & (d.yr < hi)].to_numpy())), 3))
                     for lo, hi in PER + [(2026.0, 2026.5), (2026.5, 2027.0)] if ((d.yr >= lo) & (d.yr < hi)).sum() >= 8}
    w = (d.MJD >= Time('2019-08-01').mjd) & (d.MJD < Time('2019-12-01').mjd)   # precursor window, same as ZTF
    O['atlas'][b]['precursor_aug_nov_2019'] = dict(n=int(w.sum()), rel=round(float(d.rel[w].median()), 3), err=round(float(mederr(d.rel[w].to_numpy())), 3))
json.dump(O, open('analysis/j0313_longterm.json', 'w'), indent=1)
for b in [k for k in ('zg', 'zr') if k in O['ztf']]:
    print(b, O['ztf'][b]['n_comp_ensemble'], O['ztf'][b]['n_faint_comps'])
    for k, v in O['ztf'][b]['periods'].items(): print('  ', k, v)
print('precursor', {b: O['ztf'][b]['precursor_aug_nov_2019'] for b in O['ztf']})
print('episode2025', {b: O['ztf'][b]['episode_2025'] for b in O['ztf']})
print('gaia', O['gaia'])
for b in 'oc': print('atlas', b, {k: (v['rel'], v['err']) for k, v in O['atlas'][b].items()})

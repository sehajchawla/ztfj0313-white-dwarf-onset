"""ZTF J0313+5206 (= Gaia DR4 445943327607739520): onset of the 2019-20 obscuration event, v2.

Inputs: Gaia DR4 epoch photometry (data/lc), ZTF DR light curves (data/ztf/ZTFJ0313+5206_[gr].csv, IRSA),
ATLAS forced photometry if present (data/atlas/lc_445943327607739520.txt).

ZTF: catflags == 0, field 777 / rcid (ccd 3, q 1) only (the other field has few points), and only exposures whose
limiting magnitude is >= 1 mag fainter than the point (brighter limits bias faint-star photometry bright).
Nightly (UT date) weighted means; reference = per-filter median of 2018-03..2019-07-01.
The night-to-night systematic sigma_sys is the excess scatter of pre-event r-band nightly means (n >= 2).

Gaia: G, BP, RP relative to the full-light-curve medians; visit = transits within 10 d. Per-visit medians with
bootstrap 68/95% intervals over transits; visit-to-visit systematic from the quiescent visits.
Outputs analysis/j0313_onset_v2.json and .md (numbers for the RNAAS and the census paper)."""
import sys, os, json, numpy as np, pandas as pd
from astropy.time import Time

def gaia_utc_mjd(obs_time, ra=48.25225, dec=52.11286):
    """Gaia epoch-photometry times (BJD_TCB - 2455197.5, barycentric) -> geocentric UTC MJD."""
    from astropy.coordinates import SkyCoord, EarthLocation; import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg); geo = EarthLocation.from_geocentric(0, 0, 0, unit='m')
    tb = Time(np.asarray(obs_time) + 2455197.5, format='jd', scale='tcb'); tg = tb
    for _ in range(3): tg = tb.tdb - tg.light_travel_time(c, 'barycentric', location=geo)
    return tg.utc.mjd
sys.argv = ['x']; sys.path.insert(0, 'scripts'); import inject_v2 as I
rng = np.random.default_rng(1)
iso = lambda m: Time(m, format='mjd').iso[:16]
OUT = {}

# ---------------- Gaia ----------------
t = I.load(445943327607739520); t = t[(t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
t['mjd'] = gaia_utc_mjd(t.g_obs_time)   # geocentric UTC (barycentric TCB is ~7 min later here)
t['visit'] = np.cumsum(np.r_[0, np.diff(t.mjd) > 10])
pre_ev = t.mjd < Time('2019-07-01').mjd   # baseline before the precursor fade (from 2019 Aug; j0313_precursor.py)
for c in ('g', 'bp', 'rp'):
    m = np.nanmedian(t.loc[pre_ev, f'{c}_flux']); t[c] = t[f'{c}_flux'] / m; t[c + '_e'] = t[f'{c}_flux_error'] / m
t.loc[(t.bp <= 0) | (t.bp > 2), 'bp'] = np.nan; t.loc[(t.rp <= 0) | (t.rp > 2), 'rp'] = np.nan
def boot(x, n=5000):
    x = np.asarray(x)[np.isfinite(x)]
    b = np.median(rng.choice(x, (n, len(x))), 1); return np.median(x), *np.percentile(b, [16, 84, 2.5, 97.5])
V = t.groupby('visit').agg(t0=('mjd', 'min'), t1=('mjd', 'max'), n=('g', 'size'), g=('g', 'median'),
                           bp=('bp', 'median'), rp=('rp', 'median')).reset_index()
last = V.visit.max(); q = V[(V.t1 < Time('2019-07-01').mjd) & (V.n >= 3)]   # quiet visits: before the precursor
sysg, sysbp, sysrp = [float(1.4826 * np.median(np.abs(q[c] - q[c].median()))) for c in ('g', 'bp', 'rp')]
L = t[t.visit == last]; P = V[V.visit == last - 1].iloc[0]
G, BP, RP = boot(L.g), boot(L.bp), boot(L.rp)
# depth ratios (1-BP)/(1-G), (1-RP)/(1-G) with transit bootstrap (BP, RP, G from the same resampled transits)
idx = rng.integers(0, len(L), (5000, len(L))); Lg, Lb, Lr = (L[c].to_numpy() for c in ('g', 'bp', 'rp'))
dg = 1 - np.median(Lg[idx], 1); db = 1 - np.nanmedian(Lb[idx], 1); dr = 1 - np.nanmedian(Lr[idx], 1)
rb, rr = db / dg, dr / dg
# per-transit regression of BP and RP on G within the visit (slopes = chromatic depth ratio, robust to level)
ok = np.isfinite(L.bp) & np.isfinite(L.rp)
sb = np.polyfit(L.g[ok], L.bp[ok], 1)[0]; sr = np.polyfit(L.g[ok], L.rp[ok], 1)[0]
bs = []
for _ in range(3000):
    j = rng.integers(0, ok.sum(), ok.sum()); x = L.g[ok].to_numpy()[j]
    bs.append((np.polyfit(x, L.bp[ok].to_numpy()[j], 1)[0], np.polyfit(x, L.rp[ok].to_numpy()[j], 1)[0]))
bs = np.array(bs)
# hour-scale variability: chi2 of G within the last visit vs errors, and vs the quiescent visits
chi = lambda d: float(((d.g - d.g.median())**2 / d.g_e**2).sum() / (len(d) - 1))
qv = [chi(t[t.visit == v]) for v in q.visit if (t.visit == v).sum() >= 4]
dt = np.diff(L.mjd.to_numpy()) * 24; dG = np.abs(np.diff(L.g.to_numpy()))
OUT['gaia'] = dict(
    prev_visit=[iso(P.t0), iso(P.t1)], prev_g=round(P.g, 3), prev_n=int(P.n),
    last_visit=[iso(L.mjd.min()), iso(L.mjd.max())], n=int(len(L)), g_err_median=round(float(L.g_e.median()), 3),
    g=[round(v, 3) for v in G], bp=[round(v, 3) for v in BP], rp=[round(v, 3) for v in RP],
    g_range=[round(float(L.g.min()), 3), round(float(L.g.max()), 3)],
    first_transit=[iso(L.mjd.iloc[0]), round(float(L.g.iloc[0]), 3), round(float(L.g_e.iloc[0]), 3)],
    visit_sys=dict(g=round(sysg, 3), bp=round(sysbp, 3), rp=round(sysrp, 3), n_visits=int(len(q))),
    depth_ratio_bp=[round(float(np.median(rb)), 2), *np.round(np.percentile(rb, [2.5, 97.5]), 2).tolist()],
    depth_ratio_rp=[round(float(np.median(rr)), 2), *np.round(np.percentile(rr, [2.5, 97.5]), 2).tolist()],
    slope_bp_on_g=[round(sb, 2), *np.round(np.percentile(bs[:, 0], [2.5, 97.5]), 2).tolist()],
    slope_rp_on_g=[round(sr, 2), *np.round(np.percentile(bs[:, 1], [2.5, 97.5]), 2).tolist()],
    chi2nu_last=round(chi(L), 1), chi2nu_quiescent_median=round(float(np.median(qv)), 2), n_quiescent_visits=len(qv),
    max_change_within_2h=round(float(dG[dt < 2.1].max()), 3), n_pairs_2h=int((dt < 2.1).sum()))

# damped-random-walk (OU) fit to the event-visit G transits: mean mu, intrinsic rms sig, timescale tau; errors
# rescaled by the robust excess of the quiet transits. Profile likelihood in tau gives a 95% upper limit.
Q = t[pre_ev]; escale = float(np.sqrt(np.median(((Q.g - np.median(Q.g)) / Q.g_e)**2) / 0.4549))
tm = L.mjd.to_numpy() * 1440; yg = L.g.to_numpy(); ev2 = (L.g_e.to_numpy() * escale)**2
def nll(mu, sig, tau):
    K = sig**2 * np.exp(-np.abs(tm[:, None] - tm[None]) / tau) + np.diag(ev2)
    sgn, ld = np.linalg.slogdet(K); r = yg - mu; return 0.5 * (ld + r @ np.linalg.solve(K, r))
from scipy.optimize import minimize
taus = np.geomspace(1, 3000, 80); prof = []
for tau in taus:
    f = minimize(lambda p: nll(p[0], abs(p[1]), tau), [np.median(yg), 0.05], method='Nelder-Mead'); prof.append((f.fun, *f.x))
prof = np.array(prof); k0 = prof[:, 0].argmin(); dl = prof[:, 0] - prof[k0, 0]
tau_up = float(taus[np.where((dl > 1.92) & (taus > taus[k0]))[0].min()]) if ((dl > 1.92) & (taus > taus[k0])).any() else np.inf
OUT['gaia']['drw'] = dict(err_scale=round(escale, 2), tau_best_min=round(float(taus[k0]), 1), tau_95up_min=round(tau_up, 1),
                         mu=round(float(prof[k0, 1]), 3), sig=round(abs(float(prof[k0, 2])), 3),
                         sig_at_tau_up=round(abs(float(prof[np.searchsorted(taus, tau_up), 2])), 3) if np.isfinite(tau_up) else None,
                         dnll_at_1000min=round(float(np.interp(1000, taus, dl)), 2))
tb_ = taus[k0]; mb, sb_ = prof[k0, 1], abs(prof[k0, 2]); h = 0.005
curv = (nll(mb + h, sb_, tb_) - 2 * nll(mb, sb_, tb_) + nll(mb - h, sb_, tb_)) / h**2
OUT['gaia']['drw']['mu_err'] = round(float(curv**-0.5), 3)
DRW = OUT['gaia']['drw']

# ---------------- ZTF ----------------
z = pd.concat([pd.read_csv(f'data/ztf/ZTFJ0313+5206_{b}.csv') for b in 'gr'])
z = z[(z.catflags == 0) & (z.field == 777) & (z.limitmag >= z.mag + 1.0)].copy()
qz = (z.mjd > Time('2018-03-01').mjd) & (z.mjd < Time('2019-07-01').mjd)
ref = z[qz].groupby('filtercode').mag.median(); z['rel'] = 10**(-0.4 * (z.mag - z.filtercode.map(ref)))
z['rele'] = z.rel * z.magerr * 0.921; z['night'] = np.floor(z.mjd - 0.5)
def wmean(d):
    w = 1 / d.rele**2; m = (d.rel * w).sum() / w.sum()
    return pd.Series(dict(t0=d.mjd.min(), t1=d.mjd.max(), n=len(d), rel=m, err=w.sum()**-0.5))
N = z.groupby(['filtercode', 'night']).apply(wmean, include_groups=False).reset_index()
# night-to-night systematic from all pre-event nights with n >= 2 (2018 Mar - 2019 Nov), after dividing out the slow
# precursor fade with a +-30 d running median of all nightly means in the band (j0313_precursor.py / j0313_longterm.py)
def detrend(Nb):
    Nb = Nb.sort_values('night').copy(); allb = N[(N.filtercode == Nb.filtercode.iloc[0]) & (N.night < Time('2019-11-30').mjd)]
    Nb['rel'] = [r.rel / np.median(allb.rel[np.abs(allb.night - r.night) <= 30]) for r in Nb.itertuples()]; return Nb
Nq = pd.concat([detrend(g_) for _, g_ in N[(N.night > Time('2018-03-01').mjd) & (N.night < Time('2019-11-30').mjd) & (N.n >= 2)].groupby('filtercode')])
# excess scatter: sigma_sys such that chi2/nu = 1 for (rel - 1)/sqrt(err^2 + s^2)
def sys_of(d):
    from scipy.optimize import brentq
    f = lambda s: (((d.rel - np.median(d.rel))**2 / (d.err**2 + s**2)).sum() / (len(d) - 1)) - 1
    return 0.0 if f(0) <= 0 else brentq(f, 0, 0.5)
ssys = sys_of(Nq[Nq.filtercode == 'zr'])   # r: the band of both dense nights
Nr = N[(N.night > Time('2019-12-01').mjd) & (N.night < Time('2020-02-01').mjd)].copy()
Nr['tot'] = np.hypot(Nr.err, ssys); Nr['z'] = (Nr.rel - 1) / Nr.tot
gaia_first = L.mjd.min()
pre = Nr[(Nr.t1 < gaia_first)]; good = pre[pre.n >= 5].iloc[-1]
after_good = pre[pre.t0 > good.t1]
OUT['ztf'] = dict(sigma_sys=round(ssys, 3), n_quiescent_nights=int(len(Nq)),
    last_good_night=dict(start=iso(good.t0), end=iso(good.t1), band=good.filtercode, n=int(good.n),
                         rel=round(good.rel, 3), err=round(good.err, 3), tot=round(float(np.hypot(good.err, ssys)), 3)),
    later_pre_gaia=[dict(t=iso(r.t0), band=r.filtercode, n=int(r.n), rel=round(r.rel, 3), tot=round(r.tot, 3)) for r in after_good.itertuples()],
    dense_nights=[dict(t=iso(r.t0), n=int(r.n), rel=round(r.rel, 3), stat=round(r.err, 3), tot=round(r.tot, 3), z=round(r.z, 1)) for r in Nr[Nr.n >= 20].itertuples()],
    onset_window_days=round(gaia_first - good.t1, 2), onset_window=[iso(good.t1), iso(gaia_first)])
OUT['ztf_nights_dec_jan'] = [dict(t=iso(r.t0), band=r.filtercode, n=int(r.n), rel=round(r.rel, 3), tot=round(r.tot, 3), z=round(r.z, 1)) for r in Nr.itertuples()]

# intra-night variability on the dense ZTF nights (immune to nightly zero points): chi2/nu about the night's
# weighted mean, rms of 10-min bins, and an injection: Gaia's in-event G sequence (relative to its median,
# resampled at ZTF times by nearest-in-phase, i.e. same rms and hour-scale structure) added to the night.
from scipy.interpolate import interp1d
GL = L.g.to_numpy() / np.median(L.g); GT = (L.mjd.to_numpy() - L.mjd.min())
intr = []
for r in Nr[Nr.n >= 20].itertuples():
    d = z[(z.filtercode == r.filtercode) & (z.night == r.night)].sort_values('mjd')
    w = d.rele**-2; m = (d.rel * w).sum() / w.sum(); c2 = float((((d.rel - m) / d.rele)**2).sum() / (len(d) - 1))
    b = d.groupby(((d.mjd - d.mjd.min()) * 144).astype(int)).rel.median()
    # injection: OU (damped random walk) variability with Gaia's in-event rms (sig) and timescale tau;
    # detection = chi2/nu above the 99th percentile of the night's own null (data reshuffled in time keeps chi2,
    # so use the chi2 distribution with len(d)-1 dof)
    from scipy.stats import chi2 as C2
    span = d.mjd.max() - d.mjd.min()
    crit = C2.ppf(0.99, len(d) - 1) / (len(d) - 1); sig = DRW['sig']; tt = (d.mjd - d.mjd.min()).to_numpy() * 1440
    # flicker-only: OU with the Gaia DRW rms added to the night; joint: the night replaced by a Gaia-like state
    # (mean = DRW mu, same OU) plus the night's noise and a nightly zero-point offset N(0, sigma_sys); detected if
    # chi2/nu > crit99 or the weighted mean is > 2.33 sigma_tot below nominal (one-sided 1%).
    NT = 1000   # trials per correlation time
    det = {}; detj = {}; pval = {}; pstr = {}; pfresh = {}; ssys_ = sys_of(Nq[Nq.filtercode == 'zr']); stot = float(np.hypot(w.sum()**-0.5, ssys_))
    for tau in (5, 15, 30, 60, 120, 240, 320):
        hits = hj = pv = ps = pf = 0
        for k in range(NT):
            y = np.zeros(len(tt)); y[0] = rng.normal(0, sig)
            for i in range(1, len(tt)):
                a = np.exp(-(tt[i] - tt[i - 1]) / tau); y[i] = a * y[i - 1] + rng.normal(0, sig * np.sqrt(1 - a * a))
            x = d.rel.to_numpy() + y; mm = (x * w).sum() / w.sum()
            c = (((x - mm) / d.rele)**2).sum() / (len(d) - 1) > crit; hits += c
            muk = rng.normal(DRW['mu'], DRW['mu_err'])
            xj = (d.rel.to_numpy() - m) + muk + y + rng.normal(0, ssys_); mj = (xj * w).sum() / w.sum()
            c2j = (((xj - mj) / d.rele)**2).sum() / (len(d) - 1)
            cj = (((xj - mj) / d.rele)**2).sum() / (len(d) - 1) > crit
            hj += cj or (mj - 1) / stot < -2.326
            pv += (not cj) and mj >= m        # no excess scatter (chi2 below crit99) and as bright as observed
            ps += (c2j <= c2) and mj >= m      # strict: as flat (chi2 <= observed) and as bright as observed
            # strict, with fresh Gaussian noise (quoted errors scaled to the night's observed chi2/nu, which is < 1)
            # instead of the night's own residuals
            xf = muk + y + rng.normal(0, d.rele.to_numpy() * np.sqrt(c2)) + rng.normal(0, ssys_); mf = (xf * w).sum() / w.sum()
            pf += ((((xf - mf) / d.rele)**2).sum() / (len(d) - 1) <= c2) and mf >= m
        det[tau] = round(hits / NT, 3); detj[tau] = round(hj / NT, 3); pval[tau] = round(pv / NT, 4); pstr[tau] = round(ps / NT, 4); pfresh[tau] = round(pf / NT, 4)
    intr.append(dict(t=iso(r.t0), n=int(r.n), span_h=round(span * 24, 2), chi2nu=round(c2, 2),
                     bin10_rms=round(float(b.std()), 3), n_bins=int(len(b)),
                     chi2nu_crit99=round(float(crit), 2), inj_sigma=round(sig, 3), detect_frac_by_tau_min=det,
                     joint_detect_frac_by_tau_min=detj, p_as_bright_and_flat_by_tau_min=pval,
                     p_strict_by_tau_min=pstr,
                     p_strict_fresh_noise_by_tau_min=pfresh, n_trials=NT))
OUT['ztf']['intranight'] = intr
# depth of first Gaia transit vs last good ZTF night: significance of the change
d1 = (good.rel - OUT['gaia']['g'][0]); s1 = np.hypot(np.hypot(good.err, ssys), sysg)
OUT['onset_significance_sigma'] = round(float(d1 / s1), 1)

# ---------------- ATLAS (optional) ----------------
# difference-image fluxes; star flux F from Gaia G (approximate); nightly weighted means normalised to the quiet
# (2016-2019 Nov) median per band; nightly errors scaled by the quiet pull spread (MAD) per band.
fa = 'data/atlas/lc_445943327607739520.txt'
if os.path.exists(fa) and os.path.getsize(fa) > 500:
    a = pd.read_csv(fa, sep=r'\s+'); a.columns = [c.lstrip('#') for c in a.columns]
    a['duJy'] = a.duJy.astype(float); a['uJy'] = a.uJy.astype(float)
    a = a[(a.err == 0) & (a['chi/N'] < 3) & (a.duJy > 0) & (a.duJy < 3 * a.duJy.median())]
    F = 3631e6 * 10**(-0.4 * (18.93 + 0.12)); a['night'] = np.floor(a.MJD - 0.5)
    def awm(d):
        w = d.duJy**-2.0; return pd.Series(dict(t=d.MJD.min(), n=len(d), f=np.average(d.uJy, weights=w), e=w.sum()**-0.5))
    An = a.groupby(['F', 'night']).apply(awm, include_groups=False).reset_index()
    qa = An[(An.t < Time('2019-07-01').mjd) & (An.t > Time('2016-01-01').mjd) & (An.n >= 3)]
    OUT['atlas_quiet'] = {}; rows = []
    for b in ('o', 'c'):
        s_ = qa[qa.F == b]
        if len(s_) < 10: continue
        m0 = float(np.median(s_.f)); pull = (s_.f - m0) / s_.e; k = float(1.4826 * np.median(np.abs(pull)))
        OUT['atlas_quiet'][b] = dict(n_nights=int(len(s_)), pull_sd=round(k, 2), frac_pull_below_m2p5=round(float((pull / max(k, 1) < -2.5).mean()), 3),
                                     frac_pull_below_m1p6=round(float((pull / max(k, 1) < -1.6).mean()), 3))
        w = An[(An.F == b) & (An.t > Time('2019-12-01').mjd) & (An.t < Time('2020-01-15').mjd) & (An.n >= 3)]
        for r in w.itertuples():
            rel = (F + r.f) / (F + m0); err = r.e * max(k, 1) / (F + m0)
            rows.append(dict(t=iso(r.t), band=b, n=int(r.n), rel=round(rel, 3), err=round(err, 3), z=round((rel - 1) / err, 1)))
    OUT['atlas'] = rows

json.dump(OUT, open('analysis/j0313_onset_v2.json', 'w'), indent=1, default=float)
print(json.dumps({k: v for k, v in OUT.items() if k != 'ztf_nights_dec_jan'}, indent=1, default=float))

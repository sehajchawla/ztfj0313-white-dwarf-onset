"""Figure for the ZTF J0313+5206 onset note: (L) 2014-2026 overview (Gaia visit means, ZTF g/r differential
photometry and ATLAS o in 60-day bins; analysis/j0313_longterm.py); (a) 2019 Oct - 2020 Feb, Gaia G transits and ZTF nightly means;
(b) zoom 2019 Dec 14-31 with ZTF dense nights in 10-min bins and every Gaia transit; (c) the two dense ZTF r runs
(Dec 16, 51 exposures in 33 min; Dec 19, 142 in 92 min) against minutes from the run start, exposures and 5-min bins.
Same selections as scripts/j0313_onset_v2.py. -> paper/j0313/j0313_fig1.pdf/.png
Colours: validated categorical slots 1-3 (dataviz palette); identity also by marker shape and legend."""
OUTDIR = __import__('os').environ.get('J0313_FIGDIR', 'figures')
import sys, json, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from astropy.time import Time

def gaia_utc_mjd(obs_time, ra=48.25225, dec=52.11286):
    """Gaia epoch-photometry times (BJD_TCB - 2455197.5, barycentric) -> geocentric UTC MJD."""
    from astropy.coordinates import SkyCoord, EarthLocation; import astropy.units as u
    c = SkyCoord(ra * u.deg, dec * u.deg); geo = EarthLocation.from_geocentric(0, 0, 0, unit='m')
    tb = Time(np.asarray(obs_time) + 2455197.5, format='jd', scale='tcb'); tg = tb
    for _ in range(3): tg = tb.tdb - tg.light_travel_time(c, 'barycentric', location=geo)
    return tg.utc.mjd
sys.argv = ['x']; sys.path.insert(0, 'scripts'); import inject_v2 as I
C = dict(gaia='#257de0', zr='#f47230', zg='#00b894'); INK, INK2, GRID = '#1a1a1a', '#6b6b6b', '#e6e6e6'
J = json.load(open('analysis/j0313_onset_v2.json'))
t = I.load(445943327607739520); t = t[(t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
t['mjd'] = gaia_utc_mjd(t.g_obs_time)   # geocentric UTC (barycentric TCB is ~7 min later here)
m = np.median(t.g_flux[t.mjd < Time('2019-07-01').mjd])   # pre-precursor median, as in j0313_onset_v2.py
t['g'] = t.g_flux / m; t['gerr'] = t.g_flux_error / m
z = pd.concat([pd.read_csv(f'data/ztf/ZTFJ0313+5206_{b}.csv') for b in 'gr'])
z = z[(z.catflags == 0) & (z.field == 777) & (z.limitmag >= z.mag + 1.0)].copy()
ref = z[(z.mjd > Time('2018-03-01').mjd) & (z.mjd < Time('2019-07-01').mjd)].groupby('filtercode').mag.median()
z['rel'] = 10**(-0.4 * (z.mag - z.filtercode.map(ref))); z['rele'] = z.rel * z.magerr * 0.921; z['night'] = np.floor(z.mjd - 0.5)
def wm(d):
    w = d.rele**-2; return pd.Series(dict(t=np.average(d.mjd, weights=w), rel=np.average(d.rel, weights=w), err=w.sum()**-0.5, n=len(d)))
N = z.groupby(['filtercode', 'night']).apply(wm, include_groups=False).reset_index()
B = z[z.night.isin(N[N.n >= 20].night)].copy(); B['bin'] = np.floor(B.mjd * 144)
B = B.groupby(['filtercode', 'bin']).apply(wm, include_groups=False).reset_index()
dt = lambda mjd: Time(np.asarray(mjd, float), format='mjd').to_datetime()
w0, w1 = Time(J['ztf']['onset_window'][0]).mjd, Time(J['ztf']['onset_window'][1]).mjd
sys_z = J['ztf']['sigma_sys']
AT = pd.DataFrame(J.get('atlas', [])); ATC = '#4d4d4d'   # ATLAS o: neutral ink + open diamonds (no 4th hue passes all-pairs)
if len(AT): AT['mjd'] = Time(list(AT.t)).mjd; AT = AT[AT.band == 'o']

plt.rcParams.update({'font.size': 8, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.linewidth': 0.6, 'font.family': 'DejaVu Sans'})
fig = plt.figure(figsize=(7.0, 9.6)); gs = fig.add_gridspec(4, 2, height_ratios=[0.9, 1, 1.05, 0.9], width_ratios=[33, 92], hspace=0.45, wspace=0.08)
L = fig.add_subplot(gs[0, :]); a = fig.add_subplot(gs[1, :]); b = fig.add_subplot(gs[2, :]); c1 = fig.add_subplot(gs[3, 0]); c2 = fig.add_subplot(gs[3, 1], sharey=c1)
# (a) long-term overview, binned
def bins(mjd, rel, width=60, nmin=4):
    k = np.floor((np.asarray(mjd) - 56800) / width); df = pd.DataFrame(dict(k=k, m=mjd, r=rel))
    g_ = df.groupby('k').agg(m=('m', 'mean'), r=('r', 'median'), n=('r', 'size'),
                             e=('r', lambda x: 1.2533 * 1.4826 * np.median(np.abs(x - np.median(x))) / np.sqrt(len(x))))
    return g_[g_.n >= nmin]
for s_, mk, col, lab in (('g', '^', C['zg'], 'ZTF g'), ('r', 's', C['zr'], 'ZTF r')):
    dd = pd.read_csv(f'analysis/j0313_ztf_{s_}_diff.csv'); q_ = bins(dd.mjd, dd.rel)
    L.errorbar(dt(q_.m), q_.r, q_.e, fmt=mk, ms=3.5, mfc=col, mec='white', mew=0.4, ecolor=col, elinewidth=0.7, capsize=0, label=lab, zorder=3)
aa = pd.read_csv('data/atlas/lc_445943327607739520.txt', sep=r'\s+'); aa.columns = [x.lstrip('#') for x in aa.columns]
aa = aa[(aa.err == 0) & (aa['chi/N'] < 3) & (aa.duJy > 0) & (aa.duJy < 3 * aa.duJy.median()) & (aa.F == 'o')]
Fo = 3631e6 * 10**(-0.4 * (18.93 + 0.12)); ro = aa[(aa.MJD > Time('2016-01-01').mjd) & (aa.MJD < Time('2019-07-01').mjd)].uJy.median()
q_ = bins(aa.MJD, (Fo + aa.uJy) / (Fo + ro), nmin=10)
L.errorbar(dt(q_.m), q_.r, q_.e, fmt='D', ms=3, mfc='white', mec=ATC, mew=0.8, ecolor=ATC, elinewidth=0.6, capsize=0, label='ATLAS o', zorder=2)
gv = t.assign(v=np.cumsum(np.r_[0, np.diff(t.mjd) > 10])).groupby('v').agg(m=('mjd', 'mean'), r=('g', 'mean'), n=('g', 'size'))
L.plot(dt(gv.m), gv.r, 'o', ms=3.5, mfc=C['gaia'], mec='white', mew=0.4, label='Gaia G (visit mean)', zorder=4)
L.grid(axis='y', color=GRID, lw=0.5); L.set_axisbelow(True); L.axhline(1, color=INK2, lw=0.6, ls=(0, (3, 3)))
for sp in ('top', 'right'): L.spines[sp].set_visible(False)
L.set_ylim(0.55, 1.15); L.set_xlim(dt(Time('2014-07-01').mjd), dt(Time('2027-01-01').mjd)); L.set_ylabel('Relative flux')
L.legend(loc='lower left', frameon=False, ncol=4, handletextpad=0.3, columnspacing=1.0, fontsize=7)
L.text(0.008, 0.97, '(a)', transform=L.transAxes, fontsize=9, color=INK, va='top')
L.annotate('precursor', xy=(dt(Time('2019-10-01').mjd), 0.95), xytext=(dt(Time('2017-06-01').mjd), 0.72), fontsize=7, color=INK2,
           arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
L.annotate('2025 dimming', xy=(dt(Time('2025-04-01').mjd), 0.86), xytext=(dt(Time('2022-09-01').mjd), 0.68), fontsize=7, color=INK2,
           arrowprops=dict(arrowstyle='-', color=INK2, lw=0.6))
def style(ax):
    ax.grid(axis='y', color=GRID, lw=0.5); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    ax.axhline(1, color=INK2, lw=0.6, ls=(0, (3, 3)))
    ax.axvspan(dt(w0), dt(w1), color='#000000', alpha=0.07, lw=0)
    ax.set_ylabel('Relative flux')
# (a) overview
lo, hi = Time('2019-10-01').mjd, Time('2020-02-15').mjd
g = t[(t.mjd > lo) & (t.mjd < hi)]; n = N[(N.t > lo) & (N.t < hi) & (N.err < 0.06)]
for f, mk, lab in (('zr', 's', 'ZTF r (nightly)'), ('zg', '^', 'ZTF g (nightly)')):
    d = n[n.filtercode == f]
    a.errorbar(dt(d.t), d.rel, np.hypot(d.err, sys_z), fmt=mk, ms=4, mfc=C[f], mec='white', mew=0.5, ecolor=C[f],
               elinewidth=0.8, capsize=0, label=lab, zorder=3)
a.errorbar(dt(g.mjd), g.g, g.gerr, fmt='o', ms=4, mfc=C['gaia'], mec='white', mew=0.5, ecolor=C['gaia'], elinewidth=0.8,
           capsize=0, label='Gaia DR4 G (per transit)', zorder=4)
if len(AT):
    a.errorbar(dt(AT.mjd), AT.rel, AT.err, fmt='D', ms=3.5, mfc='white', mec=ATC, mew=0.9, ecolor=ATC, elinewidth=0.7,
               capsize=0, label='ATLAS o (nightly, Dec 1-Jan 15)', zorder=2)
style(a); a.set_ylim(0.35, 1.2); a.set_xlim(dt(lo), dt(hi))
a.xaxis.set_major_locator(mdates.MonthLocator()); a.xaxis.set_major_formatter(mdates.DateFormatter('%Y %b'))
a.legend(loc='lower center', bbox_to_anchor=(0.5, 1.0), frameon=False, ncol=4, handletextpad=0.3, columnspacing=1.2)
a.text(0.008, 0.97, '(b)', transform=a.transAxes, fontsize=9, color=INK, va='top')
# (b) zoom
lo, hi = Time('2019-12-14').mjd, Time('2019-12-31').mjd
g = t[(t.mjd > lo) & (t.mjd < hi)]
bb = B[(B.t > lo) & (B.t < hi)]
a2 = n = N[(N.t > lo) & (N.t < hi) & (N.n < 20) & (N.err < 0.06)]
for f, mk in (('zr', 's'), ('zg', '^')):
    d = bb[bb.filtercode == f]
    b.errorbar(dt(d.t), d.rel, d.err, fmt=mk, ms=3, mfc=C[f], mec='white', mew=0.4, ecolor=C[f], elinewidth=0.7, capsize=0, zorder=3)
    d = n[n.filtercode == f]
    b.errorbar(dt(d.t), d.rel, np.hypot(d.err, sys_z), fmt=mk, ms=4, mfc=C[f], mec='white', mew=0.5, ecolor=C[f],
               elinewidth=0.8, capsize=0, zorder=3)
b.errorbar(dt(g.mjd), g.g, g.gerr, fmt='o', ms=4, mfc=C['gaia'], mec='white', mew=0.5, ecolor=C['gaia'], elinewidth=0.8, capsize=0, zorder=4)
if len(AT):
    d = AT[(AT.mjd > lo) & (AT.mjd < hi)]
    b.errorbar(dt(d.mjd), d.rel, d.err, fmt='D', ms=4, mfc='white', mec=ATC, mew=0.9, ecolor=ATC, elinewidth=0.7, capsize=0, zorder=2)
style(b); b.set_ylim(0.6, 1.15); b.set_xlim(dt(lo), dt(hi))
b.xaxis.set_major_locator(mdates.DayLocator(interval=2)); b.xaxis.set_major_formatter(mdates.DateFormatter('Dec %d'))
b.text(dt(Time('2019-12-16').mjd + 0.25), 1.09, 'ZTF 10-min bins', color=INK2, fontsize=7, ha='left')
b.text(dt(w0 + 0.72 * (w1 - w0)), 0.63, f'quiet run to first\nfaint Gaia point: {(w1 - w0):.1f} d', color=INK, fontsize=7, ha='center')
b.text(0.005, 1.02, '(c)', transform=b.transAxes, fontsize=9, color=INK, va='bottom')
b.set_xlabel('2019 (UTC)')
# (c) dense ZTF r runs, minutes from run start
for ax, (t0, t1), lab in ((c1, (58833.14, 58833.18), 'Dec 16 03:33 UTC'), (c2, (58836.14, 58836.22), 'Dec 19 03:33 UTC')):
    d = z[(z.filtercode == 'zr') & (z.mjd > t0) & (z.mjd < t1)].sort_values('mjd'); x = (d.mjd - d.mjd.min()) * 1440
    ax.errorbar(x, d.rel, d.rele, fmt='s', ms=2.2, mfc='#fbd2bd', mec='none', ecolor='#fbd2bd', elinewidth=0.5, capsize=0, zorder=2)
    d = d.assign(x=x, bin=np.floor(x / 5)); q = d.groupby('bin').apply(lambda e: pd.Series(dict(x=e.x.mean(),
        rel=np.average(e.rel, weights=e.rele**-2), err=(e.rele**-2).sum()**-0.5)), include_groups=False)
    ax.errorbar(q.x, q.rel, q.err, fmt='s', ms=4, mfc=C['zr'], mec='white', mew=0.5, ecolor=C['zr'], elinewidth=0.8, capsize=0, zorder=3)
    ax.grid(axis='y', color=GRID, lw=0.5); ax.set_axisbelow(True); ax.axhline(1, color=INK2, lw=0.6, ls=(0, (3, 3)))
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    ax.set_xlim(-2, x.max() + 2); ax.text(0.03, 0.95, lab, transform=ax.transAxes, fontsize=7, color=INK2, va='top')
c1.set_ylim(0.7, 1.2); c1.set_ylabel('Relative flux'); plt.setp(c2.get_yticklabels(), visible=False)
c1.set_xlabel('Minutes from run start'); c2.set_xlabel('Minutes from run start')
c1.text(0.0, 1.03, '(d)', transform=c1.transAxes, fontsize=9, color=INK, va='bottom')
import os; os.makedirs(OUTDIR, exist_ok=True); fig.savefig(f'{OUTDIR}/j0313_fig1.pdf', bbox_inches='tight'); fig.savefig(f'{OUTDIR}/j0313_fig1.png', dpi=200, bbox_inches='tight')
print('ok')

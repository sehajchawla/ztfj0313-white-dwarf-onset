"""Referee checks for the J0313+5206 onset note (writes analysis/j0313_referee.json).
1. Gaia neighbours within 10 arcsec (DR4 gaia_source).
2. Scan-angle / field-of-view systematics: event-visit residuals vs FoV and angle; quiet transits at the same angles.
3. Flicker timescale: |dG| for in-event transit pairs at ~106 min, ~6 h, > 1 d, vs noise (errors x quiet excess).
4. Normalisation: median with and without the event visit."""
import sys, json, numpy as np, pandas as pd
sys.argv = ['x']; sys.path.insert(0, 'scripts'); import inject_v2 as I, scan_angle_law as S, tap
SID = 445943327607739520; RA, DEC = 48.25225, 52.11286; O = {}
nb = tap.run(f"""SELECT source_id, ra, dec, phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag,
 DISTANCE(POINT(ra,dec),POINT({RA},{DEC}))*3600 AS sep FROM gaiadr4.gaia_source
 WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({RA},{DEC},10/3600.)) ORDER BY sep""")
nb.columns = [c.lower() for c in nb.columns]
O['neighbours'] = nb[['source_id', 'sep', 'phot_g_mean_mag', 'phot_bp_mean_mag', 'phot_rp_mean_mag']].round(3).astype(object).to_dict('records')
t = I.load(SID); t = t[(t.g_flux > 0) & (t.g_n_obs >= 5)].copy()
t['mjd'] = t.g_obs_time + 2455197.5 - 2400000.5
t['visit'] = np.cumsum(np.r_[0, np.diff(t.mjd) > 10])
ev = t.visit == t.visit.max()
pre = t.mjd < 58665   # 2019-07-01: quiet baseline before the precursor fade
med_all = np.median(t.g_flux); med_q = np.median(t.g_flux[pre])
O['norm'] = dict(n_transits=int(len(t)), n_event=int(ev.sum()), median_ratio_all_over_quiet=round(float(med_all / med_q), 4))
t['g'] = t.g_flux / med_q; t['gerr'] = t.g_flux_error / med_q
ang, sep, fov = S.angles(RA, DEC, t.g_obs_time.to_numpy())
t['ang'], t['fov'] = ang, fov
q = t[pre]; e = t[ev]
qs = float(np.sqrt(np.median(((q.g - q.g.median()) / q.gerr)**2) / 0.455))   # robust error rescale (median chi2_1 = 0.455)
O['quiet'] = dict(n=int(len(q)), err_scale=round(qs, 2), rms=round(float(1.4826 * np.median(np.abs(q.g - 1))), 4),
                  fov_offset=round(float(q.g[q.fov == 1].median() - q.g[q.fov == 2].median()), 4))
O['event_angles'] = sorted(set(np.round(e.ang.dropna(), 0)))
tw = []
for a in e.ang.dropna():
    d = np.abs(((q.ang - a + 90) % 180) - 90); tw += list(q.g[d < 10])
O['quiet_twins_same_angle'] = dict(n=len(tw), median=round(float(np.median(tw)), 4), p2_5=round(float(np.percentile(tw, 2.5)), 3), min=round(float(np.min(tw)), 3),
    n_unique=len(set(tw)), min_unique=round(float(np.min(list(set(tw)))), 3))
# all pre-July quiet transits, regardless of angle
O['quiet_all'] = dict(n=int(len(q)), min=round(float(q.g.min()), 3), p2_5=round(float(np.percentile(q.g, 2.5)), 3), median=round(float(q.g.median()), 4))
O['event_fov'] = {int(k): dict(n=int(len(v)), median=round(float(v.median()), 3)) for k, v in e.groupby('fov').g}
# pair structure function within the event visit
m = e.mjd.to_numpy(); g = e.g.to_numpy(); s = e.gerr.to_numpy() * qs; rows = []
for i in range(len(m)):
    for j in range(i + 1, len(m)):
        rows.append(((m[j] - m[i]) * 24, abs(g[j] - g[i]), np.hypot(s[i], s[j])))
P = pd.DataFrame(rows, columns=['dt_h', 'dg', 'noise'])
bins = [(1.0, 2.5, '106min'), (5, 7.5, '6h'), (7.5, 30, '8-30h'), (30, 200, '>30h')]
O['structure_fn'] = {lab: dict(n=int(((P.dt_h > a) & (P.dt_h < b)).sum()),
     rms_dg=round(float(np.sqrt(np.mean(P.dg[(P.dt_h > a) & (P.dt_h < b)]**2))), 4),
     rms_noise=round(float(np.sqrt(np.mean(P.noise[(P.dt_h > a) & (P.dt_h < b)]**2))), 4)) for a, b, lab in bins}
O['event_rms_intrinsic'] = round(float(np.sqrt(max(np.var(g) - np.mean(s**2), 0))), 4)
json.dump(O, open('analysis/j0313_referee.json', 'w'), indent=1, default=float); print(json.dumps(O, indent=1, default=float))

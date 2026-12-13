"""Per-transit scan position angles from the Gaia DR4 commanded scan law (data/scanlaw/*.parquet, from
scripts/fetch_scanlaw.py), for sources whose epoch astrometry is unavailable.

For each G transit time t (g_obs_time, days since JD 2455197.5 TCB) take the scan-law sample nearest in time in
each field of view (bjd_fov1 / bjd_fov2 are the barycentric times for that field), keep the field whose centre is
closest to the star (must be < 1.5 deg), and interpolate its scan_angle (degrees, north through east).
The angle is returned mod 180, which is all the scan-angle (harmonic) tests need.

Library: angles(ra, dec, times) -> (angle_mod180, sep_deg, fov).
CLI:     scan_angle_law.py <source_id> [<source_id> ...] -> analysis/scan_angles/<sid>.csv and a harmonic summary
         (amplitude of rel flux vs 2*angle for undimmed transits, the quantity phot_g_harmonic_amplitude measures)."""
import sys, glob, os, numpy as np, pandas as pd, pyarrow.parquet as pq

_L = None
def _load():
    global _L
    if _L is None:
        t = pd.concat([pq.read_table(f).to_pandas() for f in sorted(glob.glob('data/scanlaw/*.parquet'))])
        _L = {}
        for i in (1, 2):
            d = t[[f'bjd_fov{i}', f'ra_fov{i}', f'dec_fov{i}', f'scan_angle_fov{i}']].dropna()
            d = d.sort_values(f'bjd_fov{i}')
            _L[i] = [d[c].to_numpy(np.float64) for c in d.columns]
    return _L

def _vec(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec)
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], -1)

def angles(ra, dec, times):
    L = _load(); times = np.asarray(times, float); u = _vec(ra, dec)
    best = np.full((len(times), 3), np.nan)          # angle, sep, fov
    for i in (1, 2):
        T, RA, DE, SA = L[i]
        k = np.clip(np.searchsorted(T, times), 1, len(T) - 1)
        k0, k1 = k - 1, k
        w = np.clip((times - T[k0]) / np.maximum(T[k1] - T[k0], 1e-9), 0, 1)
        ok = (T[k1] - T[k0]) < 1e-3                  # consecutive samples (no gap)
        sep = np.degrees(np.arccos(np.clip((_vec(RA[k0], DE[k0]) * u).sum(-1), -1, 1)))
        da = ((SA[k1] - SA[k0] + 180) % 360) - 180
        ang = (SA[k0] + w * da) % 180
        take = ok & (sep < 1.5) & ~(best[:, 1] <= sep)
        best[take] = np.c_[ang, sep, np.full(len(ang), i)][take]
    return best[:, 0], best[:, 1], best[:, 2]

def harmonic(rel, ang):
    ok = np.isfinite(rel) & np.isfinite(ang)
    X = np.c_[np.ones(ok.sum()), np.cos(np.radians(2 * ang[ok])), np.sin(np.radians(2 * ang[ok]))]
    c = np.linalg.lstsq(X, rel[ok], rcond=None)[0]
    return float(np.hypot(c[1], c[2]) / c[0]), float(np.degrees(np.arctan2(c[2], c[1])) / 2 % 180)

if __name__ == '__main__':
    from astropy.table import Table
    sys.path.insert(0, 'scripts'); sys.argv, ids = ['x'], [int(s) for s in sys.argv[1:]]
    import inject_v2 as I
    os.makedirs('analysis/scan_angles', exist_ok=True)
    pos = pd.read_csv('data/scan_targets.csv').set_index('source_id') if os.path.exists('data/scan_targets.csv') else None
    for sid in ids:
        p = I.load(sid); p = p[(p.g_flux > 0) & (p.g_n_obs >= 5)].copy(); p['rel'] = p.g_flux / p.g_flux.median()
        ra, dec = pos.loc[sid, ['ra', 'dec']] if pos is not None and sid in pos.index else (np.nan, np.nan)
        p['ang'], p['sep'], p['fov'] = angles(ra, dec, p.g_obs_time.to_numpy())
        p[['g_obs_time', 'rel', 'ang', 'sep', 'fov']].to_csv(f'analysis/scan_angles/{sid}.csv', index=False)
        print(sid, 'matched', np.isfinite(p.ang).sum(), '/', len(p), 'median sep', round(np.nanmedian(p.sep), 3),
              'harmonic(all) %.3f @ %.0f' % harmonic(p.rel.to_numpy(), p.ang.to_numpy()))

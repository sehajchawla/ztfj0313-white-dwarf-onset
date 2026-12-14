# ZTF J0313+5206: a precursor fade and an intermittent onset of a white dwarf's 2019 debris obscuration

**Sehaj Hitesh Chawla** (Independent Researcher) · ORCID [0009-0009-6806-8566](https://orcid.org/0009-0009-6806-8566)
**Craig Vander Galien** (Independent Researcher) · ORCID [0009-0002-7714-2210](https://orcid.org/0009-0002-7714-2210)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25173125.svg)](https://doi.org/10.5281/zenodo.25173125)

Cite all versions: [doi:10.5281/zenodo.25173125](https://doi.org/10.5281/zenodo.25173125) · version 1.0.0: [doi:10.5281/zenodo.25173126](https://doi.org/10.5281/zenodo.25173126)

The white dwarf **ZTF J0313+5206** (Gaia DR4 445943327607739520; G = 19.0; DA, no detected metals)
was found by [van Roestel et al. (2026)](https://arxiv.org/abs/2609.08923) to undergo a single,
irregular obscuration lasting about 70 days in 2019-2020, with a poorly sampled start. Combining
Gaia DR4 epoch photometry, ZTF and ATLAS, this repository shows what happened before and around
the onset, and afterwards.

![Light curves](figures/j0313_fig1.png)

*(a) 2014-2026: Gaia visit means, ZTF g and r differential photometry and ATLAS o in 60-day bins.
(b) 2019 October - 2020 February. (c) 2019 December 14-31; the grey band runs from the end of the
quiet December 19 ZTF run to the first faint Gaia transit. (d) The December 16 and 19 ZTF r runs.*

## Results

All fluxes are relative to the level before 2019 July. ZTF long-term values use differential
photometry against 22-31 steady stars on the same CCD quadrant.

**1. A precursor fade in 2019 August-November.** Gaia transit means in five broad time bins were 0.995-1.005
from 2014 to mid-2019 (1.6% robust scatter per transit), but the six transits in 2019 August-October average 0.967 ± 0.007. Medians of ZTF nightly means
in 2019 August-November are 0.956 ± 0.008 (r) and 0.950 ± 0.012 (g), while faint comparison stars stay
within 0.7% of unity; ATLAS o is consistent but weak (0.955 ± 0.018). The same months of 2018 were
normal, so this is not a seasonal calibration effect. Reproduced independently by C. Vander Galien
with a different comparison-star set.

**2. A short dip on 2019 December 16.** 51 ZTF r exposures from 03:33 to 04:06 UTC rise from 0.86
to 0.94, 12.3 ± 2.0% in a linear fit (6.1σ). Differential photometry gives the same rise. None of
14 faint comparison stars on the same exposures shows a trend beyond 1.5σ, and airmass changes by
only 0.036.

**3. A quiet run on December 19, then sustained dimming.** 142 ZTF r exposures from 03:33 to 05:05
UTC have a weighted mean of 0.967 ± 0.004 (± 0.033 with the night-to-night systematic), no trend and
χ²/ν = 0.59. Gaia's 29 transits from December 25 14:34 to December 29 20:38 UTC have a median of
0.879 (95%: 0.842-0.896) and range from 0.70 to 0.97. A damped-random-walk fit gives an intrinsic
rms of 5.8% and a correlation time of about 1.6 h (95% upper limit 5.4 h). Simulated nights drawn
from that fit are as flat and as bright as December 19 in at most 0.3% of trials (0.9% with fresh
noise at 0.77 times the quoted errors, matching the night's χ²/ν; at most 7.2% were as bright as observed and showed
no significant excess scatter). The gap from the quiet run to the first faint Gaia
transit is 6.4 days.

**4. A second, shallower dimming from 2024 December.** Medians of differential ZTF nightly means in
2025 January-September are 9.7 ± 2.0% (r) and 11.7 ± 2.2% (g) below 2024 July-November. The decline
starts in 2024 December; the star is low in 2025 January-March and, after the seasonal gap, again in
August-September. Van Roestel et al. find the star 2-9% fainter after the 2019
event; in our differential photometry this holds for r (2-4%) but not for g. ATLAS o is also low in 2025 and recovers during 2026.

**Checks against artefacts.** No other Gaia DR4 source lies within 10″ (the faint red star 2.6″
away noted by van Roestel et al. is not in DR4). Gaia transits before 2019 July within 10° of the
scan angles of the December 2019 visit have median 0.99 (minimum 0.96), and both Gaia fields of view
agree, so angle-dependent blending is unlikely to cause the December dimming. Every check and correction, including errors found and fixed in earlier
drafts, is listed in [REVIEW_LOG.md](REVIEW_LOG.md).

## Credit and prior reports
- Discovery of the obscuration event: van Roestel et al. 2026, arXiv:2609.08923.
- The December 2019 Gaia dimming was first noted publicly by C. Vander Galien in his Gaia DR4 search
  release, [wd-fading-gaia-dr4](https://github.com/CraigVG/wd-fading-gaia-dr4) (2026 December 5).
- The precursor fade, the December 16 dip, the December 19 test, the Gaia flicker timescale and the
  2025 dimming are new here. A Research Note of the AAS is in preparation.

## Reproducing the results
```bash
pip install -r requirements.txt
python3 scripts/j0313_onset_v2.py    # Gaia visits, DRW fit, ZTF nights, December 19 simulations, ATLAS
python3 scripts/j0313_ztf_diff.py    # differential ZTF r and the night-to-night systematic
python3 scripts/j0313_dec16.py       # December 16 and 19 within-run trends vs comparison stars
python3 scripts/j0313_precursor.py   # 2019 precursor (monthly medians)
python3 scripts/j0313_longterm.py    # 2014-2026: Gaia, ZTF g/r differential, ATLAS; the 2025 dimming
python3 scripts/j0313_figure.py      # figure -> figures/
```
These run offline from `data/` and write to `analysis/`. `scripts/j0313_referee.py` (scan-angle and
neighbour checks) also needs Gaia TAP access and the Gaia DR4 commanded scan law (about 0.5 GB,
`scripts/fetch_scanlaw.py`). Its output is in `analysis/j0313_referee.json`. `scripts/inject_v2.py`
is a minimal light-curve loader.

## Data and acknowledgments
- `data/lc/`: Gaia DR4 epoch photometry (ESA/Gaia/DPAC).
- `data/ztf/`: ZTF light curves from the NASA/IPAC Infrared Science Archive, for the star and 40
  comparison stars within 3′.
- `data/atlas/`: ATLAS forced photometry.

This work uses data from the European Space Agency mission Gaia, processed by the Gaia Data
Processing and Analysis Consortium (DPAC), from the Zwicky Transient Facility and from the Asteroid
Terrestrial-impact Last Alert System (ATLAS). Survey data remain under their original terms. Code is
MIT-licensed. Claude (Anthropic) assisted Chawla with code and drafting. OpenAI Codex assisted Vander
Galien's analysis and drafting. The authors take responsibility for the final text and results.

# Scores

**Test set.** 23 runs (00Z) from 28 Nov 2025 to 18 Dec 2026, F003–F048. **Truth:** HRRR 1-hour forecasts of hourly precipitation and type, averaged to 0.25°. HRRR is a high-resolution model, not observations. Nothing past F048 was scored.

**Caveat.** NOMADS keeps two days, so the AIGEFS half of these past cases came from NOAA's AWS archive, which holds a different version of AIGEFS than the operational one the viewer reads. The scores compare methods fairly, but are not scores of operational HGEFS.

## Typing each member against typing the ensemble mean

24 members (12 GEFS, 12 AIGEFS). Cells within 6°C of freezing with at least 0.5 mm in 3 hours. **Error** is half the summed absolute difference in the four type shares (0 perfect, 1 all wrong). The members column is without dynamic cooling except where noted.

| Cells | Count | Mean → members | Leading type right | Storms better |
|---|---|---|---|---|
| All near freezing | 240,022 | 0.133 → 0.132 | 88.4% → 88.3% | 61% |
| Freezing rain in HRRR | 10,835 | 0.484 → 0.435 | 50.1% → 53.5% | 100% |
| Sleet in HRRR | 1,518 | 0.604 → 0.533 | 9.9% → 13.7% | 89% |
| Mixed step in HRRR | 63,620 | 0.339 → 0.308 | 67.5% → 67.2% | 100% |
| Anafrontal changeover | 6,456 | 0.304 → 0.299 | 64.6% → 63.0% | 60% |
| Strong ascent and heavy precipitation, with dynamic cooling | 7,983 | 0.204 → 0.195 | 83.2% → 83.2% | 60% |

**Dynamic cooling** on the members cut the strong-ascent error from 0.211 to 0.195. The mean-based version already had it.

**Freezing line.** An almost sharp change at a 32°F wet-bulb caught more freezing rain than a gradual one (53.5% against 49.7%). The settings were chosen on these storms, so expect slightly smaller gains on new ones.

## PMM against the plain mean, 24-hour amounts (F024–F048)

| | Precipitation: mean | PMM | Snow water: mean | PMM |
|---|---|---|---|---|
| Storm maximum / HRRR (median storm) | 0.63 | 1.11 | 0.72 | 1.05 |
| Area of 1"+ / HRRR | 0.76 | 0.98 | 0.59 | 0.79 |
| Overlap of 1"+ areas (CSI) | 0.381 | 0.385 | 0.291 | 0.313 |
| Area of 0.01"+ / HRRR | 1.77 | 1.55 | 1.63 | 1.39 |
| RMSE | 0.151" | 0.162" | 0.057" | 0.060" |

PMM gives realistic peaks and heavy areas. RMSE rises 6–7% because misplaced heavy bands cost more when they are strong. Precipitation used a sorted local PMM on 41 members; snow water used the viewer's own PMM on 24. Snowfall depth was not scored.

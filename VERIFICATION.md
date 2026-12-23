# Precipitation type scores

**Test set.** 23 runs (00Z) from 28 Nov 2025 to 18 Dec 2026, F003–F048. NOMADS keeps HGEFS for two days, so past HGEFS means were rebuilt as the average of the archived GEFS mean and the mean of 10 AIGEFS members. **Truth:** HRRR 1-hour forecasts of hourly precipitation and type, averaged to 0.25° and weighted by amount over 3 hours. Cells within 6°C of freezing with at least 0.5 mm in both. HRRR is a high-resolution model, not observations.

**Error** is half the summed absolute difference in the four type shares (0 = perfect, 1 = completely wrong). "Before" is the first version of this viewer.

| Cells | Count | Error before → now | Leading type right | Storms better |
|---|---|---|---|---|
| All near freezing | 244,836 | 0.136 → 0.133 | 88.2% → 88.5% | 16 of 23 |
| Anafrontal changeover (cooling, changing to frozen) | 6,554 | 0.343 → 0.304 | 63.6% → 64.7% | 17 of 20 |
| Strong ascent and heavy precipitation | 7,983 | 0.215 → 0.204 | 81.7% → 83.2% | 13 of 20 |
| Mixed step in HRRR | 64,589 | 0.365 → 0.339 | 67.0% → 67.5% | 21 of 23 |
| Freezing rain in HRRR | 10,996 | 0.486 → 0.488 | 51.2% → 49.7% | 14 of 20 |
| Sleet in HRRR | 1,530 | 0.665 → 0.604 | 9.0% → 9.9% | 8 of 9 |

False freezing-rain cells fell from 39% to 36% of those forecast. Mixed cells cover 22% of the area (HRRR 26%, before 14%).

The few constants marked FIT in `physics.py` were chosen on these same storms, so expect slightly smaller gains on new ones.

**What each part did**

- **3-hourly GEFS columns.** In a test that predicted a known HGEFS time from the times 6 hours either side, the 925 mb temperature error fell from 1.5 to 0.34°C.
- **GEFS member types.** With each storm held out of the fit, squared error fell from 0.061 to 0.056.
- **Gradual freezing line.** Better in 17 of 23 storms. The center was then moved from −1 to −0.2°C, because −1°C missed more freezing rain.
- **Dynamic cooling.** Most of the gain comes from one storm, the 22 Feb 2026 nor'easter. Elsewhere it is close to neutral (8 storms better, 4 worse) and it did not improve scores when that storm was held out. A cooling term based on precipitation rate alone made held-out scores worse and was not used.
- **Snowfall depth** was not scored.

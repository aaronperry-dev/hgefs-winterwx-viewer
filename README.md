# HGEFS Winter Weather Viewer

GitHub Pages viewer for the ensemble mean of NOAA's **Hybrid GEFS (HGEFS)**: 31 GEFS members plus 31 AI-based AIGEFS members, 0.25°, four runs a day, 3-hour steps to F240. It maps precipitation type and rate, snowfall, sleet, freezing rain and total precipitation, in inches, with sea-level pressure (mb), 1000–500 mb thickness (dam) and wet-bulb lines.

## Set up

1. Create a public repo named `hgefs-winterwx-viewer` and push this folder to `main`. GitHub's web "Upload files" page skips the hidden `.github` folder. If you use it, add the workflow with **Add file → Create new file**, name it `.github/workflows/build.yml`, and paste the file in.
2. **Settings → Pages → Source: GitHub Actions.**
3. **Actions → Build and deploy HGEFS viewer → Run workflow.** It takes about 6 minutes.

The workflow runs three times after each 00/06/12/18Z cycle and stops early when the site already shows the newest one. If a download fails, the previous run stays online. No forecast data is committed.

Locally: `pip install -r requirements.txt`, `python build.py`, `python -m http.server`.

## What HGEFS provides, and what is derived

HGEFS is on NOMADS only (kept about two days), **every 6 hours**: there are no F003 or F009 files. It publishes the mean and spread, not the 62 members.

| Needed | Source |
|---|---|
| 6-hour precipitation, 2-m temperature, sea-level pressure | HGEFS `sfc.avg` |
| Temperature, height, humidity at 1000, 925, 850, 700, 600, 500, 400, 300 mb | HGEFS `pres.avg` |
| 850 mb vertical velocity (dynamic cooling) | HGEFS `pres.avg` |
| How each 6-hour total divides into two 3-hour amounts | GEFS-mean 3-hour precipitation (AWS). GEFS is half of HGEFS. The HGEFS total is never changed |
| Column at the in-between hours | A straight line between HGEFS times plus the GEFS mean's departure from its own straight line: 2-m and 1000–500 mb temperature and humidity, pressure, 850 mb vertical velocity |
| Surface pressure, 2-m humidity | Sea-level pressure with GFS terrain (`terrain_0p25.bin`); the humidity profile at that pressure |

If GEFS data is missing, those hours use straight lines and an even split, and the About panel says so.

## Precipitation type

Revised Bourgouin method (Birk et al. 2021, *Wea. Forecasting* 36, 425–438). Each column is scanned for wet-bulb melting energy (ME) and refreezing energy (RE), with a cloud-ice check, then the particle is followed from the top down.

**Changeovers inside a step.** Every 3-hour step is cut into ten 18-minute slices. The column is interpolated to each slice and typed, and the slice's liquid goes to the types found there. Rain for 90% of the step and snow for 10% gives 90% rain and 10% snow in every product. On the map, a second type with at least 10% of the liquid makes the step **Mixed**, colored by rate. Hover or tap for the shares.

**Fronts and anafrontal precipitation.** The 3-hourly GEFS columns set when the cold air arrives at each level. The liquid follows its trend through each step, so rain that ends as the cold arrives leaves little snow, while precipitation that continues behind the front goes from rain to ice or snow as the shallow cold air deepens.

**Dynamic cooling.** Under strong 850 mb ascent (ramping in from 0.9 to 1.5 Pa/s), a surface-based melting layer loses 4 J/kg of melting energy per mm/h of precipitation, up to 8 J/kg. Rain can then flip to snow under a heavy band. Warm layers aloft are not changed.

Choices that are not in the paper:

- **Shares.** The paper's scores can all reach 100% at once. Here the unclipped scores are normalized to add up to 1. For a surface melting layer the snow share is 95% at ME = 0.8 J/kg, 50% at 4.6 and 7% at 13.2, close to Bourgouin's (2000) limits.
- **Humidity.** Averaging 62 members dries the mean column, which would hide cloud ice. Relative humidity is scaled so the moistest layer from 925 to 400 mb is saturated over ice (at most ×1.8).
- **No melting layer over a sub-freezing surface is snow,** not freezing drizzle.
- **Freezing line.** Liquid changes from rain to freezing rain gradually around a −0.2°C surface wet-bulb, never above 0°C.
- **GEFS members' own types** get a 20% weight (10% with a warm layer aloft).
- **2-m temperature limits.** Freezing rain above +1°C and sleet above +3°C become rain.
- Steps with less than 0.012" show no type.

Scores against HRRR for 23 past cases are in `VERIFICATION.md`.

## Snowfall

Each slice's snow water × snow ratio × melting factor. The factor is 1 up to a 34.7°F surface wet-bulb and 0 from 37.4°F. **Kuchera** uses the warmest temperature between the surface and 500 mb, limited to 5:1–25:1. **13:1, 12:1 and 10:1** use the same accumulating snow water.

## Limits

- An ensemble mean smooths. Peak amounts are too low and light precipitation too widespread, more so with lead time.
- Shallow warm and cold layers are blurred by averaging and by the few pressure levels. Sleet and freezing rain are underdone.
- Sleet and freezing rain are inches of liquid, not depth or ice accretion.

## Files

`build.py` (pipeline), `hgefs_source.py` (downloads), `physics.py` (type and snowfall), `test_physics.py` (tests), `VERIFICATION.md` (scores), `index.html`, `app.js`, `style.css` (page), `basemap.*`, `leaflet.*`, `fflate.js`, `map-annotations.js` (shared with the other viewers), `make_terrain.py` (one-time terrain helper).

Data compiled and map created by Aaron Perry (aaronperry-dev.github.io). Licenses: `NOTICES.md`.

# HGEFS Winter Weather Viewer

GitHub Pages viewer for NOAA's **Hybrid GEFS (HGEFS)**, rebuilt from its 62 members: 31 GEFS and 31 AI-based AIGEFS. 0.25° maps, four runs a day, 3-hour steps to F240. Every member is typed on its own (rain, snow, sleet, freezing rain, mixed), then the amounts are combined with a local **probability-matched mean (PMM)**. The plain mean is a menu choice. Amounts are in inches; lines show sea-level pressure (mb), 1000–500 mb thickness (dam) and wet-bulb temperature.

## Set up

1. Create a public repo named `hgefs-winterwx-viewer` and push this folder to `main`. GitHub's web "Upload files" page skips the hidden `.github` folder. If you use it, add the workflow with **Add file → Create new file**, name it `.github/workflows/build.yml`, and paste the file in.
2. **Settings → Pages → Source: GitHub Actions.**
3. **Actions → Build and deploy HGEFS viewer → Run workflow.**

The workflow checks three times after each 00/06/12/18Z cycle and stops early when the site already shows the newest one. If a run fails, the previous one stays online. No forecast data is committed.

## How a run works

| Job | What it does |
|---|---|
| `plan.py` | Runs the tests, finds the newest cycle with all members posted |
| `shard.py` × 13, in parallel | Two jobs read and type the GEFS members, eleven the AIGEFS members |
| `combine.py` | Pools the members and computes the PMM for every product, window and hour |
| deploy | Publishes the page |

A failed group is left out as long as 20 members of each system remain; GEFS and AIGEFS always count half each. The About panel shows how many members were used.

**Speed.** Cells that cannot change phase (at or below freezing at every level, or at least 46°F at 2 m) skip the slicing. Heights come from temperature and humidity instead of being downloaded. The PMM matches histograms instead of sorting members around every point.

**Sources.** GEFS: NOAA's AWS bucket, 0.5°, 3-hourly, 12 pressure levels. AIGEFS: NOMADS, 0.25°, 6-hourly, 8 levels up to 300 mb, held to 100 requests a minute per job. NOAA's AWS bucket also has an AIGEFS (`EAGLE_ensemble`), but it is a different version of the model (about 4 mb apart by F120) and is not what HGEFS uses.

NOAA's own HGEFS files hold only the mean and spread of these members, every 6 hours, so they are not used. The rebuilt mean was compared with them (12Z 23 Dec 2026, F012–F048): domain liquid within 0.2%, pressure within 0.03 mb, 2-m temperature within 0.3°F.

Locally: `pip install -r requirements.txt`, `python shard.py --run <YYYYMMDDHH>`, `python combine.py`, `python -m http.server`.

## Precipitation type

Modified Birk et al. (2021, *Wea. Forecasting* 36, 425–438), the revised Bourgouin method: wet-bulb melting energy (ME) and refreezing energy (RE), with a cloud-ice check, following the particle from the top down.

- **Slices.** Every 3-hour step is cut into ten 18-minute slices. The column is typed in each, and the slice's liquid goes to the types found there.
- **Fronts and anafrontal precipitation.** Liquid follows its trend through each step, so rain ending as the cold arrives leaves little snow, and precipitation continuing behind the front goes from rain to ice or snow. The in-between hours of the 6-hourly AIGEFS follow the 3-hourly GEFS mean's departures from a straight line, and its split of each 6-hour total.
- **Dynamic cooling.** Under strong 850 mb ascent (ramping in from 0.9 to 1.5 Pa/s), a surface-based melting layer loses 4 J/kg of melting energy per mm/h, up to 8 J/kg. Warm layers aloft are not changed.
- **On the map.** Each member's step is rain, snow, sleet, freezing rain, or mixed (a second type has at least 10% of its liquid). The map shows the category carrying the most liquid. It shows **Mixed** when that is mixed, or when no category has half.

Not in the paper: the unclipped scores are normalized into shares that add up to 1; humidity is scaled so the moistest layer from 925 to 400 mb is saturated over ice; a column with no melting layer over a sub-freezing surface is snow, not freezing drizzle; freezing rain above 1°C and sleet above 3°C at 2 m become rain; and the slices, trends and cooling above.

## Amounts

- **PMM.** The mean decides where precipitation falls. Its values are replaced, rank for rank, by the members' pooled values within about 14° (Ebert 2001; local version). It is computed for each window separately, because PMMs of short windows do not add up to a longer one.
- **Snowfall.** Snow water × ratio × melting factor, per slice and member. The factor is 1 up to a 34.7°F surface wet-bulb and 0 from 37.4°F. **Kuchera** is limited to 5:1–25:1. **13:1, 12:1 and 10:1** use the same accumulating snow water.
- **Sleet and freezing rain** are inches of liquid, not depth or ice accretion.

## Animated GIF

**GIF** saves the current map, product and lines for the hours you pick, in a fixed shape (4:3, 5:4, 16:9, 1:1, 4:5 or 9:16) and size. It is made in the browser: the map is redrawn at the picture's own size, so a phone and a desktop give the same result. The encoder (`gif.js`, from ensemble-mslp) keeps exact colors with no dithering and stores only what changes between frames. Above 10 MB it steps down in fine detail.

## Limits

- PMM restores amounts, not placement: a misplaced band stays misplaced, only stronger.
- Light precipitation is still too widespread.
- Freezing rain is caught about half the time and sleet rarely. See `VERIFICATION.md`.

## Files

`plan.py`, `shard.py`, `combine.py` (jobs), `members.py`, `hgefs_source.py` (downloads), `physics.py` (type and snowfall), `pmm.py`, `test_physics.py`, `index.html`, `app.js`, `gif.js`, `style.css` (page), `basemap.*`, `leaflet.*`, `fflate.js`, `map-annotations.js` (shared with the other viewers), `make_terrain.py` (one-time terrain helper).

Data compiled and map created by Aaron Perry (aaronperry-dev.github.io). Licenses: `NOTICES.md`.

/* HGEFS Winter Weather Viewer.
 * Same map, layout and conventions as the AIFS + AIGFS, Live Radar and Winter Weather Blender pages: the self-drawn vector basemap
 * (basemap.js), boundaries and place names above the forecast colors, a floating legend (click to minimize), the value next to the
 * cursor, and the NWS Boston/Taunton snow and precipitation legends.
 * fNNN frames hold ensemble-mean run totals (any window is the difference of two) and the members' precipitation types; wHHH_fNNN frames
 * hold the probability-matched mean of each window (see combine.py). */
'use strict';
(function () {
const $ = (s) => document.querySelector(s);
const U = MapAnnotations;
const CREDIT = 'Data compiled and map created by Aaron Perry (aaronperry-dev.github.io)';
const FONT = '"Segoe UI", system-ui, -apple-system, "Helvetica Neue", Arial, sans-serif';

// ---------------------------------------------------------------- color ramps (shared with the other projects)
const TYPES = [          // same order as physics.py
  { key: 'rain', name: 'Rain', colors: ['#c7e9c0', '#a1d99b', '#41ab5d', '#006d2c', '#ffff3b', '#ffb000', '#ff6a00', '#e31a1c', '#99000d', '#ee16f5'] },
  { key: 'swe', name: 'Snow', colors: ['#93d7ff', '#6ab7ff', '#4299ff', '#2885ff', '#005ef5', '#0050e1', '#003cc0', '#002eab', '#001a8d', '#00076c'] },
  { key: 'sleet', name: 'Sleet', colors: ['#f9ddcc', '#f9c5b7', '#f9aca0', '#f99f94', '#f88d85', '#f98078', '#f8766f', '#f96963', '#e0443f', '#a50f15'] },
  { key: 'fzra', name: 'Freezing rain', colors: ['#fc92ef', '#f386e9', '#eb78df', '#e36cd7', '#dc5fcf', '#d14dc3', '#c740ba', '#b524a7', '#a9119b', '#5e0881'] },
];
const MIXED = { name: 'Mixed', colors: ['#ffe6a8', '#ffd27a', '#ffc04d', '#ffb000', '#f59a00', '#e68200', '#cc6a00', '#b35400', '#8f3f00', '#6b2c00'] };
const LEGEND_TYPES = [...TYPES, MIXED];
const RATE_BINS = [0.004, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5];
const RATE_TICKS = ['Tr', '.02', '.04', '.07', '.10', '.15', '.20', '.30', '.40', '.50+'];
// Same scales as the AIFS + AIGFS viewer: snow by its snowfall rate (Kuchera ratio), everything else by its liquid rate.
const SNOW = 1, SNOW_RATE_BINS = [0.02, 0.1, 0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4], SNOW_RATE_TICKS = ['Tr', '.1', '.25', '.5', '.75', '1', '1.5', '2', '3', '4+'];
const rateTicks = (t) => (t === SNOW ? SNOW_RATE_TICKS : RATE_TICKS);
const MIXED_BELOW = 0.5;          // no single type carries half of the members' liquid: drawn as mixed
const PRODUCTS = {
  ptype: { title: 'Precip Type & Rate', pmm: 'precip', keys: ['rain', 'swe', 'sleet', 'fzra'] },
  snow: { title: 'Snowfall', pmm: 'snow', keys: ['snow'], bins: [0.1, 1, 2, 3, 4, 6, 8, 12, 18, 24, 30, 36],
    colors: ['#bdd7e7', '#6baed6', '#3182bd', '#08519c', '#082694', '#ffff96', '#ffc400', '#ff8700', '#db1400', '#9e0000', '#690000', '#360000'] },
  sleet: { title: 'Sleet', pmm: 'sleet', keys: ['sleet'], bins: [0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1, 1.5],
    colors: ['#f9ddcc', '#f9c5b7', '#f9aca0', '#f98078', '#f96963', '#e8433f', '#c92a2a', '#8f1a1a'] },
  fzra: { title: 'Freezing Rain', pmm: 'fzra', keys: ['fzra'], bins: [0.01, 0.05, 0.1, 0.15, 0.25, 0.35, 0.5, 0.75, 1],
    colors: ['#f9c6f3', '#fc92ef', '#eb78df', '#dc5fcf', '#c740ba', '#b524a7', '#a9119b', '#8f0c91', '#5e0881'] },
  precip: { title: 'Total Precipitation', pmm: 'precip', keys: ['rain', 'swe', 'sleet', 'fzra'], bins: [0.01, 0.1, 0.25, 0.5, 1, 1.5, 2, 3, 4, 6, 8, 10, 15, 20, 30],
    colors: ['#c7e9c0', '#a1d99b', '#74c476', '#31a353', '#006d2c', '#ffff8a', '#ffcc4f', '#fe8d3c', '#fc4e2a', '#d61a1c', '#ad0026', '#700026', '#3b0030', '#4c0073', '#ffdbff'] },
};
const STAT = { pmm: 'PMM', mean: 'Mean' }, CATS = ['c_rain', 'c_snow', 'c_sleet', 'c_fzra', 'c_mixed'];
const SLR = { kuchera: 'Kuchera ratio', 13: '13:1', 12: '12:1', 10: '10:1' };
const rgb = (h) => [parseInt(h.slice(1, 3), 16), parseInt(h.slice(3, 5), 16), parseInt(h.slice(5, 7), 16)];
const pad3 = (h) => String(h).padStart(3, '0');
const binOf = (bins, v) => { let k = -1; while (k + 1 < bins.length && v >= bins[k + 1]) k++; return k; };
for (const p of [...LEGEND_TYPES, ...Object.values(PRODUCTS)]) if (p.colors) p.rgb = p.colors.map(rgb);

// ---------------------------------------------------------------- contour lines
const RED = '#e31a1c', BLUE = '#1f4fd8';
const ISOBAR_MB = 4, THK_INT = 6, THK_REF = 540;
const LINES = {          // drawn bottom to top; tags of later fields get first pick of the room
  thickness: { name: '1000–500 mb', field: 'thk', width: 1.1, smooth: 1 },
  mslp: { name: 'Pressure', field: 'msl', width: 1.1, color: '#263238', smooth: 2 },
  warm: { name: 'Aloft Tw', field: 'twmax', width: 1.6, dash: [9, 5], smooth: 1, mask: true, levels: [[28, BLUE, '28°F aloft'], [32, RED, '32°F aloft']] },
  tw: { name: 'Surface Tw', field: 'tw2m', width: 1.6, smooth: 1, mask: true, levels: [[28, BLUE, '28°F'], [32, RED, '32°F']] },
};
const thkStyle = (lvl, dark) => lvl === THK_REF ? { color: dark ? '#c084fc' : '#5b21b6', width: 2, dash: [] }
  : { color: lvl < THK_REF ? (dark ? '#60a5fa' : '#1d4ed8') : (dark ? '#f87171' : '#b91c1c'), width: 1, dash: [6, 4] };

const REGIONS = {
  conus: [[24.5, -124.5], [49.5, -67]], nne: [[42.7, -73.5], [47.5, -66.9]], newengland: [[40.9, -73.8], [47.5, -66.9]], northeast: [[38.8, -80.6], [47.5, -66.9]],
  midatlantic: [[36.5, -83.5], [42.5, -73.8]], southeast: [[24.5, -92], [37, -75.5]], midwest: [[37, -97.5], [49.5, -80.5]], nplains: [[40, -111], [49.5, -92]],
  splains: [[25.8, -107], [40, -91]], rockies: [[36.5, -117], [49, -102]], southwest: [[31, -124.5], [42, -103]], northwest: [[41.5, -125], [49.5, -110]],
};

// ---------------------------------------------------------------- state
const S = {
  m: null, stepIdx: 0, product: 'ptype', windowH: 24, slr: 'kuchera', stat: 'pmm', opacity: 0.88, cells: false, utc: false, theme: 'light', playing: false,
  // lines on for precip type, only station values on for the totals; each product remembers its own
  overBy: { ptype: new Set(['mslp', 'hl', 'thickness']), snow: new Set(['stations']), sleet: new Set(['stations']), fzra: new Set(['stations']), precip: new Set(['stations']) },
  get over() { return this.overBy[this.product]; },
  cache: new Map(), contourCache: new Map(), requestId: 0, loading: false,
  frame: null, grid: null, parts: null, snowfall: null, max: 0, hours: 0, iso: {}, hl: [], point: null,
};
const has = (name) => !!(S.frame && S.frame[name] && S.frame[name].some(Number.isFinite));
const fmtOf = () => (S.product === 'snow' ? U.snow : U.precip);

function smoothGrid(src, nx, ny, passes, preserveMask=false) {
  let cur = new Float32Array(src);
  let tmp = new Float32Array(nx * ny);
  for (let p = 0; p < passes; p++) {
    for (let y = 0; y < ny; y++) {
      const y0 = Math.max(0, y - 1);
      const y1 = Math.min(ny - 1, y + 1);
      for (let x = 0; x < nx; x++) {
        const x0 = Math.max(0, x - 1);
        const x1 = Math.min(nx - 1, x + 1);
        if(preserveMask&&!Number.isFinite(src[y*nx+x])){tmp[y*nx+x]=NaN;continue;}
        let sum = 0;
        let wsum = 0;
        for (let yy = y0; yy <= y1; yy++) {
          const wy = yy === y ? 2 : 1;
          for (let xx = x0; xx <= x1; xx++) {
            const v = cur[yy * nx + xx];
            if (Number.isFinite(v)) {
              const w = wy * (xx === x ? 2 : 1);
              sum += v * w;
              wsum += w;
            }
          }
        }
        tmp[y * nx + x] = wsum > 0 ? sum / wsum : NaN;
      }
    }
    const sw = cur;
    cur = tmp;
    tmp = sw;
  }
  return cur;
}

// Marching squares edge lookup: corners (tl=8, tr=4, br=2, bl=1)
// Edges: 0=top(tl-tr), 1=right(tr-br), 2=bottom(bl-br), 3=left(tl-bl)
const MS_EDGES = {
  0: [],
  1: [[3, 2]],
  2: [[2, 1]],
  3: [[3, 1]],
  4: [[0, 1]],
  5: [[3, 0], [2, 1]],
  6: [[0, 2]],
  7: [[3, 0]],
  8: [[0, 3]],
  9: [[0, 2]],
  10: [[0, 1], [3, 2]],
  11: [[0, 1]],
  12: [[1, 3]],
  13: [[1, 2]],
  14: [[2, 3]],
  15: [],
};

function buildContours(field, g, intervalHpa, explicitLevels = null) {
  const nx = g.nx;
  const ny = g.ny;
  let minV = Infinity;
  let maxV = -Infinity;
  for (let i = 0; i < field.length; i++) {
    const v = field[i];
    if (Number.isFinite(v)) {
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
  }
  if (!Number.isFinite(minV)) return [];

  const levelsToBuild = Array.isArray(explicitLevels)
    ? explicitLevels.filter((v) => v >= minV && v <= maxV)
    : (() => {
        const arr = [];
        const startLvl = Math.ceil(minV / intervalHpa) * intervalHpa;
        const endLvl = Math.floor(maxV / intervalHpa) * intervalHpa;
        for (let l = startLvl; l <= endLvl; l += intervalHpa) arr.push(l);
        return arr;
      })();
  const results = [];

  const interp = (a, b, lvl) => {
    const d = b - a;
    if (Math.abs(d) < 1e-6) return 0.5;
    return Math.max(0, Math.min(1, (lvl - a) / d));
  };

  const edgePoint = (edge, x, y, tl, tr, br, bl, lvl) => {
    if (edge === 0) return [g.lon_min + (x + interp(tl, tr, lvl)) * g.dx, g.lat_max - y * g.dy];
    if (edge === 1) return [g.lon_min + (x + 1) * g.dx, g.lat_max - (y + interp(tr, br, lvl)) * g.dy];
    if (edge === 2) return [g.lon_min + (x + interp(bl, br, lvl)) * g.dx, g.lat_max - (y + 1) * g.dy];
    return [g.lon_min + x * g.dx, g.lat_max - (y + interp(tl, bl, lvl)) * g.dy];
  };

  const keyOf = (pt) => `${Math.round(pt[0] * 1000)},${Math.round(pt[1] * 1000)}`;

  for (const lvl of levelsToBuild) {
    const segs = [];
    for (let y = 0; y < ny - 1; y++) {
      const row = y * nx;
      for (let x = 0; x < nx - 1; x++) {
        const tl = field[row + x];
        const tr = field[row + x + 1];
        const bl = field[row + nx + x];
        const br = field[row + nx + x + 1];
        if (!Number.isFinite(tl) || !Number.isFinite(tr) || !Number.isFinite(bl) || !Number.isFinite(br)) {
          continue;
        }
        let mask = 0;
        if (tl >= lvl) mask |= 8;
        if (tr >= lvl) mask |= 4;
        if (br >= lvl) mask |= 2;
        if (bl >= lvl) mask |= 1;
        const pairs = MS_EDGES[mask];
        if (!pairs || pairs.length === 0) continue;
        for (let k = 0; k < pairs.length; k++) {
          const p0 = edgePoint(pairs[k][0], x, y, tl, tr, br, bl, lvl);
          const p1 = edgePoint(pairs[k][1], x, y, tl, tr, br, bl, lvl);
          segs.push([p0, p1]);
        }
      }
    }
    if (segs.length === 0) continue;

    // Chain connected segments into continuous polylines for crisp inline labeling
    const adj = new Map();
    segs.forEach((seg, idx) => {
      const k0 = keyOf(seg[0]);
      const k1 = keyOf(seg[1]);
      if (!adj.has(k0)) adj.set(k0, []);
      if (!adj.has(k1)) adj.set(k1, []);
      adj.get(k0).push(idx);
      adj.get(k1).push(idx);
    });

    const used = new Uint8Array(segs.length);
    const paths = [];
    for (let i = 0; i < segs.length; i++) {
      if (used[i]) continue;
      used[i] = 1;
      const path = [segs[i][0], segs[i][1]];

      // Extend forward
      let headKey = keyOf(path[path.length - 1]);
      while (true) {
        const list = adj.get(headKey);
        let nextIdx = -1;
        if (list) {
          for (let j = 0; j < list.length; j++) {
            if (!used[list[j]]) { nextIdx = list[j]; break; }
          }
        }
        if (nextIdx === -1) break;
        used[nextIdx] = 1;
        const s = segs[nextIdx];
        if (keyOf(s[0]) === headKey) {
          path.push(s[1]);
          headKey = keyOf(s[1]);
        } else {
          path.push(s[0]);
          headKey = keyOf(s[0]);
        }
      }

      // Extend backward
      let tailKey = keyOf(path[0]);
      const back = [];
      while (true) {
        const list = adj.get(tailKey);
        let nextIdx = -1;
        if (list) {
          for (let j = 0; j < list.length; j++) {
            if (!used[list[j]]) { nextIdx = list[j]; break; }
          }
        }
        if (nextIdx === -1) break;
        used[nextIdx] = 1;
        const s = segs[nextIdx];
        if (keyOf(s[0]) === tailKey) {
          back.push(s[1]);
          tailKey = keyOf(s[1]);
        } else {
          back.push(s[0]);
          tailKey = keyOf(s[0]);
        }
      }

      const full = back.reverse().concat(path);
      if (full.length >= 4) paths.push(full);
    }

    if (paths.length > 0) results.push({ level: lvl, paths });
  }
  return results;
}

function findHighLowCenters(field, g) {
  const nx = g.nx;
  const ny = g.ny;
  const rLocal = 5;    // +/- 1.25 deg strict local extremum
  const rRing = 10;    // +/- 2.50 deg prominence check
  const minProm = 1.2; // hPa prominence threshold
  const margin = rLocal; // neighbourhood stays inside the grid (no row wrap-around at the east/west edges)
  const minSep = 14;   // ~3.5 deg non-max suppression

  const highs = [];
  const lows = [];

  for (let y = margin; y < ny - margin; y++) {
    for (let x = margin; x < nx - margin; x++) {
      const v = field[y * nx + x];
      if (!Number.isFinite(v)) continue;

      let isMax = true;
      let isMin = true;
      for (let dy = -rLocal; dy <= rLocal && (isMax || isMin); dy++) {
        for (let dx = -rLocal; dx <= rLocal; dx++) {
          if (dx === 0 && dy === 0) continue;
          const nb = field[(y + dy) * nx + (x + dx)];
          if (!Number.isFinite(nb)) { isMax = false; isMin = false; break; }
          if (nb >= v) isMax = false;
          if (nb <= v) isMin = false;
        }
      }
      if (!isMax && !isMin) continue;

      // Compute perimeter ring mean for synoptic prominence
      let rSum = 0;
      let rCnt = 0;
      const y0 = Math.max(0, y - rRing);
      const y1 = Math.min(ny - 1, y + rRing);
      const x0 = Math.max(0, x - rRing);
      const x1 = Math.min(nx - 1, x + rRing);
      for (let xx = x0; xx <= x1; xx += 2) {
        const va = field[y0 * nx + xx];
        const vb = field[y1 * nx + xx];
        if (Number.isFinite(va)) { rSum += va; rCnt++; }
        if (Number.isFinite(vb)) { rSum += vb; rCnt++; }
      }
      for (let yy = y0; yy <= y1; yy += 2) {
        const va = field[yy * nx + x0];
        const vb = field[yy * nx + x1];
        if (Number.isFinite(va)) { rSum += va; rCnt++; }
        if (Number.isFinite(vb)) { rSum += vb; rCnt++; }
      }
      if (rCnt === 0) continue;
      const rMean = rSum / rCnt;

      if (isMax && v - rMean >= minProm) {
        highs.push({ type: "H", val: v, prom: v - rMean, x, y, lon: g.lon_min + x * g.dx, lat: g.lat_max - y * g.dy });
      } else if (isMin && rMean - v >= minProm) {
        lows.push({ type: "L", val: v, prom: rMean - v, x, y, lon: g.lon_min + x * g.dx, lat: g.lat_max - y * g.dy });
      }
    }
  }

  const suppress = (cands) => {
    cands.sort((a, b) => b.prom - a.prom);
    const kept = [];
    for (const c of cands) {
      if (kept.every((k) => Math.hypot(k.x - c.x, k.y - c.y) >= minSep)) {
        kept.push(c);
      }
      if (kept.length >= 6) break;
    }
    return kept;
  };

  const kept = suppress(highs).concat(suppress(lows));
  // The deepest low and strongest high in the domain always get a symbol when they are true closed centers
  // (an interior local extreme, not a value pressed against the domain edge), even if their prominence is weak.
  for (const type of ['L', 'H']) {
    let bi = -1;
    for (let i = 0; i < field.length; i++) {
      const v = field[i]; if (!Number.isFinite(v)) continue;
      if (bi < 0 || (type === 'L' ? v < field[bi] : v > field[bi])) bi = i;
    }
    if (bi < 0) continue;
    const x = bi % nx, y = Math.floor(bi / nx);
    if (x < 2 || y < 2 || x > nx - 3 || y > ny - 3) continue;
    const c = { type, val: field[bi], prom: Infinity, x, y, lon: g.lon_min + x * g.dx, lat: g.lat_max - y * g.dy, global: true };
    const near = kept.findIndex((k) => k.type === type && Math.hypot(k.x - x, k.y - y) < minSep);
    if (near >= 0) kept[near] = c; else kept.push(c);          // the symbol sits on the true minimum / maximum
  }
  return kept;
}

// ---------------------------------------------------------------- frames
function lruSet(cache, key, value, limit) {
  cache.delete(key); cache.set(key, value);
  while (cache.size > limit) cache.delete(cache.keys().next().value);
}
function decodeFrame(raw, fields, m) {
  const n = m.grid.nx * m.grid.ny, f = {}, view = raw.buffer.slice(raw.byteOffset, raw.byteOffset + raw.byteLength), ctor = { '<u2': Uint16Array, '<i2': Int16Array, u1: Uint8Array };
  let o = 0;
  for (const [name, dtype, unit] of fields) {
    const a = new ctor[dtype](view, o, n), out = new Float32Array(n); o += a.byteLength;
    for (let i = 0; i < n; i++) out[i] = dtype === '<i2' && a[i] === m.missing ? NaN : a[i] * unit;
    f[name] = out;
  }
  if (o !== view.byteLength) throw Error('unexpected frame size');
  return f;
}
function load(name, fields) {
  const m = S.m, key = `${m.version}|${name}`;
  if (!S.cache.has(key)) {
    const p = fetch(`data/${m.cycle}/${name}.bin?v=${m.version}`).then(async (r) => {
      if (!r.ok) throw Error(`HTTP ${r.status}`);
      return decodeFrame(fflate.gunzipSync(new Uint8Array(await r.arrayBuffer())), fields, m);
    });
    p.catch(() => S.cache.delete(key));
    S.cache.set(key, p);
  }
  lruSet(S.cache, key, S.cache.get(key), 40);
  return S.cache.get(key);
}
async function loadFrame(step) {          // ensemble mean; step 0 = zeros (run totals start there)
  const m = S.m;
  if (step === 0) return Object.fromEntries(m.fields.map(([k]) => [k, new Float32Array(m.grid.nx * m.grid.ny)]));
  const f = await load(`f${pad3(step)}`, m.fields); f.step = step;
  return f;
}
// Probability-matched mean of the `hours` ending at `step`. A window that reaches back past F000 is the run total (w000).
const loadPmm = (step, hours) => load(`w${pad3(hours && hours < step ? hours : hours === 3 ? 3 : 0)}_f${pad3(step)}`, S.m.pmm_fields);
// Amounts between two frames, inches. Snowfall uses the chosen ratio: Kuchera is integrated in the pipeline, fixed ratios
// multiply the snow water that accumulates.
function between(b, a, key) {
  const fixed = key === 'snow' && S.slr !== 'kuchera', k = fixed ? 'stick' : key, r = fixed ? +S.slr : 1, x = b[k], y = a[k], out = new Float32Array(x.length);
  for (let i = 0; i < out.length; i++) out[i] = Math.max(0, x[i] - y[i]) * r;
  return out;
}
const sumOf = (list) => { const out = new Float32Array(list[0].length); for (const a of list) for (let i = 0; i < out.length; i++) out[i] += a[i]; return out; };

// ---------------------------------------------------------------- map and its panes
const map = L.map('map', { minZoom: 3, maxZoom: 10, zoomSnap: 0.5, zoomDelta: 0.5, wheelPxPerZoomLevel: 90, zoomAnimation: false, fadeAnimation: false, markerZoomAnimation: false });
for (const [n, z] of [['base', 200], ['wx', 250], ['iso', 280], ['bnd', 300], ['tags', 320]]) { const p = map.createPane(n); p.style.zIndex = z; p.style.pointerEvents = 'none'; }
map.fitBounds(REGIONS.conus);
map.setMaxBounds([[15, -140], [59, -50]]);
L.control.scale({ metric: false, position: 'bottomright' }).addTo(map);
map.attributionControl.setPrefix(false);
map.attributionControl.addAttribution(`NOAA/NCEP GEFS and AIGEFS &middot; Natural Earth &middot; GeoNames &middot; ${CREDIT}`);
BM.init(map);
BM.load('basemap.json');

function makeCanvas(pane, cls) { const c = document.createElement('canvas'); c.className = cls; c.style.position = 'absolute'; map.getPane(pane).appendChild(c); return c; }
function fit(c) {          // canvas exactly over the map window; returns a context in CSS pixels
  const size = map.getSize(), dpr = Math.min(window.devicePixelRatio || 1, 2);
  c.width = Math.max(1, Math.round(size.x * dpr)); c.height = Math.max(1, Math.round(size.y * dpr));
  c.style.width = `${size.x}px`; c.style.height = `${size.y}px`;
  L.DomUtil.setPosition(c, map.containerPointToLayerPoint([0, 0]));
  const ctx = c.getContext('2d'); ctx.setTransform(dpr, 0, 0, dpr, 0, 0); ctx.clearRect(0, 0, size.x, size.y);
  return { ctx, W: size.x, H: size.y };
}

const wxCanvas = makeCanvas('wx', 'wx-canvas'), isoCanvas = makeCanvas('iso', 'iso-canvas'), tagCanvas = makeCanvas('tags', 'tag-canvas');

// ---------------------------------------------------------------- forecast colors
function colorOf(v) { const p = PRODUCTS[S.product], k = Number.isFinite(v) ? binOf(p.bins, v) : -1; return k < 0 ? null : p.rgb[k]; }
// Precipitation type at one screen pixel: the members' categories (rain, snow, sleet, freezing rain, mixed), each a share of their
// liquid, are interpolated and the largest one sets the colors. With no category at MIXED_BELOW the types are too split: mixed.
const cat = [0, 0, 0, 0, 0];
const leading = () => { let top = 0, sum = 0; for (let t = 0; t < 5; t++) { sum += cat[t]; if (cat[t] > cat[top]) top = t; } return cat[top] < MIXED_BELOW * sum ? 4 : top; };
function typeColor(liquid, snowfall) {          // 3-hour amounts, inches; snow that mostly melts on landing still gets the first snow color
  const t = leading(), k = t === SNOW ? Math.max(0, binOf(SNOW_RATE_BINS, snowfall / 3)) : binOf(RATE_BINS, liquid / 3);
  return k < 0 ? null : LEGEND_TYPES[t].rgb[k];
}
let offCanvas = null;
function drawWx() {
  const { ctx, W, H } = fit(wxCanvas);
  wxCanvas.style.opacity = String(S.opacity);
  if (!S.frame || !S.grid) return;
  const g = S.m.grid, grid = S.grid, parts = S.product === 'ptype' ? S.parts : null, min = parts ? S.m.wet_in * 0.999 : PRODUCTS[S.product].bins[0];
  const z = map.getZoom(), worldSize = 256 * Math.pow(2, z), org = map.getPixelOrigin(), tl = map.containerPointToLayerPoint([0, 0]), ox = org.x + tl.x, oy = org.y + tl.y;
  const step = z >= 6 || parts ? 1 : 2, rw = Math.ceil(W / step), rh = Math.ceil(H / step);
  offCanvas = offCanvas || document.createElement('canvas');
  if (offCanvas.width !== rw || offCanvas.height !== rh) { offCanvas.width = rw; offCanvas.height = rh; }
  const octx = offCanvas.getContext('2d'), img = octx.createImageData(rw, rh), d = img.data, cols = new Array(rw);
  for (let px = 0; px < rw; px++) {
    const lon = (ox + px * step) / worldSize * 360 - 180;
    if (lon < g.lon_min || lon > g.lon_max) continue;
    const fx = (lon - g.lon_min) / g.dx, x0 = Math.min(g.nx - 1, Math.floor(fx)), t = fx - x0;
    cols[px] = [x0, Math.min(g.nx - 1, x0 + 1), S.cells ? Math.round(t) : t];
  }
  for (let py = 0; py < rh; py++) {
    const lat = Math.atan(Math.sinh(Math.PI * (1 - 2 * (oy + py * step) / worldSize))) * 180 / Math.PI;
    if (lat > g.lat_max || lat < g.lat_min) continue;
    const fy = (g.lat_max - lat) / g.dy, y0 = Math.min(g.ny - 1, Math.floor(fy)), y1 = Math.min(g.ny - 1, y0 + 1), ty = S.cells ? Math.round(fy - y0) : fy - y0;
    for (let px = 0; px < rw; px++) {
      const c = cols[px]; if (!c) continue;
      const i00 = y0 * g.nx + c[0], i01 = y0 * g.nx + c[1], i10 = y1 * g.nx + c[0], i11 = y1 * g.nx + c[1], tx = c[2];
      const at = (a) => (a[i00] * (1 - tx) + a[i01] * tx) * (1 - ty) + (a[i10] * (1 - tx) + a[i11] * tx) * ty;
      const v = at(grid);
      if (!(v >= min)) continue;
      let col;
      if (parts) { for (let t = 0; t < 5; t++) cat[t] = at(parts[t]); col = typeColor(v, at(S.snowfall)); } else col = colorOf(v);
      if (!col) continue;
      const o = (py * rw + px) * 4; d[o] = col[0]; d[o + 1] = col[1]; d[o + 2] = col[2]; d[o + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offCanvas, 0, 0, rw * step, rh * step);
}

// ---------------------------------------------------------------- contours
const frameKey = () => `${S.m.version}|${S.frame.step}`;
function contoursFor(key) {          // [{level, color, width, dash, tag, paths}] for one overlay, cached per frame
  const spec = LINES[key], f = S.frame, g = S.m.grid, field = f[spec.field];
  if (!field) return [];
  const ck = `${frameKey()}:${key}:${S.theme}`;
  if (S.contourCache.has(ck)) return S.contourCache.get(ck);
  const sm = smoothGrid(field, g.nx, g.ny, spec.smooth, !!spec.mask);
  let out;
  if (key === 'thickness') out = buildContours(sm, g, THK_INT).filter((c) => c.level >= 468 && c.level <= 600)
    .map((c) => Object.assign(thkStyle(c.level, S.theme === 'dark'), { level: c.level, paths: c.paths, tag: `${c.level} dam`, prio: c.level === THK_REF ? 3 : 1 }));
  else if (key === 'mslp') out = buildContours(sm, g, ISOBAR_MB).map((c) => ({ level: c.level, paths: c.paths, color: S.theme === 'dark' ? '#cfd8dc' : spec.color, width: spec.width, dash: [], tag: `${Math.round(c.level)} mb`, prio: 2 }));
  else out = spec.levels.map(([lvl, color, tag]) => { const c = buildContours(sm, g, 1, [lvl])[0]; return c && { level: lvl, paths: c.paths, color, width: spec.width, dash: spec.dash || [], tag, prio: 4 }; }).filter(Boolean);
  lruSet(S.contourCache, ck, out, 60);
  return out;
}
const shownLines = () => (S.frame ? Object.keys(LINES).filter((k) => S.over.has(k) && has(LINES[k].field)) : []);

function drawIso() {
  const { ctx, W, H } = fit(isoCanvas), bounds = { l: 0, r: W, t: 0, b: H }, tags = [];
  const visible = { tw: 0, warm: 0, mslp: 0, thickness: 0 };
  S.iso = { tags, visible };
  if (!S.frame) return;
  const project = (lon, lat) => { const p = map.latLngToContainerPoint([lat, lon]); return [p.x, p.y]; };
  ctx.lineJoin = 'round';
  for (const key of shownLines()) {
    for (const c of contoursFor(key)) {
      const runs = [];
      for (const path of c.paths) for (const run of U.visibleRuns(path.map(([lon, lat]) => project(lon, lat)), bounds)) runs.push(run);
      if (!runs.length) continue;
      visible[key] += runs.length;
      const stroke = (style, width, dash, cap) => {
        ctx.strokeStyle = style; ctx.lineWidth = width; ctx.lineCap = cap; ctx.setLineDash(dash); ctx.beginPath();
        for (const pts of runs) pts.forEach((p, i) => (i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1])));
        ctx.stroke();
      };
      // a thin pale casing keeps lines readable over the colors without making a dense field of isobars look heavy
      const casing = S.theme === 'dark' ? 'rgba(8,12,16,0.5)' : 'rgba(255,255,255,0.55)';
      stroke(casing, c.width + 1.4, [], 'round');
      ctx.globalAlpha = key === 'mslp' || key === 'thickness' ? 0.85 : 1;
      stroke(c.color, c.width, c.dash, c.dash.length ? 'butt' : 'round');
      ctx.globalAlpha = 1;
      for (const pts of runs) for (const anchors of U.anchorGroups(pts, c.prio >= 3 ? 360 : 460, 60)) tags.push({ anchors, text: c.tag, color: c.color, prio: c.prio, len: U.pathLength(pts), key });
    }
  }
  ctx.setLineDash([]);
}

// tags, H/L and station values go on the top canvas, around the base map's place names (BM.labelBoxes)
function drawTags() {
  const { ctx, W, H } = fit(tagCanvas), dark = S.theme === 'dark';
  const blocked = (BM.labelBoxes || []).map((r) => ({ l: r[0], t: r[1], r: r[2], b: r[3] }));
  for (const el of document.querySelectorAll('.leaflet-control-zoom, .leaflet-control-scale, .leaflet-control-attribution, #legend:not(.min)')) {
    const b = el.getBoundingClientRect(), o = map.getContainer().getBoundingClientRect();
    blocked.push({ l: b.left - o.left - 4, r: b.right - o.left + 4, t: b.top - o.top - 4, b: b.bottom - o.top + 4 });
  }
  const layout = new U.LabelLayout({ l: 0, r: W, t: 0, b: H }, blocked), placed = [];
  if (!S.frame) { tagCanvas.dataset.labelCount = '0'; tagCanvas.dataset.labelText = ''; return; }
  const project = (lon, lat) => { const p = map.latLngToContainerPoint([lat, lon]); return [p.x, p.y]; };
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.lineJoin = 'round';
  // 1. H and L (WPC style: big letter, central pressure under it)
  if (S.over.has('hl') && has('msl')) {
    const hlBoxes = [], hit = (a, b) => a.l < b.r && a.r > b.l && a.t < b.b && a.b > b.t;
    for (const c of [...S.hl].sort((a, b) => b.prom - a.prom)) {
      const [x, y] = project(c.lon, c.lat), color = c.type === 'H' ? BLUE : RED, text = `${Math.round(c.val)} mb`;
      if (x < 0 || y < 0 || x > W || y > H) continue;
      ctx.font = `600 11px ${FONT}`;
      const w = Math.max(26, ctx.measureText(text).width + 8), box = { l: x - w / 2, r: x + w / 2, t: y - 16, b: y + 22 };
      if (hlBoxes.some((b) => hit(b, box)) || blocked.slice((BM.labelBoxes || []).length).some((b) => hit(b, box))) continue;
      hlBoxes.push(box); layout.boxes.push(box);          // line labels and station values keep clear of it
      ctx.lineWidth = 4; ctx.strokeStyle = dark ? 'rgba(8,12,16,0.9)' : 'rgba(255,255,255,0.92)'; ctx.fillStyle = color;
      ctx.font = `800 24px ${FONT}`; ctx.strokeText(c.type, x, y - 3); ctx.fillText(c.type, x, y - 3);
      ctx.font = `700 11px ${FONT}`; ctx.lineWidth = 3; ctx.strokeText(text, x, y + 15); ctx.fillText(text, x, y + 15);
      placed.push(c.type);
    }
  }
  // 2. line labels, wet-bulbs first: the line is broken under the label (cut out of the line canvas) and the text is drawn in
  // the line's color with a thin halo, so it reads over any color without a box
  const done = [], iso = isoCanvas.getContext('2d');
  ctx.font = `600 10.5px ${FONT}`;
  for (const t of (S.iso.tags || []).sort((a, b) => b.prio - a.prio || b.len - a.len)) {
    for (const [x, y] of t.anchors) {
      if (done.some((d) => d.text === t.text && Math.hypot(d.x - x, d.y - y) < 260)) continue;
      const w = ctx.measureText(t.text).width + 6, box = { l: x - w / 2, r: x + w / 2, t: y - 7, b: y + 7 };
      if (!layout.claim(box, 2)) continue;
      iso.save(); iso.globalCompositeOperation = 'destination-out'; iso.fillRect(box.l, box.t, w, 14); iso.restore();
      ctx.lineWidth = 3; ctx.strokeStyle = dark ? 'rgba(8,12,16,0.9)' : 'rgba(255,255,255,0.95)'; ctx.strokeText(t.text, x, y + 0.5);
      ctx.fillStyle = dark && t.key === 'mslp' ? '#e6eaee' : t.color; ctx.fillText(t.text, x, y + 0.5);
      done.push({ x, y, text: t.text }); placed.push(t.text); break;
    }
  }
  // 3. station values: a chip next to each place name the base map drew (totals only)
  if (S.product !== 'ptype' && S.over.has('stations') && S.grid) {
    const min = S.product === 'snow' ? 0.1 : 0.01, fmt = fmtOf();
    ctx.font = `700 11px ${FONT}`;
    let n = 0;
    for (const t of BM.towns || []) {
      const v = sampleBilinear(S.grid, t.lat, t.lon);
      if (!(v >= min)) continue;
      const text = `${fmt(v)}"`, w = ctx.measureText(text).width + 8, [l, tp, r, b] = t.box, cy = (tp + b) / 2;
      for (const box of [{ l: r + 2, r: r + 2 + w, t: cy - 8, b: cy + 8 }, { l: l - 2 - w, r: l - 2, t: cy - 8, b: cy + 8 }, { l: (l + r) / 2 - w / 2, r: (l + r) / 2 + w / 2, t: b + 1, b: b + 17 }]) {
        if (!layout.claim(box, 1)) continue;
        const col = colorOf(v), fill = col ? `rgb(${col.join(',')})` : '#fff', lum = col ? (0.299 * col[0] + 0.587 * col[1] + 0.114 * col[2]) : 255;
        ctx.fillStyle = fill; ctx.beginPath(); ctx.roundRect(box.l, box.t, w, 16, 4); ctx.fill();
        ctx.strokeStyle = 'rgba(26,34,48,0.55)'; ctx.lineWidth = 1; ctx.stroke();
        ctx.fillStyle = lum > 140 ? '#1a2230' : '#fff'; ctx.fillText(text, (box.l + box.r) / 2, (box.t + box.b) / 2 + 0.5);
        n++; break;
      }
    }
    tagCanvas.dataset.stationValues = String(n);
  }
  tagCanvas.dataset.labelCount = String(placed.length); tagCanvas.dataset.labelText = placed.join(' | ');
}
function sampleBilinear(grid, lat, lon) {
  const g = S.m.grid;
  if (lat > g.lat_max || lat < g.lat_min || lon < g.lon_min || lon > g.lon_max) return NaN;
  const fx = (lon - g.lon_min) / g.dx, fy = (g.lat_max - lat) / g.dy, x0 = Math.floor(fx), y0 = Math.floor(fy);
  const x1 = Math.min(g.nx - 1, x0 + 1), y1 = Math.min(g.ny - 1, y0 + 1), tx = fx - x0, ty = fy - y0;
  return (grid[y0 * g.nx + x0] * (1 - tx) + grid[y0 * g.nx + x1] * tx) * (1 - ty) + (grid[y1 * g.nx + x0] * (1 - tx) + grid[y1 * g.nx + x1] * tx) * ty;
}
function recomputeHL() {
  S.hl = [];
  if (!S.frame || !S.over.has('hl') || !has('msl')) return;
  const g = S.m.grid, ck = `${frameKey()}:hl`;
  if (!S.contourCache.has(ck)) lruSet(S.contourCache, ck, findHighLowCenters(smoothGrid(S.frame.msl, g.nx, g.ny, 2), g), 60);
  S.hl = S.contourCache.get(ck);
}
let drawQueued = false;
function redraw() {          // everything over the base map (a GIF export draws its own frames)
  if (GIF.busy) return;
  if (drawQueued) return;
  drawQueued = true;
  requestAnimationFrame(() => { drawQueued = false; drawWx(); recomputeHL(); drawIso(); drawTags(); legend(); });
}
map.on('moveend resize', redraw);
function drawLines() { recomputeHL(); drawIso(); drawTags(); }
BM.onDraw = () => drawLines();          // the place names moved: put labels and values around them again

// ---------------------------------------------------------------- legend
function windowName() {
  const end = S.m ? S.m.steps[S.stepIdx] : 0;
  return S.windowH === 'total' ? `Run Total (F000–F${pad3(end)})` : `${S.windowH}-Hour`;
}
const legendTitle = () => (S.product === 'ptype' ? '3-Hour Precip Type & Rate' : `${windowName()} ${PRODUCTS[S.product].title}`);
const binLabels = (p) => p.bins.map((v, k) => String(v).replace(/^0\./, '.') + (k === p.bins.length - 1 ? '+' : ''));
function legend() {
  const el = $('#legend'), p = PRODUCTS[S.product], esc = (s) => s.replace('&', '&amp;');
  const bins = (labels, colors) => '<div class="bins">' + labels.map((t, k) => `<i><b style="background:${colors[k]}"></b>${t}</i>`).join('') + '</div>';
  let html = `<b class="t">${esc(legendTitle())}</b>`;
  if (S.product === 'ptype') {
    html += '<div class="sub">in/hr, 3-hour average, ' + STAT[S.stat] + ' · snow as snowfall, others as liquid</div>'
      + LEGEND_TYPES.map((t, k) => `<div class="rate"><span>${t.name}</span>${bins(rateTicks(k), t.colors)}</div>`).join('');
    html += '<div class="note">The type most members have. Mixed: most have two or more types in the 3 hours, or the members are split.</div>';
  } else {
    const part = S.windowH !== 'total' && S.hours && S.hours < S.windowH ? ` · first ${S.hours} h only` : '';
    html += `<div class="sub">inches${S.product === 'snow' ? `, ${SLR[S.slr]}` : ' of liquid'}, ${STAT[S.stat]}${S.frame ? ` · max ${fmtOf()(S.max)}"` : ''}${part}</div>` + bins(binLabels(p), p.colors);
  }
  const rows = [], dark = S.theme === 'dark', sw = (color, dash) => `<i style="background:${dash ? `repeating-linear-gradient(90deg,${color} 0 5px,#fff 5px 8px)` : color}"></i>`;
  for (const k of shownLines().reverse()) {
    if (k === 'tw' || k === 'warm') rows.push(`<div><span>${LINES[k].name}</span><span>${sw(RED, k === 'warm')}32°F</span><span>${sw(BLUE, k === 'warm')}28°F</span></div>`);
    else if (k === 'mslp') rows.push(`<div><span>Pressure</span><span>${sw(dark ? '#cfd8dc' : '#37474f')}every 4 mb</span></div>`);
    else rows.push(`<div><span>1000–500 mb</span><span>${sw(thkStyle(540, dark).color)}540 dam</span><span>${sw(thkStyle(534, dark).color, true)}&lt;540</span><span>${sw(thkStyle(546, dark).color, true)}&gt;540</span></div>`);
  }
  if (rows.length) html += `<div class="lines">${rows.join('')}</div>`;
  if (el.innerHTML !== html) el.innerHTML = html;
}

// ---------------------------------------------------------------- value next to the cursor, and point details on click
function cellAt(ll) {
  if (!S.frame || !S.grid) return -1;
  const g = S.m.grid, c = Math.round((ll.lng - g.lon_min) / g.dx), r = Math.round((g.lat_max - ll.lat) / g.dy);
  return c < 0 || r < 0 || c >= g.nx || r >= g.ny ? -1 : r * g.nx + c;
}
function splitText(i) {          // the members' types at a cell, largest first
  return CATS.map((c, t) => [LEGEND_TYPES[t].name.toLowerCase(), S.frame[c][i]]).filter((x) => x[1] >= 5).sort((a, b) => b[1] - a[1]).map((x) => `${Math.round(x[1])}% ${x[0]}`).join(', ');
}
function valueText(ll) {
  const i = cellAt(ll);
  if (i < 0) return null;
  if (S.product === 'ptype') {
    if (S.grid[i] < S.m.wet_in) return null;
    for (let t = 0; t < 5; t++) cat[t] = S.parts[t][i];
    const t = leading();
    return `${LEGEND_TYPES[t].name} - ${t === SNOW ? `${U.rate(S.snowfall[i] / 3)} in/hr snowfall` : `${U.rate(S.grid[i] / 3)} in/hr`}`;
  }
  const v = sampleBilinear(S.grid, ll.lat, ll.lng);
  return v >= PRODUCTS[S.product].bins[0] / 2 ? `${PRODUCTS[S.product].title} - ${fmtOf()(v)} in` : null;
}
let tipTimer = 0;
function hover(e) {
  const tip = $('#tip'), text = S.loading ? null : valueText(e.latlng);
  if (!text) { tip.hidden = true; return; }
  tip.textContent = text; tip.hidden = false;
  const W = map.getSize(), x = e.containerPoint.x, y = e.containerPoint.y;
  tip.style.left = `${Math.max(4, x + 16 + tip.offsetWidth > W.x ? x - tip.offsetWidth - 14 : x + 16)}px`;
  tip.style.top = `${y + 16 + tip.offsetHeight > W.y ? y - tip.offsetHeight - 14 : y + 16}px`;
}
map.on('mousemove', hover);
map.on('mouseout movestart zoomstart', () => { $('#tip').hidden = true; });
map.on('click', (e) => {
  if (matchMedia('(pointer: coarse)').matches) { hover(e); clearTimeout(tipTimer); tipTimer = setTimeout(() => { $('#tip').hidden = true; }, 6000); }
  if (cellAt(e.latlng) < 0) return;
  S.point = e.latlng; showPoint();
});
async function showPoint() {
  const el = $('#point'), id = S.requestId;
  if (!S.point || !S.frame) { el.hidden = true; return; }
  const f = S.frame, [prev, w3] = await Promise.all([loadFrame(f.step - 3), loadPmm(f.step, 3)]), i = S.point ? cellAt(S.point) : -1;
  if (id !== S.requestId || i < 0) return;
  const g = S.m.grid, lat = g.lat_max - Math.floor(i / g.nx) * g.dy, lon = g.lon_min + (i % g.nx) * g.dx, rows = [];
  const row = (k, v) => rows.push(`<tr><td>${k}</td><td>${v}</td></tr>`), head = (t) => rows.push(`<tr class="h"><td colspan="2">${t}</td></tr>`);
  if (S.product !== 'ptype') row(`${windowName()} ${PRODUCTS[S.product].title.toLowerCase()}`, `${fmtOf()(S.grid[i])}"`);
  const d = (k) => Math.max(0, f[k][i] - prev[k][i]), total = TYPES.reduce((s, t) => s + d(t.key), 0);
  head(`These 3 hours (F${pad3(f.step - 3)}–F${pad3(f.step)})`);
  const depth = (x, y) => (S.slr === 'kuchera' ? x.snow[i] - (y ? y.snow[i] : 0) : (x.stick[i] - (y ? y.stick[i] : 0)) * S.slr);
  row('Liquid, PMM (mean)', `${U.precip(w3.precip[i])}" (${U.precip(total)}")`);
  const sm = depth(f, prev), sp = depth(w3);
  if (sm >= 0.05 || sp >= 0.05) row('Snowfall, PMM (mean)', `${U.snow(sp)}" (${U.snow(sm)}")`);
  if (total >= 0.01) { row('Members’ types', splitText(i)); for (const t of TYPES) if (d(t.key) >= 0.005 && d(t.key) / total >= 0.05) row(`${t.name}, mean liquid`, `${U.precip(d(t.key))}"`); }
  head('At the valid time (mean)');
  row('2-m temperature', `${U.degF(f.t2m[i])}°F`); row('Surface wet-bulb', `${U.degF(f.tw2m[i])}°F`);
  if (Number.isFinite(f.twmax[i])) row('Max wet-bulb 925–700 mb', `${U.degF(f.twmax[i])}°F`);
  if (Number.isFinite(f.wbz[i])) row('Wet-bulb zero', f.wbz[i] <= 0 ? 'at surface' : `${U.feet(f.wbz[i])} ft above ground`);
  row('Sea-level pressure', `${U.fixed(f.msl[i], 1)} mb`); row('1000–500 mb thickness', `${U.dam(f.thk[i])} dam`);
  el.innerHTML = `<button class="x" type="button" aria-label="Close">×</button><h3>${lat.toFixed(2)}°N, ${Math.abs(lon).toFixed(2)}°W</h3><div class="sub">${timeText(f.step)}</div><table>${rows.join('')}</table>`;
  el.querySelector('.x').onclick = () => { S.point = null; el.hidden = true; };
  el.hidden = false; $('#about').hidden = true; gifOpen(false);
}

// ---------------------------------------------------------------- About
function about() {
  const c = S.m ? S.m.members : { gefs: 31, ai: 31 };
  $('#about').innerHTML = `<button class="x" type="button" aria-label="Close">×</button><h3>About this viewer</h3>
    <p><b>Data:</b> NOAA's Hybrid GEFS (HGEFS) rebuilt from its members: ${c.gefs} of 31 GEFS (0.5°, 3-hourly) and ${c.ai} of 31 AI-based AIGEFS (0.25°, 6-hourly), 00/06/12/18Z to F240. NOAA posts only the HGEFS mean and spread, so the members are read from the two ensembles it pools.${S.m && !S.m.gefs_complete ? ' <b>Part of the GEFS timing data was missing for this run; AIGEFS in-between hours are straight lines there.</b>' : ''}</p>
    <p><b>Every member first:</b> each member's own sounding is typed ten times in every 3-hour step (every 18 minutes), and its own snowfall is totaled. Only then are the members combined, so a cold member's snow and a warm member's rain are never averaged into one in-between sounding.</p>
    <p><b>PMM or mean:</b> a plain mean flattens heavy bands and spreads light precipitation. The local probability-matched mean (default) keeps the mean's placement but gives it the members' own range of amounts from the surrounding ~14°. It is computed separately for every window. It does not fix a misplaced band.</p>
    <p><b>Precip type:</b> the revised top-down Bourgouin method (Birk et al. 2021), modified: wet-bulb melting and refreezing energy from terrain up through 300 mb with a cloud-ice check. The map shows the type carrying the most of the members' liquid. <b>Mixed</b> means most members have at least two types in the 3 hours (10% or more of the liquid), or no type has half of it. Click a point for the split. Colors and scales match the AIFS + AIGFS viewer: snow by snowfall rate (Kuchera ratio), the other types by liquid rate.</p>
    <p><b>AIGEFS in-between hours</b> follow the 3-hourly GEFS mean for frontal timing, evaporative cooling, the daily cycle and how each 6-hour total divides. Precipitation follows its trend through each step, which matters when cold air arrives as it ends (little snow) or continues behind the front (anafrontal: rain to ice or snow).</p>
    <p><b>Snowfall:</b> snow water × snow ratio × a melting factor (all of it accumulates up to a 34.7°F surface wet-bulb, none from 37.4°F). The Kuchera ratio comes from the warmest temperature below 500 mb (5:1 to 25:1). 13:1, 12:1 and 10:1 use the same accumulating snow water.</p>
    <p><b>Sleet and freezing rain</b> are inches of liquid, not sleet depth or ice accretion.</p>
    <p><b>GIF</b> saves the current map, product and lines as an animation for the hours you pick. The dashed frame shows what is included.</p>
    <p>Hover for the value; click a point for details. Space plays, arrow keys step, Esc closes panels.</p>
    <p>${CREDIT}. Base map: Natural Earth, GeoNames, US Census Bureau.</p>`;
  $('#about').querySelector('.x').onclick = () => { $('#about').hidden = true; };
}

// ---------------------------------------------------------------- time and status text
function timeText(step) {
  const d = new Date(Date.parse(S.m.run) + step * 3.6e6);
  return `F${pad3(step)} · ` + new Intl.DateTimeFormat('en-US', { weekday: 'short', month: 'short', day: 'numeric', hour: 'numeric', minute: '2-digit', timeZone: S.utc ? 'UTC' : 'America/New_York', timeZoneName: 'short' }).format(d);
}
function statusText() {
  const init = new Date(S.m.run), old = (Date.now() - init) / 3.6e6 > 20;
  const day = new Intl.DateTimeFormat('en-US', { weekday: 'short', month: 'short', day: 'numeric', timeZone: 'UTC' }).format(init);
  $('#status').textContent = `${S.m.run.slice(11, 13)}Z ${day} run · ${S.m.members.gefs + S.m.members.ai} members${old ? ' · old run' : ''}`;
  $('#status').classList.toggle('old', old);
}
function banner(msg) { const b = $('#banner'); b.textContent = msg || ''; b.hidden = !msg; }

// ---------------------------------------------------------------- choosing what to show
async function show(idx) {
  const m = S.m; if (!m) return;
  const id = ++S.requestId, k = Math.max(0, Math.min(m.steps.length - 1, idx)), step = m.steps[k], p = PRODUCTS[S.product];
  const start = S.product === 'ptype' ? step - 3 : S.windowH === 'total' ? 0 : Math.max(0, step - S.windowH);
  S.stepIdx = k; $('#rngTime').value = String(k); S.loading = true; $('#btnPng').disabled = true;
  try {
    const pmm = S.stat === 'pmm', pt = S.product === 'ptype', hours = step - start;
    const [frame, other] = await Promise.all([loadFrame(step), pmm ? loadPmm(step, pt ? 3 : S.windowH === 'total' ? 0 : S.windowH) : loadFrame(start)]);
    if (id !== S.requestId) return;
    let grid;
    if (pmm) { const fixed = S.product === 'snow' && S.slr !== 'kuchera'; grid = fixed ? other.stick.map((v) => v * S.slr) : other[p.pmm]; } else { const a = p.keys.map((key) => between(frame, other, key)); grid = a.length > 1 ? sumOf(a) : a[0]; }
    const parts = pt ? CATS.map((c) => frame[c]) : null;
    const snowfall = pt ? (pmm ? other.snow : frame.snow.map((v, i) => Math.max(0, v - other.snow[i]))) : null;
    let max = 0; for (const v of grid) if (v > max) max = v;
    Object.assign(S, { frame, parts, snowfall, grid, max, hours, loading: false });
    banner(''); $('#timeLabel').textContent = timeText(step);
    redraw(); if (S.point) showPoint(); if (!$('#about').hidden) about();
    $('#btnPng').disabled = $('#btnGif').disabled = false; saveHash(); if (!GIF.busy) gifSync();
    for (const j of [k + 1, k - 1, k + 2]) if (m.steps[j]) { loadFrame(m.steps[j]).catch(() => {}); if (pmm) loadPmm(m.steps[j], pt ? 3 : S.windowH === 'total' ? 0 : S.windowH).catch(() => {}); }
  } catch (err) {
    if (id !== S.requestId) return;
    S.loading = false; play(false); banner(`Could not load F${pad3(step)}: ${err.message}`);
  }
}
function syncControls() {
  $('#lblWindow').hidden = S.product === 'ptype'; $('#lblSlr').hidden = S.product !== 'snow';
  for (const c of document.querySelectorAll('[data-ov]')) c.checked = S.over.has(c.dataset.ov);
}

// ---------------------------------------------------------------- playback and controls
let timer = 0;
function play(on) {
  S.playing = on && !!S.m;
  $('#btnPlay').textContent = S.playing ? 'Pause' : 'Play';
  clearTimeout(timer);
  const step = async () => {
    if (!S.playing) return;
    await show((S.stepIdx + 1) % S.m.steps.length);
    if (S.playing) timer = setTimeout(step, S.stepIdx === S.m.steps.length - 1 ? 1500 : 400);
  };
  if (S.playing) step();
}
$('#btnPlay').onclick = () => play(!S.playing);
$('#btnPrev').onclick = () => { play(false); show(S.stepIdx - 1); };
$('#btnNext').onclick = () => { play(false); show(S.stepIdx + 1); };
$('#rngTime').oninput = (e) => { play(false); show(+e.target.value); };
$('#selProduct').onchange = (e) => { S.product = e.target.value; S.frame = null; syncControls(); $('#tip').hidden = true; show(S.stepIdx); };
$('#selWindow').onchange = (e) => { S.windowH = e.target.value === 'total' ? 'total' : +e.target.value; show(S.windowH === 'total' ? S.stepIdx : Math.max(S.stepIdx, S.windowH / 3 - 1)); };
$('#selStat').onchange = (e) => { S.stat = e.target.value; show(S.stepIdx); };
$('#selSlr').onchange = (e) => { S.slr = e.target.value; show(S.stepIdx); };
$('#selRegion').onchange = (e) => { if (!e.target.value) return; map.fitBounds(REGIONS[e.target.value]); e.target.value = ''; };
$('#rngOpacity').oninput = (e) => { S.opacity = e.target.value / 100; wxCanvas.style.opacity = String(S.opacity); };
$('#chkCells').onchange = (e) => { S.cells = e.target.checked; redraw(); };
$('#chkUtc').onchange = (e) => { S.utc = e.target.checked; if (S.frame) $('#timeLabel').textContent = timeText(S.frame.step); if (S.point) showPoint(); };
for (const c of document.querySelectorAll('[data-ov]')) c.onchange = () => { S.over[c.checked ? 'add' : 'delete'](c.dataset.ov); redraw(); };
for (const c of document.querySelectorAll('[data-bm]')) c.onchange = () => BM.set({ [c.dataset.bm]: c.checked });
function setTheme(t) {
  S.theme = t; document.body.classList.toggle('dark', t === 'dark'); $('#btnTheme').textContent = t === 'dark' ? 'Light' : 'Dark';
  BM.set({ theme: t }); try { localStorage.setItem('hgefs-theme', t); } catch (e) { /* private mode */ }
  redraw();
}
$('#btnTheme').onclick = () => setTheme(S.theme === 'dark' ? 'light' : 'dark');
$('#btnAbout').onclick = () => { const a = $('#about'); if (a.hidden) { about(); $('#point').hidden = true; gifOpen(false); } a.hidden = !a.hidden; };
$('#legend').onclick = () => { $('#legend').classList.toggle('min'); drawLines(); };
if (matchMedia('(max-width: 700px)').matches) $('#legend').classList.add('min');
document.addEventListener('keydown', (e) => {
  if (GIF.busy) { if (e.code === 'Escape') GIF.cancel = true; return; }
  if (['SELECT', 'INPUT'].includes(e.target.tagName)) return;
  if (e.code === 'Escape') { $('#about').hidden = true; $('#point').hidden = true; S.point = null; $('#layers').open = false; gifOpen(false); }
  else if (e.code === 'Space') { e.preventDefault(); play(!S.playing); }
  else if (e.code === 'ArrowRight') { play(false); show(S.stepIdx + 1); }
  else if (e.code === 'ArrowLeft') { play(false); show(S.stepIdx - 1); }
});
document.addEventListener('click', (e) => { const l = $('#layers'); if (l.open && !l.contains(e.target)) l.open = false; });
$('#layers').addEventListener('toggle', () => {          // keep the drop-down on screen whichever end of the header the button wrapped to
  const d = $('#layers div'); d.style.left = ''; d.style.right = '';
  if ($('#layers').open && d.getBoundingClientRect().left < 4) { d.style.left = '0'; d.style.right = 'auto'; }
});

// ---------------------------------------------------------------- picture for PNG and GIF: title, map, one legend row, credit
const HEAD = 78, FOOT = 56;
const baseCanvases = () => [...map.getPane('base').querySelectorAll('canvas')], lineCanvases = () => [...map.getPane('bnd').querySelectorAll('canvas')];
function paint(ctx, canvases, sc) {          // map canvases at their place in the map window, times sc
  const o = map.getContainer().getBoundingClientRect();
  for (const c of canvases) {
    if (!c.width || c.style.display === 'none') continue;
    const r = c.getBoundingClientRect(); ctx.globalAlpha = c === wxCanvas ? S.opacity : 1;
    ctx.drawImage(c, (r.left - o.left) * sc, (r.top - o.top) * sc, r.width * sc, r.height * sc);
  }
  ctx.globalAlpha = 1;
}
const fontSize = (ctx, text, weight, px, room) => { let f = px; do { ctx.font = `${weight} ${f}px ${FONT}`; } while (ctx.measureText(text).width > room && --f > 8); return f; };
const sheetTitle = () => `HGEFS ${STAT[S.stat]} · ${legendTitle()}${S.product === 'snow' ? ` · ${SLR[S.slr]}` : ''}`;
const sheetValid = (step) => `Valid ${timeText(step)}  ·  ${$('#status').textContent}`;
// W, mapH: map size in the picture; u: scale of the title and legend; drawMap(ctx) draws the map from (0, 0); o.titlePx and o.validPx
// fix the text sizes (so they do not jump between GIF frames) and o.progress (0-1) adds a bar under the title.
function sheet(ctx, W, mapH, u, drawMap, o = {}) {
  const pt = S.product === 'ptype', dark = S.theme === 'dark', ink = dark ? '#e6eaee' : '#1a2230', muted = dark ? '#9aa6b4' : '#5b6676', w = W / u, headH = Math.round(HEAD * u), footY = headH + mapH;
  ctx.setTransform(1, 0, 0, 1, 0, 0); ctx.globalAlpha = 1;
  ctx.fillStyle = dark ? '#151b23' : '#fff'; ctx.fillRect(0, 0, W, footY + Math.round(FOOT * u));
  ctx.save(); ctx.translate(0, headH); ctx.beginPath(); ctx.rect(0, 0, W, mapH); ctx.clip(); drawMap(ctx); ctx.restore();
  ctx.scale(u, u); ctx.textBaseline = 'alphabetic'; ctx.textAlign = 'left';
  const line = (text, weight, px, y, color, fixed) => { ctx.font = `${weight} ${fixed || fontSize(ctx, text, weight, px, w - 28)}px ${FONT}`; ctx.fillStyle = color; ctx.fillText(text, 14, y); };
  line(sheetTitle(), 700, 26, 36, ink, o.titlePx);
  line(sheetValid(S.frame.step), 500, 17, 64, muted, o.validPx);
  if (o.progress !== undefined) { ctx.fillStyle = dark ? '#3a4655' : '#dde3ea'; ctx.fillRect(0, HEAD - 4, w, 4); ctx.fillStyle = '#2b6cb0'; ctx.fillRect(0, HEAD - 4, w * o.progress, 4); }
  // one legend row across the full width: the five types side by side, or one ramp
  const fy = footY / u, strip = (x, sw, label, labels, colors) => {
    const n = colors.length, b = sw / n;
    let y = fy + 6;
    if (label) { ctx.font = `600 11px ${FONT}`; ctx.fillStyle = ink; ctx.textAlign = 'left'; ctx.fillText(label, x, y + 7); y += 11; }
    colors.forEach((c, k) => { ctx.fillStyle = c; ctx.fillRect(x + k * b, y, b + 0.5, 9); });
    ctx.font = `500 ${label ? 8 : 10}px ${FONT}`; ctx.fillStyle = muted; ctx.textAlign = 'center';
    const every = label ? (b > 20 ? 1 : b > 13 ? 2 : 3) : (b > 24 ? 1 : 2);
    labels.forEach((t, k) => { if ((n - 1 - k) % every === 0) ctx.fillText(t, x + (k + 0.5) * b, y + (label ? 17 : 20)); }); ctx.textAlign = 'left';
  };
  if (pt) { const gap = 14, sw = (w - 28 - 4 * gap) / 5; LEGEND_TYPES.forEach((t, k) => strip(14 + k * (sw + gap), sw, t.name, rateTicks(k), t.colors)); } else strip(14, w - 28, '', binLabels(PRODUCTS[S.product]), PRODUCTS[S.product].colors);
  line(`${pt ? 'in/hr, 3-hour average, snow as snowfall, others as liquid' : S.product === 'snow' ? 'inches' : 'inches of liquid'} · ${CREDIT} · NOAA/NCEP GEFS, AIGEFS · Natural Earth`, 500, 10.5, fy + FOOT - 7, muted);
  ctx.setTransform(1, 0, 0, 1, 0, 0);
}
const fileBase = () => `hgefs_${S.m.cycle}_${S.stat}_${S.product}${S.product === 'ptype' ? '3h' : S.windowH === 'total' ? '_total' : `${S.windowH}h`}`;
function save(url, name) { const a = document.createElement('a'); a.download = name; a.href = url; a.click(); }
function exportPng() {
  if (!S.frame) return;
  const size = map.getSize(), W = Math.max(900, size.x), sc = W / size.x, mapH = Math.round(size.y * sc);
  const out = document.createElement('canvas'); out.width = W; out.height = HEAD + mapH + FOOT;
  sheet(out.getContext('2d'), W, mapH, 1, (ctx) => {
    ctx.fillStyle = getComputedStyle($('#map')).backgroundColor; ctx.fillRect(0, 0, W, mapH);
    paint(ctx, [...baseCanvases(), wxCanvas, isoCanvas, ...lineCanvases(), tagCanvas], sc);
  });
  save(out.toDataURL('image/png'), `${fileBase()}_f${pad3(S.frame.step)}.png`);
}
$('#btnPng').onclick = exportPng;

// ---------------------------------------------------------------- animated GIF
// The map is resized to the picture's own size while the GIF is made (behind the progress panel), so a phone and a desktop give the
// same picture. The base map, borders and names are drawn once; each frame draws only the forecast. Encoder: gif.js.
const GIF = { busy: false, cancel: false, url: null, file: null };
const GIF_SHAPES = { '4:3': 4 / 3, '5:4': 5 / 4, '16:9': 16 / 9, '1:1': 1, '4:5': 4 / 5, '9:16': 9 / 16 };
const GIF_LIMIT = 10e6;          // bytes; above it the next, slightly less exact, setting is tried
const GIF_LADDER = [{ maxColors: 255, tolerance: 0 }, { maxColors: 255, tolerance: 3 }, { maxColors: 160, tolerance: 7 }];
const gifTick = () => new Promise((ok) => setTimeout(ok, 0));
function gifOptions() {
  const v = (id) => $(id).value, a = +v('#gifFrom'), b = +v('#gifTo'), every = +v('#gifEvery') / 3, list = [];
  for (let k = Math.min(a, b); k <= Math.max(a, b); k += every) list.push(k);
  return { list, delay: +v('#gifSpeed'), W: +v('#gifSize'), ratio: GIF_SHAPES[v('#gifShape')] };
}
function gifGeom(o) {          // picture size, and the centered part of the map on screen that goes into it
  const size = map.getSize(), W = o.W, u = Math.max(1, W / 960), head = Math.round(HEAD * u), foot = Math.round(FOOT * u), H = Math.round(W / o.ratio), mapH = H - head - foot, a = W / mapH;
  const cw = Math.min(size.x, size.y * a);
  return { W, H, u, mapH, cw, ch: cw / a, x: (size.x - cw) / 2, y: (size.y - cw / a) / 2 };
}
function gifSync() {
  const open = !$('#gif').hidden, box = $('#gifCrop');
  box.hidden = !open || GIF.busy;
  if (!open || !S.m) return;
  const o = gifOptions(), g = gifGeom(o), n = o.list.length;
  Object.assign(box.style, { left: `${g.x}px`, top: `${g.y}px`, width: `${g.cw}px`, height: `${g.ch}px` });
  $('#gifSum').textContent = n < 2 ? 'Pick at least two hours.' : `${n} frames · ${g.W} × ${g.H} px · ${((n * o.delay + 1500) / 1000).toFixed(1)} s loop`;
  $('#gifMake').disabled = n < 2 || !S.frame;
}
function gifOpen(on) {
  $('#gif').hidden = !on;
  if (on && S.m) {
    $('#about').hidden = true; $('#point').hidden = true; S.point = null;
    const a = $('#gifFrom'), b = $('#gifTo');
    if (!a.options.length) {
      a.innerHTML = b.innerHTML = S.m.steps.map((s, k) => `<option value="${k}"></option>`).join('');
      a.value = String(Math.min(S.stepIdx, S.m.steps.length - 2)); b.value = String(Math.min(+a.value + 24, S.m.steps.length - 1));
    }
    for (const e of [a, b]) for (const op of e.options) op.textContent = timeText(S.m.steps[+op.value]);          // follows the UTC setting
  }
  gifSync();
}
function gifProgress(part, text) { $('#gifBar').style.width = `${Math.round(100 * part)}%`; $('#gifText').textContent = text; }
async function makeGif() {
  if (GIF.busy || !S.m) return;
  const o = gifOptions(), g = gifGeom(o), el = map.getContainer(), keep = { k: S.stepIdx, c: map.getCenter(), z: map.getZoom(), css: el.style.cssText, legend: $('#legend').style.display, bounds: map.options.maxBounds };
  const opts = Object.fromEntries(['zoomSnap', 'minZoom', 'maxZoom'].map((k) => [k, map.options[k]]));
  const check = () => { if (GIF.cancel) throw Error('cancelled'); };
  const baseDrawn = async () => { for (let i = 0; i < 200 && BM.pending(); i++) await new Promise((ok) => setTimeout(ok, 20)); };
  let gif = null, error = '';
  play(false); GIF.busy = true; GIF.cancel = false; gifSync();
  $('#gif').hidden = true; $('#tip').hidden = true; $('#layers').open = false; $('#gifBusy').hidden = false; $('main').classList.add('exporting');
  gifProgress(0, 'Drawing the map…');
  try {
    $('#legend').style.display = 'none';          // drawn under the map instead, so it hides nothing
    Object.assign(map.options, { zoomSnap: 0, minZoom: 0, maxZoom: 14 }); map.setMaxBounds(null);
    Object.assign(el.style, { inset: 'auto', left: 0, top: 0, width: `${g.W}px`, height: `${g.mapH}px` });
    map.invalidateSize({ animate: false, pan: false });
    map.setView(keep.c, keep.z + Math.log2(g.W / g.cw), { animate: false });
    await baseDrawn();
    const layer = (canvases, fill) => { const c = document.createElement('canvas'); c.width = g.W; c.height = g.mapH; const x = c.getContext('2d'); if (fill) { x.fillStyle = fill; x.fillRect(0, 0, g.W, g.mapH); } paint(x, canvases, 1); return c; };
    const base = layer(baseCanvases(), getComputedStyle(el).backgroundColor), lines = layer(lineCanvases());
    const pic = $('#gifLive'), ctx = pic.getContext('2d', { willReadFrequently: true }); pic.width = g.W; pic.height = g.H;
    const room = g.W / g.u - 28, titlePx = Math.min(...o.list.map((k) => { S.stepIdx = k; return fontSize(ctx, sheetTitle(), 700, 26, room); })), validPx = Math.min(...o.list.map((k) => fontSize(ctx, sheetValid(S.m.steps[k]), 500, 17, room)));
    gif = MapGif.createGif(g.W, g.H, { loop: 0, comment: `${sheetTitle()} | ${$('#status').textContent} | ${CREDIT}` });
    const t0 = performance.now(), n = o.list.length;
    for (let i = 0; i < n; i++) {
      check();
      const k = o.list[i], left = i > 2 ? Math.round((performance.now() - t0) / i * (n - i) / 1000) : 0;
      gifProgress(0.9 * i / n, `Frame ${i + 1} of ${n}${left > 2 ? ` · about ${left} s left` : ''}`);
      for (let t = 0; t < 3; t++) { await show(k); if (S.frame && S.frame.step === S.m.steps[k] && !S.loading) break; if (t === 2) throw Error(`could not load F${pad3(S.m.steps[k])}`); }
      check();
      drawWx(); drawLines();
      sheet(ctx, g.W, g.mapH, g.u, (x) => { x.drawImage(base, 0, 0); paint(x, [wxCanvas, isoCanvas], 1); x.drawImage(lines, 0, 0); paint(x, [tagCanvas], 1); }, { titlePx, validPx, progress: (i + 1) / n });
      gif.addFrame(ctx.getImageData(0, 0, g.W, g.H).data, o.delay + (i === n - 1 ? 1500 : 0));
      await gifTick();
    }
    let bytes = null, used = 0;
    for (; used < GIF_LADDER.length; used++) {
      check(); gifProgress(0.9 + 0.03 * used, used ? 'Making the file smaller…' : 'Compressing…'); await gifTick(); await gifTick();
      bytes = gif.finish(GIF_LADDER[used]);
      if (bytes.length <= GIF_LIMIT) break;
    }
    if (GIF.url) URL.revokeObjectURL(GIF.url);
    const name = `${fileBase()}_f${pad3(S.m.steps[o.list[0]])}-f${pad3(S.m.steps[o.list[n - 1]])}.gif`;
    GIF.file = new File([bytes], name, { type: 'image/gif' }); GIF.url = URL.createObjectURL(GIF.file);
    $('#gifPreview').src = GIF.url;
    $('#gifMeta').textContent = `${n} frames · ${g.W} × ${g.H} px · ${bytes.length >= 1e6 ? `${(bytes.length / 1e6).toFixed(1)} MB` : `${Math.round(bytes.length / 1e3)} KB`}${used ? ' · fine detail reduced to keep the file small' : ''}`;
    $('#gifShare').hidden = !(navigator.canShare && navigator.canShare({ files: [GIF.file] }));
    $('#gifDone').hidden = false;
  } catch (err) { error = err.message; } finally {
    if (gif) gif.dispose();
    el.style.cssText = keep.css; Object.assign(map.options, opts); $('#legend').style.display = keep.legend;
    map.invalidateSize({ animate: false, pan: false }); map.setView(keep.c, keep.z, { animate: false }); map.setMaxBounds(keep.bounds);
    $('main').classList.remove('exporting'); $('#gifBusy').hidden = true; $('#gif').hidden = false;
    GIF.busy = false;
    await show(keep.k); redraw(); gifSync();
    if (error && error !== 'cancelled') $('#gifSum').textContent = `The GIF could not be made: ${error}.`;
  }
}
$('#btnGif').onclick = () => gifOpen($('#gif').hidden);
$('#gifClose').onclick = () => gifOpen(false);
$('#gifMake').onclick = makeGif;
$('#gifCancel').onclick = () => { GIF.cancel = true; $('#gifText').textContent = 'Cancelling…'; };
$('#gifSave').onclick = () => save(GIF.url, GIF.file.name);
$('#gifShare').onclick = () => navigator.share({ files: [GIF.file], title: 'HGEFS animation' }).catch(() => {});
for (const id of ['#gifFrom', '#gifTo', '#gifEvery', '#gifSpeed', '#gifShape', '#gifSize']) $(id).onchange = gifSync;
map.on('resize', gifSync);

// ---------------------------------------------------------------- shareable link
function saveHash() {
  if (!S.m || GIF.busy) return;
  const c = map.getCenter();
  history.replaceState(null, '', '#' + new URLSearchParams({ product: S.product, stat: S.stat, window: String(S.windowH), slr: S.slr, hour: String(S.m.steps[S.stepIdx]), lat: c.lat.toFixed(2), lon: c.lng.toFixed(2), zoom: String(map.getZoom()) }));
}
map.on('moveend', saveHash);

// ---------------------------------------------------------------- start
async function init() {
  let theme = 'light'; try { theme = localStorage.getItem('hgefs-theme') || 'light'; } catch (e) { /* private mode */ }
  if (theme === 'dark') setTheme('dark');
  const p = new URLSearchParams(location.hash.slice(1));
  if (Object.hasOwn(PRODUCTS, p.get('product'))) S.product = p.get('product');
  if (['3', '6', '12', '24', '48', 'total'].includes(p.get('window'))) S.windowH = p.get('window') === 'total' ? 'total' : +p.get('window');
  if (Object.hasOwn(STAT, p.get('stat'))) S.stat = p.get('stat');
  if (Object.hasOwn(SLR, p.get('slr'))) S.slr = p.get('slr');
  if (['lat', 'lon', 'zoom'].every((k) => p.get(k) && isFinite(+p.get(k)))) map.setView([+p.get('lat'), +p.get('lon')], +p.get('zoom'));
  $('#selProduct').value = S.product; $('#selWindow').value = String(S.windowH); $('#selSlr').value = S.slr; $('#selStat').value = S.stat;
  syncControls(); legend();
  try {
    const r = await fetch('data/manifest.json', { cache: 'no-store' });
    if (!r.ok) throw Error(r.status === 404 ? 'no run has been built yet' : `HTTP ${r.status}`);
    S.m = await r.json();
  } catch (err) { $('#status').textContent = 'No data'; banner(`Could not load the forecast: ${err.message}.`); return; }
  $('#rngTime').max = String(S.m.steps.length - 1);
  statusText();
  // open on the linked hour, else the 3-hour step under way now
  const now = (Date.now() - Date.parse(S.m.run)) / 3.6e6, asked = p.get('hour') ? S.m.steps.indexOf(+p.get('hour')) : -1, next = S.m.steps.findIndex((s) => s >= now);
  await show(asked >= 0 ? asked : Math.max(0, next));
}
init();
})();

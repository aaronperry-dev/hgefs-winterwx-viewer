"""Top-down Bourgouin precipitation type and snowfall for one member's columns, integrated in short sub-steps.

Type follows the revised Bourgouin method (Birk et al. 2021, Wea. Forecasting 36, 425-438): each column is scanned for
wet-bulb melting energy (ME) and refreezing energy (RE), and an ice-crystal check on cloud-top temperature decides whether
hydrometeors start as ice. A falling particle is followed from the top down: ice -> melted by each warm layer -> refrozen
by the cold layer beneath it -> type at the ground.

The paper's four "probabilities" can all be 100 % at once, so they cannot be used directly as fractions of the
precipitation. Here the unclipped scores are normalized to shares that sum to 1. For a surface melting layer the snow
share is then 95 % at ME = 0.8 J/kg, 50 % at 4.6 and 7 % at 13.2, close to Bourgouin's (2000) limits (snow below 5.6 J/kg,
rain above 13.2, mixed between).

Sub-steps: a 3-hour step is cut into SUBSTEPS slices of 18 minutes. The column is interpolated to the middle of each slice
and typed there, and that slice's liquid goes to the types it diagnoses. Rain for 90 % of a step and snow for the last
10 % therefore gives 90 % rain and 10 % snow, not "rain".

What makes frontal timing work (rain changing to ice or snow behind a cold front, precipitation ending as the cold arrives):
the in-between hours of the 6-hourly AIGEFS follow the 3-hourly GEFS mean instead of a straight line (midpoint), and the liquid is
spread through each step by its trend from step to step (slice_weights).

The constants marked FIT were chosen by leave-one-storm-out scoring against HRRR hourly types; see VERIFICATION.md.
"""
from __future__ import annotations
import numpy as np

G, RD, EPS, T0 = 9.80665, 287.05, 0.62198, 273.15
SUBSTEPS = 10                    # slices in each 3-hour step (18 minutes, 10 % of the step)
WET_3H_MM = 0.3                  # 3-hour liquid needed to show a type (0.012 in)
RAIN, SNOW, SLEET, FZRA = range(4)
FZRA_MAX_T2, SLEET_MAX_T2 = 1.0, 3.0      # degC; warmer than this the freezing rain / sleet share becomes rain
KUCHERA_RANGE = (5.0, 25.0)
FZ_CENTER, FZ_WIDTH = 0.0, 0.15           # FIT: surface wet-bulb (degC) where liquid starts to freeze, and its spread
COOL, ASCENT, COOL_MAX = 4.0, (0.9, 1.5), 8.0   # FIT: dynamic cooling, J/kg per mm/h; 850-mb ascent ramp (Pa/s); limit (J/kg)
SURE_RAIN_C = 8.0
GEFS_LEVELS = (1000, 925, 850, 700, 500)


def es_water(t):
    return 6.1094 * np.exp(17.625 * t / (243.04 + t))


def es_ice(t):
    return np.where(t < 0, 6.1121 * np.exp(22.587 * t / (273.86 + t)), es_water(t))


def vapor_pressure(q, p):
    return q * p / (EPS + (1 - EPS) * q)


def wet_bulb(t, e, p):
    """Psychrometric wet-bulb (degC) over water by Newton's method; e, p in mb."""
    e = np.minimum(e, es_water(t))
    tw = t - 0.4 * np.minimum(t - dewpoint(e), 30)
    for _ in range(8):
        es, gam = es_water(tw), 6.6e-4 * p
        f = es - gam * (1 + 1.15e-3 * tw) * (t - tw) - e
        df = es * 17.625 * 243.04 / (243.04 + tw) ** 2 + gam * (1 + 1.15e-3 * (2 * tw - t))
        tw = np.clip(tw - f / df, -110, t)
    return tw


def dewpoint(e):
    ln = np.log(np.maximum(e, 1e-5) / 6.1094)
    return 243.04 * ln / (17.625 - ln)


def heights(msl, t2, t, q, levels):
    """Heights (m) of the pressure levels from sea-level pressure and the virtual temperature profile (hypsometric)."""
    tv = (t + T0) * (1 + 0.608 * q)
    lo = RD / G * tv[0] * np.log(msl / levels[0])
    out = [lo]
    for k in range(1, len(levels)):
        out.append(out[-1] + RD / G * (tv[k - 1] + tv[k]) / 2 * np.log(levels[k - 1] / levels[k]))
    return np.stack(out)


def surface(t2, msl, zs, q, levels):
    """Surface pressure (mb, from sea-level pressure and terrain) and 2-m vapor pressure (from the humidity profile at that
    pressure): HGEFS publishes neither surface pressure nor any 2-m moisture."""
    sp = msl * np.exp(-G * zs / (RD * (t2 + T0 + 0.0065 * zs / 2)))
    qs = q[0].copy()
    for k in range(len(levels) - 1):
        lo, hi = levels[k + 1], levels[k]
        inside = (sp <= hi) & (sp > lo)
        w = np.log(np.clip(sp, lo, hi) / lo) / np.log(hi / lo)
        qs = np.where(inside, q[k + 1] + w * (q[k] - q[k + 1]), qs)
    return sp, np.minimum(vapor_pressure(qs, sp), es_water(t2))


def layer_energy(a, b, dz):
    """Exact warm and cold g*Tw/T0*dz areas (J/kg) of a layer with linear Tw."""
    wa, wb, ca, cb = np.maximum(a, 0), np.maximum(b, 0), np.maximum(-a, 0), np.maximum(-b, 0)
    cross, s = a * b < 0, np.maximum(np.abs(a) + np.abs(b), 1e-12)
    k = 0.5 * dz * G / T0
    return k * np.where(cross, (wa + wb) ** 2 / s, wa + wb), k * np.where(cross, (ca + cb) ** 2 / s, ca + cb)


def ice_score(t):
    """Birk et al. (2021) Eq. 2: chance (%) of ice in a cloud whose coldest temperature is t (degC)."""
    c = np.clip(t, -15.0, -7.0)
    poly = -0.065 * c ** 4 - 3.1544 * c ** 3 - 56.414 * c ** 2 - 449.6 * c - 1308
    return np.where(t <= -15, 100.0, np.where(t >= -7, 0.0, np.clip(poly, 0, 100)))


def column(t2, msl, zs, t, z, q, levels, rescale_rh=True, e2=None):
    """Scan flattened columns. e2: 2-m vapor pressure (mb) where the model publishes it. t, z, q: (level, cell), levels from 1000 mb upward. Returns a dict of 1-D arrays."""
    sp, derived = surface(t2, msl, zs, q, levels)
    e2 = derived if e2 is None else np.minimum(e2, es_water(t2))
    tw2 = wet_bulb(t2, e2, sp)
    n = len(levels)
    p = np.asarray(levels, float)[:, None]
    e = vapor_pressure(q, p)
    tw, rh = wet_bulb(t, e, p), 100 * e / es_ice(t)
    rh2 = 100 * e2 / es_ice(t2)
    above = (p < sp) & (z > zs + 2)
    if rescale_rh:
        # A model column is often a little below saturation where it is precipitating, most of all in the AI members. Scale it
        # so its moistest layer (925-400 mb) is saturated with respect to ice; never scale it down.
        mid = above & (p <= 925) & (p >= 400)
        top = np.max(np.where(mid, rh, 0), axis=0)
        f = np.clip(100 / np.maximum(top, 1), 1, 1.8)
        rh, rh2 = rh * f, rh2 * f
    z0 = zs + 2.0
    pz, pt, pw, pr = z0.copy(), t2.copy(), tw2.copy(), rh2.copy()
    zero = np.zeros_like(t2)
    me, re, eme, cold = zero.copy(), zero.copy(), zero.copy(), zero.copy()
    moist, dry, ice, tmin = zero.copy(), zero.copy(), zero.copy(), np.full_like(t2, np.inf)
    blocked = np.zeros(t2.shape, bool)
    peak = np.full_like(t2, np.nan)
    wbz = np.where(tw2 <= 0, 0.0, np.nan)
    tmax500 = t2.copy()
    for k in range(n):
        ok = above[k]
        dz = np.where(ok, z[k] - pz, 0)
        T, W, R = np.where(ok, t[k], pt), np.where(ok, tw[k], pw), np.where(ok, rh[k], pr)
        pos, neg = layer_energy(pw, W, dz)
        # Refreezing counts only cold air that lies below a warm layer.
        warm = pos > 0
        into, out_ = (pw < 0) & (W > 0), (pw > 0) & (W < 0)
        re = np.where(warm, re + cold + np.where(into, neg, 0), re)
        eme += np.where(warm & (re > 0), pos, 0)
        cold = np.where(warm, np.where(out_, neg, 0), cold + neg)
        me += pos
        if 700 <= levels[k] <= 925:
            peak = np.where(ok, np.fmax(peak, W), peak)
        if levels[k] >= 500:
            tmax500 = np.where(ok, np.maximum(tmax500, T), tmax500)
        cross = ok & (pw * W <= 0) & (pw != W)
        wbz = np.where(cross, pz - z0 + dz * np.abs(pw) / np.maximum(np.abs(W - pw), 1e-12), wbz)
        # Ice source: moist layers (RH over ice > 75 %) deeper than 1 km, not above a dry gap deeper than 1.5 km.
        m0, m1 = pr > 75, R > 75
        frac = np.where(m0 != m1, np.clip((75 - pr) / np.where(R != pr, R - pr, 1), 0, 1), 1.0)
        tm = pt + frac * (T - pt)
        for depth, ta, tb, wetair in ((dz * frac, pt, tm, m0), (dz * (1 - frac), tm, T, m1)):
            act = depth > 0
            a_m, a_d = act & wetair, act & ~wetair
            moist = np.where(a_m, moist + depth, np.where(a_d, 0, moist))
            tmin = np.where(a_m, np.minimum(tmin, np.minimum(ta, tb)), np.where(a_d, np.inf, tmin))
            dry = np.where(a_d, dry + depth, np.where(a_m, 0, dry))
            blocked |= dry > 1500
            good = a_m & (moist > 1000) & ~blocked
            ice = np.where(good, np.maximum(ice, ice_score(tmin)), ice)
        pz, pt, pw, pr = np.where(ok, z[k], pz), T, W, R
    return {"t2": t2, "tw2": tw2, "me": me, "re": re, "eme": eme, "ice": ice, "peak": peak, "wbz": wbz, "tmax500": tmax500}


def dynamic_cooling(rate, omega):
    """Melting energy (J/kg) taken out of a surface-based melting layer under strong ascent and heavy precipitation.

    Lifting and melting snow cool the layer toward 32 F, which can flip rain to snow under a heavy band. The model
    temperatures already hold what a 0.25-0.5 degree grid resolves; narrow bands are stronger than that. It acts only where
    the member itself has strong 850-mb ascent, and is limited to COOL_MAX."""
    lift = np.clip((-omega - ASCENT[0]) / (ASCENT[1] - ASCENT[0]), 0, 1)
    return np.minimum(COOL * rate * lift, COOL_MAX)


def type_shares(c, rate=0.0, omega=0.0):
    """(rain, snow, sleet, freezing rain) shares of the precipitation reaching the ground; they sum to 1.

    rate: mm/h; omega: 850-mb vertical velocity (Pa/s)."""
    re, eme, tw2, t2 = c["re"], c["eme"], c["tw2"], c["t2"]
    me = eme + np.maximum(np.maximum(c["me"] - eme, 0) - dynamic_cooling(rate, omega), 0)
    # No melting layer over a sub-freezing surface: ice-initiated. Eight pressure levels cannot resolve the shallow
    # ice-free clouds behind true freezing drizzle, and assuming them turns ordinary snow into freezing drizzle.
    i = np.where((me < 0.5) & (tw2 <= 0), 1.0, np.clip(c["ice"] / 100, 0, 1))
    snow = 1540 * np.exp(-0.29 * me)
    sleet = np.where((eme > 0) & (re > 0), np.maximum(2.3 * re - 42 * np.log1p(eme) + 3, 0), 0)
    liquid = np.maximum(-2.1 * re + 0.2 * me + 458, 0) * np.minimum(me / 5, 1)
    total = np.maximum(snow + sleet + liquid, 1e-9)
    s, p, l = i * snow / total, i * sleet / total, i * liquid / total + (1 - i)
    # Freezing rain or rain: freezes from a 32 F surface wet-bulb down, over a few tenths of a degree.
    fz = np.where(tw2 > 0, 0, l / (1 + np.exp(np.clip((tw2 - FZ_CENTER) / FZ_WIDTH, -30, 30))))
    rain = l - fz
    rain = rain + np.where(t2 > FZRA_MAX_T2, fz, 0) + np.where(t2 > SLEET_MAX_T2, p, 0)
    fz, p = np.where(t2 > FZRA_MAX_T2, 0, fz), np.where(t2 > SLEET_MAX_T2, 0, p)
    return np.stack([rain, s, p, fz])


def kuchera(tmax500):
    """Kuchera snow ratio from the warmest temperature between the surface and 500 mb."""
    d = 271.16 - (tmax500 + T0)
    return np.clip(12 + np.where(d < 0, 2 * d, d), *KUCHERA_RANGE)


def melt_efficiency(tw2):
    """Share of falling snow that accumulates: 1 up to a 34.7 F surface wet-bulb, 0 from 37.4 F."""
    return np.interp(tw2, [1.5, 3.0], [1.0, 0.0])


def three_hour_split(tp6, timing):
    """First and second 3-hour liquid of a 6-hour HGEFS bucket. The GEFS mean gives the split; 0.2 mm of evenly spread
    precipitation is added to it so that near-dry GEFS cells fall back to half and half. The 6-hour HGEFS total is kept."""
    if timing is None:
        return tp6 / 2, tp6 / 2
    f = np.clip((timing["tp1"] + 0.1) / (timing["tp6"] + 0.2), 0, 1)
    return tp6 * f, tp6 * (1 - f)


STATE = ("t2", "msl", "w850", "t", "z", "q")


def mix(a, b, w):
    """Columns a fraction w (0-1) of the way from a to b."""
    return {k: a[k] + w * (b[k] - a[k]) for k in STATE}


def to_levels(d, levels):
    """A field on GEFS_LEVELS carried to the HGEFS levels: linear in ln p, fading out above 500 mb."""
    lg, out = [np.log(p) for p in GEFS_LEVELS], []
    for p in levels:
        if p < 500:
            out.append(d[-1] * (0.6 if p >= 400 else 0.3))
            continue
        k = next(k for k in range(len(GEFS_LEVELS) - 1) if GEFS_LEVELS[k + 1] <= p)
        w = (np.log(p) - lg[k + 1]) / (lg[k] - lg[k + 1])
        out.append(d[k + 1] + w * (d[k] - d[k + 1]))
    return np.stack(out)


def midpoint(a, b, timing, levels):
    """The column 3 hours after a and before b (6-hourly HGEFS times). A straight line between them, plus the amount by which
    the GEFS mean at that hour departs from its own straight line: fronts, evaporative cooling and the daily cycle do not
    move linearly. timing["a"|"m"|"b"] hold GEFS t2, msl, w850 and t, q on GEFS_LEVELS."""
    out = mix(a, b, 0.5)
    if timing is not None:
        d = {k: timing["m"][k] - (timing["a"][k] + timing["b"][k]) / 2 for k in ("t2", "msl", "w850", "t", "q")}
        for k in ("t2", "msl", "w850"):
            out[k] = out[k] + d[k]
        out["t"] = out["t"] + to_levels(d["t"], levels)
        out["q"] = np.maximum(out["q"] + to_levels(d["q"], levels), 0)
    return out


def slice_weights(before, now, after, n=SUBSTEPS):
    """Share of a step's liquid in each slice (n, ...), adding to 1. Precipitation that is increasing or ending from step to
    step is sloped inside the step (limited linear reconstruction); a peak or an isolated step stays steady."""
    up, down = now - before, after - now
    slope = np.where(up * down > 0, np.sign(up) * np.minimum(np.abs(up), np.abs(down)), 0)
    slope = np.clip(slope / np.maximum(now, 1e-9), -2, 2)
    x = (np.arange(n) + 0.5) / n - 0.5
    return (1 + slope[None] * x.reshape((n,) + (1,) * now.ndim)) / n


def three_hour_step(a, b, liquid, zs, levels, before=None, after=None, substeps=SUBSTEPS):
    """Integrate one member's 3-hour step between columns a and b.

    liquid: the step's total (mm); before, after: the neighboring steps' totals. Returns 2-D fields: amounts (rain, snow
    water, sleet, freezing rain; mm) that add up to `liquid`, snowfall with the Kuchera ratio (mm of depth) and snow water
    that accumulates (mm).

    Only cells that could change phase are sliced. A column at or below freezing at every level at both ends is snow
    throughout, and one with 2-m temperature of at least SURE_RAIN_C at both ends is rain.
    """
    shape = liquid.shape
    wet = liquid > 0.02
    warmest = np.maximum(np.maximum(a["t2"], b["t2"]), np.maximum(a["t"].max(0), b["t"].max(0)))
    sure_snow = wet & (warmest <= 0)
    sure_rain = wet & (np.minimum(a["t2"], b["t2"]) >= SURE_RAIN_C)
    amounts = np.zeros((4,) + shape)
    depth, stick = np.zeros(shape), np.zeros(shape)
    amounts[RAIN] = np.where(sure_rain | ~wet, liquid, 0)
    if sure_snow.any():
        m = sure_snow
        ratio = (kuchera(warmest_low(a, zs, levels)[m]) + kuchera(warmest_low(b, zs, levels)[m])) / 2
        amounts[SNOW][m] = stick[m] = liquid[m]
        depth[m] = liquid[m] * ratio
    idx = np.flatnonzero(wet & ~sure_snow & ~sure_rain)
    if idx.size == 0:
        return {"amounts": amounts, "snow": depth, "stick": stick}
    flat = lambda v: v.reshape(v.shape[0], -1)[:, idx] if v.ndim == 3 else v.ravel()[idx]
    keys = [k for k in STATE + ("e2",) if k in a and k in b]
    A, B, z0, total = {k: flat(a[k]) for k in keys}, {k: flat(b[k]) for k in keys}, flat(zs), flat(liquid)
    weights = slice_weights(flat(liquid if before is None else before), total, flat(liquid if after is None else after), substeps)
    amt, dep, stk = np.zeros((4, idx.size)), np.zeros(idx.size), np.zeros(idx.size)
    for j in range(substeps):
        w = (j + 0.5) / substeps
        f, mm = {k: A[k] + w * (B[k] - A[k]) for k in keys}, total * weights[j]
        c = column(f["t2"], f["msl"], z0, f["t"], f["z"], f["q"], levels, e2=f.get("e2"))
        s = type_shares(c, mm * substeps / 3, f["w850"])
        amt += s * mm
        kept = s[SNOW] * mm * melt_efficiency(c["tw2"])
        stk += kept
        dep += kept * kuchera(c["tmax500"])
    amounts.reshape(4, -1)[:, idx] = amt
    depth.ravel()[idx], stick.ravel()[idx] = dep, stk
    return {"amounts": amounts, "snow": depth, "stick": stick}


def warmest_low(c, zs, levels):
    """Warmest temperature (degC) between the ground and 500 mb."""
    out = c["t2"].copy()
    for k, p in enumerate(levels):
        if p >= 500:
            out = np.where((c["z"][k] > zs + 2) & (p < c["msl"]), np.maximum(out, c["t"][k]), out)
    return out

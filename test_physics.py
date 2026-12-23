"""python -m unittest -v   (no network needed)"""
import gzip
import unittest
import numpy as np
import build as B
import hgefs_source as H
import physics as P

LV = H.LEVELS
ZL = np.array([110., 780., 1480., 3050., 4300., 5700., 7400., 9500.])          # m, a typical cold-season column


def col(t2, temps, shape=(1, 1), rh=0.98, msl=1012.):
    """One saturated-ish column on a small grid; temps are degC on LV."""
    t = np.array(temps, float)
    e = rh * P.es_water(t)
    q = P.EPS * e / (np.array(LV) - (1 - P.EPS) * e)
    g = lambda v: np.broadcast_to(np.asarray(v, float)[:, None, None], (len(LV), *shape)).copy()
    return {"t2": np.full(shape, float(t2)), "msl": np.full(shape, msl), "w850": np.zeros(shape), "t": g(t), "z": g(ZL), "q": g(q)}


def shares(f):
    c = P.column(f["t2"].ravel(), f["msl"].ravel(), np.zeros(1), f["t"].reshape(8, -1), f["z"].reshape(8, -1), f["q"].reshape(8, -1), LV)
    return P.type_shares(c)[:, 0], {k: v[0] for k, v in c.items()}


ALOFT = [-22., -38., -55.]
SNOW = col(-4, [-4, -6, -9, -11, -16, *ALOFT])
RAIN = col(9, [8.5, 6, 3, -3, -10, *ALOFT])
FZRA = col(-2.5, [-2.0, 3.5, 6, -1, -9, *ALOFT])
SLEET = col(-7, [-7.5, -9, 1.5, -4, -11, *ALOFT])


class Types(unittest.TestCase):
    def test_four_classic_soundings(self):
        for f, k in ((RAIN, P.RAIN), (SNOW, P.SNOW), (SLEET, P.SLEET), (FZRA, P.FZRA)):
            s, c = shares(f)
            self.assertAlmostEqual(s.sum(), 1, places=9)
            self.assertEqual(int(s.argmax()), k, (s.round(2), c))
            self.assertGreater(s[k], 0.6)

    def test_bourgouin_2000_melting_limits(self):
        def snow_share(me):
            z = np.zeros(1)
            c = {"me": z + me, "re": z, "eme": z, "ice": z + 100, "tw2": z + 0.5, "t2": z + 1}
            return P.type_shares(c)[P.SNOW, 0]
        self.assertGreater(snow_share(1), 0.9)
        self.assertAlmostEqual(snow_share(4.6), 0.5, delta=0.02)
        self.assertLess(snow_share(13.2), 0.08)

    def test_energy_is_the_analytic_area(self):
        pos, neg = P.layer_energy(np.array([2.]), np.array([-2.]), np.array([1000.]))
        self.assertAlmostEqual(pos[0], 0.5 * 500 * 2 * P.G / P.T0, places=9)
        self.assertAlmostEqual(neg[0], pos[0], places=9)

    def test_wet_bulb_closes_the_psychrometric_equation(self):
        t, p = np.array([-20., 0., 5., 25.]), 900.
        e = 0.6 * P.es_water(t)
        tw = P.wet_bulb(t, e, p)
        np.testing.assert_allclose(P.es_water(tw) - 6.6e-4 * (1 + 1.15e-3 * tw) * p * (t - tw), e, atol=1e-6)

    def test_temperature_gates(self):
        z = np.zeros(1)
        c = {"me": z + 60, "re": z + 40, "eme": z + 60, "ice": z + 100, "tw2": z - 0.5, "t2": z + 1.5}
        s = P.type_shares(c)[:, 0]
        self.assertEqual(s[P.FZRA], 0)
        self.assertAlmostEqual(s.sum(), 1)

    def test_mean_column_dryness_does_not_become_drizzle(self):
        dry = col(1.0, [0.8, -1.5, -5, -11, -16, *ALOFT], rh=0.62)
        self.assertGreater(shares(dry)[0][P.SNOW], 0.9)


    def test_freezing_line_is_gradual_and_stops_at_a_32f_wet_bulb(self):
        def fz(tw2):
            z = np.zeros(1)
            s = P.type_shares({"me": z + 60, "re": z + 10, "eme": z + 60, "ice": z + 100, "tw2": z + tw2, "t2": z + tw2})[:, 0]
            return s[P.FZRA] / (s[P.FZRA] + s[P.RAIN])
        self.assertEqual(fz(0.1), 0)
        self.assertGreater(fz(-3), 0.95)
        self.assertLess(fz(-0.1), fz(-1))

    def test_member_types_get_their_weight(self):
        z = np.zeros(1)
        c = {"me": z + 60, "re": z, "eme": z, "ice": z + 100, "tw2": z + 2, "t2": z + 3}
        s = P.type_shares(c, flags=np.array([[0.4], [0.4], [0.], [0.]]))[:, 0]
        self.assertAlmostEqual(s[P.SNOW], 0.5 * P.FLAG_WEIGHT, places=3)
        self.assertAlmostEqual(s.sum(), 1)


class Cooling(unittest.TestCase):
    C = {k: np.zeros(1) + v for k, v in {"me": 9, "re": 0, "eme": 0, "ice": 100, "tw2": 0.8, "t2": 1.2}.items()}

    def snow(self, rate, omega):
        return P.type_shares(self.C, rate, omega)[P.SNOW, 0]

    def test_heavy_band_flips_rain_to_snow(self):
        self.assertLess(self.snow(0.5, 0), 0.25)
        self.assertGreater(self.snow(3, -1.6), 0.9)

    def test_needs_both_ascent_and_rate(self):
        self.assertAlmostEqual(self.snow(3, -0.5), self.snow(0, 0))
        self.assertAlmostEqual(self.snow(0, -2), self.snow(0, 0))

    def test_limited(self):
        self.assertEqual(P.dynamic_cooling(np.array([50.]), np.array([-5.]))[0], P.COOL_MAX)

    def test_warm_layer_aloft_is_untouched(self):
        c = dict(self.C, eme=np.array([9.]), re=np.array([60.]), tw2=np.array([-3.]), t2=np.array([-3.]))
        np.testing.assert_allclose(P.type_shares(c, 5, -2), P.type_shares(c, 0, 0))


ZERO = np.zeros((1, 1))


class Substeps(unittest.TestCase):
    """Changeovers inside the 3-hour step."""

    def changeover(self, at, **kw):
        """Rain column until `at` (fraction of the step), snow column after it, 6 mm falling in the step."""
        orig, flat = P.mix, lambda f: {k: v.reshape(v.shape[0], -1) if v.ndim == 3 else v.ravel() for k, v in f.items()}
        P.mix = lambda a, b, w: flat(RAIN if w < at else SNOW)
        try:
            return P.three_hour_step(RAIN, SNOW, np.full((1, 1), 6.0), ZERO, LV, **kw)
        finally:
            P.mix = orig

    def test_ninety_percent_rain_ten_percent_snow(self):
        r = self.changeover(0.9)
        a = r["amounts"][:, 0, 0] / 6.0
        self.assertAlmostEqual(a[P.RAIN], 0.9, delta=0.01)
        self.assertAlmostEqual(a[P.SNOW], 0.1, delta=0.01)
        self.assertEqual((r["first"][0, 0], r["last"][0, 0]), (P.RAIN, P.SNOW))

    def test_cold_air_chasing_departing_rain_gives_less_snow(self):
        f = lambda v: np.full((1, 1), v)
        ending = self.changeover(0.5, before=f(12.), after=f(0.))["amounts"][P.SNOW, 0, 0]
        anafrontal = self.changeover(0.5, before=f(0.), after=f(12.))["amounts"][P.SNOW, 0, 0]
        self.assertAlmostEqual(ending, 2.25, places=2)
        self.assertAlmostEqual(anafrontal, 3.75, places=2)

    def test_anafrontal_sequence_rain_ice_snow(self):
        """Shallow cold air undercuts a warm layer that then cools: rain, then freezing rain, then snow."""
        stages = [RAIN, FZRA, SNOW, SNOW]
        lead = [int(P.three_hour_step(a, a, np.full((1, 1), 3.), ZERO, LV)["amounts"][:, 0, 0].argmax()) for a in stages]
        self.assertEqual(lead, [P.RAIN, P.FZRA, P.SNOW, P.SNOW])

    def test_slices_add_to_one(self):
        b, n, a = np.array([0., 9., 1., 0.]), np.array([5., 5., 5., 1.]), np.array([12., 0., 1., 90.])
        w = P.slice_weights(b, n, a)
        np.testing.assert_allclose(w.sum(0), 1)
        self.assertGreaterEqual(w.min(), 0)

    def test_liquid_is_conserved(self):
        r = P.three_hour_step(RAIN, SNOW, np.array([[7.3]]), ZERO, LV, np.array([[2.]]), np.array([[9.]]), np.full((4, 1, 1), .25))
        self.assertAlmostEqual(r["amounts"].sum(), 7.3, places=9)

    def test_six_hour_bucket_split(self):
        tp = np.array([[10., 4., 0.]])
        tm = {"tp1": np.array([[9., 0., 0.]]), "tp6": np.array([[10., 0., 0.]])}
        a, b = P.three_hour_split(tp, tm)
        np.testing.assert_allclose(a + b, tp)
        self.assertAlmostEqual(a[0, 0], 8.92, places=2)
        self.assertAlmostEqual(a[0, 1], 2)          # GEFS dry: half and half

    def test_midpoint_follows_gefs(self):
        g = lambda t: {"t2": ZERO + t, "msl": ZERO + 1000, "w850": ZERO, "t": np.zeros((5, 1, 1)) + t, "q": np.zeros((5, 1, 1)) + .002}
        m = P.midpoint(RAIN, SNOW, {"a": g(4.), "m": g(-3.), "b": g(-4.)}, LV)          # front already through at mid-point
        line = P.midpoint(RAIN, SNOW, None, LV)
        self.assertAlmostEqual((m["t2"] - line["t2"])[0, 0], -3)
        np.testing.assert_allclose((m["t"] - line["t"])[:6, 0, 0], -3)
        self.assertAlmostEqual((m["t"] - line["t"])[7, 0, 0], -0.9)


class Snowfall(unittest.TestCase):
    def test_kuchera(self):
        self.assertAlmostEqual(P.kuchera(np.array([271.16 - P.T0]))[0], 12)
        self.assertAlmostEqual(P.kuchera(np.array([0.]))[0], 12 - 2 * 1.99, places=6)
        self.assertAlmostEqual(P.kuchera(np.array([-10.]))[0], 12 + 8.01, places=6)

    def test_melting_on_the_ground(self):
        np.testing.assert_allclose(P.melt_efficiency(np.array([0, 1.5, 2.25, 3, 5])), [1, 1, .5, 0, 0])


class Files(unittest.TestCase):
    def test_grib_message_split(self):
        m = lambda n: b"GRIB\0\0\0\2" + n.to_bytes(8, "big") + b"x" * (n - 16)
        self.assertEqual([len(x) for x in H.split_messages(m(40) + m(25))], [40, 25])
        with self.assertRaises(ValueError):
            H.split_messages(b"HTML" + m(40))

    def test_frames_are_three_hourly_and_run_totals_add_up(self):
        shape = (H.NY, H.NX)
        def read(step):
            f = col(2 - step, [2 - step, -1 - step, -6, -11, -16, *ALOFT], shape)
            return dict(f, tp=np.full(shape, 6.0)) if step else f
        got = list(B.frames(read, {}, 12, np.zeros(shape)))
        self.assertEqual([g[0] for g in got], [3, 6, 9, 12])
        self.assertEqual([g[2]["native"] for g in got], [False, True, False, True])
        last = got[-1][1]
        total = sum(last[k][0, 0] for k in ("rain", "swe", "sleet", "fzra"))
        self.assertAlmostEqual(total, 12 / 25.4, places=9)
        raw = gzip.decompress(B.pack(last))
        self.assertEqual(len(raw), H.NX * H.NY * sum(np.dtype(f[1]).itemsize for f in B.FIELDS))


if __name__ == "__main__":
    unittest.main()

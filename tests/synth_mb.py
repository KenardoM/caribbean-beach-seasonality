"""Synthetic multi-band transect profiles with known truth and two seasonal optical biases:
  * vegetation behind the beach is greener (lower SWIR) in the wet season (Jun–Nov)
  * sun glint brightens the water in summer (strongest in June)
Truth: annual shoreline cycle with amplitude A and most-landward month M."""
import numpy as np, pandas as pd

SAND = dict(B2=.22, B3=.24, B4=.26, B8=.30, B11=.35, B12=.30)
WATER = dict(B2=.09, B3=.07, B4=.04, B8=.025, B11=.010, B12=.008)
VEG = dict(B2=.06, B3=.08, B4=.05, B8=.35, B11=.20, B12=.10)
WETSAND = dict(B2=.15, B3=.16, B4=.17, B8=.18, B11=.12, B12=.09)
BANDS = ["B2", "B3", "B4", "B8", "B11", "B12"]


def season_frac(times):
    t = pd.DatetimeIndex(pd.to_datetime(times, utc=True))
    return np.asarray((t.dayofyear - 1) / 365.25)


def truth(times, A=4.0, month_landward=9.5):
    import cs_common as cs
    ty = cs.decimal_years(times)
    phi_max = 2 * np.pi * (((month_landward - 1) / 12 + 0.5) % 1)
    return A * np.cos(2 * np.pi * ty - phi_max)


def make_mb_profiles(times, n_transects, n_k, step, x0_series, rng, veg_from_m=60.0, ww_prob=0.15, glint_amp=0.035):
    """Returns DataFrame ts,tile,t,k,B2..B12 (x1e4 ints),cs for every image/transect/sample."""
    f = season_frac(times)
    wet = 0.5 * (1 - np.cos(2 * np.pi * (f - 0.2)))            # 0 in ~Mar, 1 in ~Sep (wet season greenness)
    glint = np.clip(np.cos(2 * np.pi * (f - 0.45)), 0, None)    # peaks late June
    ch = np.arange(n_k) * step
    recs = []
    for i, tm in enumerate(times):
        ts = int((tm - pd.Timestamp("2015-01-01", tz="UTC")).total_seconds())
        veg = dict(VEG); veg["B11"] = VEG["B11"] - 0.08 * wet[i]; veg["B12"] = VEG["B12"] - 0.04 * wet[i]
        wat = {b: WATER[b] + glint_amp * glint[i] for b in BANDS}
        for t in range(n_transects):
            x = x0_series[i] + rng.normal(0, 3)
            w_water = 1 / (1 + np.exp(-(ch - x) / 6.0))                      # land -> water mixing
            w_veg = 1 / (1 + np.exp((ch - veg_from_m) / 8.0))                 # vegetation at the back
            w_wet = np.exp(-((ch - (x - 12)) / 8.0) ** 2) * (1 - w_water)     # wet-sand band just landward
            prof = {}
            for b in BANDS:
                land = w_veg * veg[b] + (1 - w_veg) * SAND[b]
                land = (1 - w_wet) * land + w_wet * WETSAND[b]
                v = (1 - w_water) * land + w_water * wat[b]
                prof[b] = np.clip(v + rng.normal(0, 0.006, n_k), 0.001, None)
            if rng.random() < ww_prob:                                         # foam just seaward
                foam = np.exp(-((ch - (x + 25)) / 7.0) ** 2) * 0.8
                for b, add in zip(BANDS, (.25, .28, .26, .16, .02, .01)):
                    prof[b] = prof[b] + foam * add
            csv = np.full(n_k, 95 if rng.random() > 0.07 else 20)
            recs.append(np.column_stack([np.full(n_k, ts), np.full(n_k, t), np.arange(n_k)]
                                        + [np.round(prof[b] * 1e4) for b in BANDS] + [csv]))
    arr = np.vstack(recs).astype("int64")
    df = pd.DataFrame(arr, columns=["ts", "t", "k"] + BANDS + ["cs"])
    df.insert(1, "tile", "18QTF")
    return df


def make_s1_profiles(times, n_transects, n_k, step, x0_series, rng, geoms=("A_092", "D_150"), geom_shift=(0.0, 5.0)):
    """Synthetic Sentinel-1 VV/VH (dB x100): land ~ -9 dB, water ~ -19 dB, speckle-like noise."""
    ch = np.arange(n_k) * step
    recs = []
    for i, tm in enumerate(times):
        ts = int((tm - pd.Timestamp("2015-01-01", tz="UTC")).total_seconds())
        gi = i % len(geoms)
        for t in range(n_transects):
            x = x0_series[i] + geom_shift[gi] + rng.normal(0, 5)
            w = 1 / (1 + np.exp(-(ch - x) / 8.0))
            vv = (1 - w) * -9.0 + w * -19.0 + rng.normal(0, 1.5, n_k)
            vh = vv - 7 + rng.normal(0, 1.5, n_k)
            recs.append(pd.DataFrame({"ts": ts, "tile": geoms[gi], "t": t, "k": np.arange(n_k),
                                      "VV": np.round(vv * 100).astype(int), "VH": np.round(vh * 100).astype(int)}))
    return pd.concat(recs, ignore_index=True)

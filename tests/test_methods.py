import os, tempfile
import sys, numpy as np, pandas as pd
sys.path.insert(0, 'code'); sys.path.insert(0, 'tests')
import cs_common as cs, synth_mb as sm
cfg = dict(cs.DEFAULT_CONFIG)
rng = np.random.default_rng(7)
times = pd.date_range("2017-01-04 15:32", "2025-09-30", freq="5D", tz="UTC")
times = times[rng.random(len(times)) > 0.4]
n_k, step, ntr = 41, 10.0, 8
x_true = 200 + sm.truth(times, A=4.0, month_landward=9.5)
df = sm.make_mb_profiles(times, ntr, n_k, step, x_true, rng)
df.to_csv(os.path.join(tempfile.gettempdir(), 'mb_test.csv'), index=False)
prof = cs.read_mb_profiles(os.path.join(tempfile.gettempdir(), 'mb_test.csv'))
print(prof.cls.value_counts(normalize=True).round(3).to_dict())
res = {}
base = None
for name, kw in cs.METHODS.items():
    kw = dict(kw)
    if name == "fixed":
        kw["fixed_threshold"] = float(base.loc[base.threshold_ok, "threshold"].median())
    pos, imgs = cs.extract_positions(prof, "S", n_k, cfg, 200.0, **kw)
    if name == "otsu_all": base = imgs
    sa = cs.site_mean_anomaly(pos, n_transects=ntr)
    f = cs.harmonic_fit(cs.decimal_years(sa.time), sa.anom)
    res[name] = (round(f.A1, 2), round(f.month_min1, 2), len(sa))
    print(f"{name:9s} A1={f.A1:5.2f} m  landward month={f.month_min1:5.2f}  n={len(sa)}")
print("truth     A1= 4.00 m  landward month= 9.50")
for k in ("mid_nir",):
    a, m, _ = res[k]
    assert abs(a - 4) < 0.6 and abs(m - 9.5) < 0.5, f"{k} should recover truth"
a2, m2, _ = res["otsu_all"]
assert abs(m2 - 9.5) > 0.6 or abs(a2 - 4) > 0.8, "test should show otsu_all is biased"
print("METHOD TEST PASSED")

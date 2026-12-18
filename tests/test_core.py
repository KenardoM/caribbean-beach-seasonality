import os, tempfile
import sys, math, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'code'))
import cs_common as cs
import geopandas as gpd
from shapely.geometry import Point, LineString, Polygon
from pyproj import Transformer

# ---------- synthetic island near Jamaica: circular, radius 5 km ----------
lon0, lat0 = -77.4, 18.1
epsg = cs.utm_epsg(lon0, lat0)
tf = Transformer.from_crs(4326, epsg, always_xy=True); tb = Transformer.from_crs(epsg, 4326, always_xy=True)
cx, cy = tf.transform(lon0, lat0)
R = 5000
ang = np.linspace(0, 2*np.pi, 721)
# OSM: land on the LEFT -> counter-clockwise around an island
ring = [(cx + R*np.cos(a), cy + R*np.sin(a)) for a in ang]
coast_ll = [tb.transform(*p) for p in ring]
# Overpass-like JSON
coast_js = {"elements": [{"type": "way", "id": 1, "geometry": [{"lon": x, "lat": y} for x, y in coast_ll]}]}
def beach_poly(a0, a1, w=60):
    a = np.linspace(a0, a1, 50)
    outer = [(cx + (R+10)*np.cos(t), cy + (R+10)*np.sin(t)) for t in a]
    inner = [(cx + (R-w)*np.cos(t), cy + (R-w)*np.sin(t)) for t in a[::-1]]
    pts = outer + inner + [outer[0]]
    return [tb.transform(*p) for p in pts]
beaches = []
for i,(a0,a1,surf) in enumerate([(np.radians(80),np.radians(100),"sand"),     # north-facing ~1.7 km
                                   (np.radians(260),np.radians(290),""),       # south-facing ~2.6 km
                                   (np.radians(170),np.radians(172),"sand"),   # too short
                                   (np.radians(0),np.radians(30),"pebbles")]): # not sand
    beaches.append({"type":"way","id":100+i,"tags":{"natural":"beach","surface":surf,"name":f"B{i}"},
                    "geometry":[{"lon":x,"lat":y} for x,y in beach_poly(a0,a1)]})
# also a relation duplicate of beach 0
beaches.append({"type":"relation","id":900,"tags":{"natural":"beach"},"members":[
    {"type":"way","role":"outer","geometry":[{"lon":x,"lat":y} for x,y in beach_poly(np.radians(82),np.radians(98))]}]})
b_gdf = cs.osm_beaches_to_gdf({"elements": beaches})
c_gdf = cs.osm_coastline_to_gdf(coast_js)
assert len(b_gdf) == 5 and len(c_gdf) == 1, (len(b_gdf), len(c_gdf))
cfg = dict(cs.DEFAULT_CONFIG)
sites, refl, trans = cs.build_region_sites("JAM", b_gdf, c_gdf, cfg)
print(sites[["site_id","name","length_m","n_transects","normal_az","facing"]])
assert len(sites) == 2, "expected 2 sites (short + pebbles removed, duplicate merged)"
fac = set(sites.facing)
assert fac == {"N","S"}, fac
# seaward check: transect sea end further from island centre than land end
for r in trans.itertuples():
    d0 = math.hypot(r.x0-cx, r.y0-cy) if r.epsg==epsg else None
    d1 = math.hypot(r.x1-cx, r.y1-cy)
    assert d1 > d0, "transect not pointing seaward"
print("transects OK:", len(trans))

# selection & pilot
sel = cs.select_sites(sites, 10, 4); print("selected", sel)
print("pilot", cs.suggest_pilot(sites))

# points
pts = cs.transect_points(trans, 10.0)
nk = pts.groupby(["site_id","transect_id"]).size().unique(); print("points per transect", nk)
assert nk.tolist() == [41]

# ---------- profiles & shoreline detection ----------
rng = np.random.default_rng(1)
n_k = 41; step = 10.0
times = pd.date_range("2017-01-01 15:30", "2025-12-31", freq="5D", tz="UTC")
ty = cs.decimal_years(times)
# true shoreline: mean 200 m, annual cycle A=4 m, most landward in mid-Sept (sea-level-like)
month_min = 9.5
phi_max = 2*np.pi*(((month_min-1)/12 + 0.5) % 1)
true = 200 + 4*np.cos(2*np.pi*ty - phi_max)
# tide: diurnal K1-like (23.934 h) + M2 sampled at fixed time -> alias
hrs = (times - times[0]) / pd.Timedelta(hours=1)
eta = 0.12*np.cos(2*np.pi*hrs/23.9345 + 0.7) + 0.08*np.cos(2*np.pi*hrs/12.4206 + 1.3) + 0.05*np.cos(2*np.pi*hrs/25.8193)
beta = 0.08
obs = true - eta/beta  # high tide -> landward
rows = []
for i, tm in enumerate(times):
    for t in range(10):
        x = obs[i] + rng.normal(0, 4)
        ch = np.arange(n_k)*step
        prof = np.tanh((ch - x)/15.0)*0.5 - 0.1 + rng.normal(0, 0.03, n_k)  # land neg, water pos
        cs_ = np.ones(n_k)
        if rng.random() < 0.1: cs_[:] = 0.2   # cloudy transect
        for k in range(n_k):
            rows.append((tm, "18QTF", t, k, prof[k], cs_[k]))
prof = pd.DataFrame(rows, columns=["time","tile","t","k","mndwi","cs"])
prof["ts"] = ((prof.time - pd.Timestamp("2015-01-01", tz="UTC")).dt.total_seconds()).astype("int64")
# duplicate tile for a few images
dup = prof[prof.time.isin(times[:5])].copy(); dup["tile"]="18QUF"; dup["time"] = dup["time"] + pd.Timedelta(seconds=4); dup["t"] = dup["t"] % 3
prof = pd.concat([prof, dup])
prof["time"] = cs.ts_to_time(prof["ts"]) if False else prof["time"]
pos, imgs = cs.extract_positions(prof, "TEST", n_k, cfg, 200.0)
assert pos.groupby("time").tile.nunique().max()==1 and (pos.tile=="18QUF").sum()==0, "tile dedupe failed"
assert (cs.ts_to_time([0])[0] == pd.Timestamp("2015-01-01", tz="UTC"))
print("positions", len(pos), "images", imgs.time.nunique())
err = pos.merge(pd.DataFrame({"time":times,"obs":obs}), on="time")
print("detection error (should be ~4 m noise):", round((err.chainage_m-err.obs).std(),2), "bias", round((err.chainage_m-err.obs).mean(),2))
assert abs((err.chainage_m-err.obs).mean()) < 2.5
assert pos.groupby(["time","transect_id"]).size().max() == 1

q = cs.qc_positions(pos, 10, cfg); print("qc flags", q.qc.value_counts().to_dict())

# ---------- site anomaly, slope, tide correction ----------
sa = cs.site_mean_anomaly(q[q.qc==""], n_transects=10)
sa = sa.merge(pd.DataFrame({"time":times,"eta":eta}), on="time")
t_y = cs.decimal_years(sa.time)
raw_fit = cs.harmonic_fit(t_y, sa.anom)
alias_fit = cs.harmonic_fit(t_y, -sa.eta/beta)
print(f"raw annual A1={raw_fit.A1:.2f} m, landward month {raw_fit.month_min1:.1f}; tide-alias annual amp={alias_fit.A1:.2f} m")
sl = cs.estimate_slope(t_y, sa.anom.values, sa.eta.values)
print("estimated slope", sl["slope"], "true", beta, "at_bound", sl["at_bound"])
assert abs(sl["slope"]-beta) < 0.03
corr = sa.anom + sa.eta/sl["slope"]
fit = cs.harmonic_fit(t_y, corr)
print(f"corrected A1={fit.A1:.2f} m (true 4), landward month {fit.month_min1:.2f} (true {month_min}), p={fit.p_annual:.2g}")
assert abs(fit.A1-4) < 0.8 and abs(fit.month_min1-month_min) < 0.7
bs = cs.block_bootstrap_harmonics(t_y, corr, n_boot=200)
print("A1 95% CI", np.quantile(bs.A1,[.025,.975]).round(2), "month CI", np.round(cs.circular_month_ci(bs.month_min1),2))
clim = cs.monthly_climatology(sa.time, corr); assert len(clim)==12
print("ALL TESTS PASSED")

# ---------- extra helpers ----------
rib = cs.seaward_ribbons(trans, cfg["transect_land_m"], 1000)
assert len(rib) == 2 and all(rib.geometry.is_valid)
aoi = cs.site_aoi(trans[trans.site_id == "JAM_0001"]); assert aoi.area > 0
lon_s, lat_s = cs.sea_point(trans[trans.site_id == "JAM_0001"])
d_s = math.hypot(*(np.array(tf.transform(lon_s, lat_s)) - [cx, cy]))
assert d_s > R, "sea point not seaward"
print("helpers OK")

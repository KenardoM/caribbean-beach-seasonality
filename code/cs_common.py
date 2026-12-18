"""
cs_common — shared code for the Caribbean beach-seasonality study
=================================================================

Research question: is the seasonal shoreline cycle of Caribbean beaches set by
the seasonal cycle of sea level (peak Aug–Oct) or by the wave climate
(North Atlantic winter swell, peak Dec–Mar)?

This module is imported by every notebook:
    01_sites            beach inventory, transects, site attributes
    02_shorelines       Earth Engine profile export + sub-pixel shoreline detection
    03_corrections_qc   tide correction (no Sa/Ssa), beach slope, QC, pilot go/no-go

Conventions (used everywhere)
-----------------------------
* Transects run LAND -> SEA. Chainage (m) is measured from the landward origin,
  so a LARGER chainage = shoreline further SEAWARD (wider beach).
* Times are UTC. Seasonal phases are reported as the calendar month of the MOST
  LANDWARD shoreline (narrowest beach), so they can be compared directly with
  the month of peak sea level or peak wave energy.
* Tide correction: x_msl = x_obs + eta_tide / tan(beta). Only the astronomical
  tide is removed; the Sa and Ssa constituents are EXCLUDED because the
  seasonal sea-level cycle is the signal under test.
"""

from __future__ import annotations

import json
import math
import os
import time
import datetime as _dt
from dataclasses import dataclass

import numpy as np
import pandas as pd

__version__ = "0.8.0"

# ============================================================================
# 1. PROJECT PATHS AND CONFIG
# ============================================================================

DEFAULT_ROOT = "/content/drive/MyDrive/CARIB_SEASONAL"
DEFAULT_EE_FOLDER = "CARIB_SEASONAL_EE"      # Earth Engine exports land in My Drive/<this>

DEFAULT_CONFIG = {
    "gee_project": "",
    "start_date": "2016-01-01",
    "end_date": "2026-11-01",
    # site building
    "min_beach_length_m": 500.0,
    "max_site_length_m": 3000.0,
    "transect_spacing_m": 100.0,
    "transect_land_m": 200.0,
    "transect_sea_m": 200.0,
    "profile_step_m": 10.0,
    "coast_match_tol_m": 40.0,
    "n_sites_target": 250,
    "min_sites_per_region": 4,
    "include_bahamas": False,
    # imagery
    "cs_threshold": 0.60,          # Cloud Score+ cs_cdf >= this is clear
    "min_clear_frac": 0.50,        # image kept if >= this fraction of the AOI is clear
    "tile_cloud_max": 90.0,        # loose pre-filter on tile metadata only
    # shoreline detection
    "otsu_bounds": [-0.5, 0.5],
    "min_valid_profile_frac": 0.7,
    "min_side_m": 20.0,            # profile must be valid this far either side of a crossing
    # QC
    "min_transect_frac": 0.5,
    "despike_max_dev_m": 30.0,
    "image_max_dev_m": 50.0,
    # tides
    "tide_model": "FES2022_extrapolated",
    "tide_exclude": ["sa", "ssa"],
}


def get_paths(root: str = DEFAULT_ROOT, ee_folder: str = DEFAULT_EE_FOLDER) -> dict:
    """All project folders (created if missing)."""
    drive_root = os.path.dirname(root.rstrip("/"))
    p = {
        "root": root,
        "code": os.path.join(root, "code"),
        "sites": os.path.join(root, "sites"),
        "osm_cache": os.path.join(root, "cache", "osm"),
        "ee_tasks": os.path.join(root, "cache", "ee_tasks"),
        "ee_exports": os.path.join(drive_root, ee_folder),
        "positions": os.path.join(root, "positions"),
        "corrected": os.path.join(root, "corrected"),
        "tides": os.path.join(root, "tides"),
        "tide_models": os.path.join(root, "tide_models"),
        "figures": os.path.join(root, "figures"),
        "tables": os.path.join(root, "tables"),
        "imagery": os.path.join(root, "cache", "imagery"),
    }
    for k, v in p.items():
        if k != "ee_exports":
            os.makedirs(v, exist_ok=True)
    return p


def save_gpkg(layers: dict, path: str) -> str:
    """Write GeoPackage layers to local disk first, then copy the finished file to Drive.
    (A GeoPackage is an SQLite database; writing it directly on the Drive mount can leave
    the file missing or half-written for other Colab sessions.)"""
    import shutil, tempfile
    tmp = os.path.join(tempfile.mkdtemp(), os.path.basename(path))
    for layer, gdf in layers.items():
        gdf.to_file(tmp, layer=layer, driver="GPKG")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    shutil.copy(tmp, path + ".part")
    os.replace(path + ".part", path)
    return path


def read_gpkg(path: str, layer: str):
    """Read a GeoPackage layer via a local copy (safe with the Drive mount)."""
    import shutil, tempfile, geopandas as gpd
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} not found. If notebook 01 finished in another Colab session, Drive may not have synced "
            "yet: run the last cell of 01 ('Finish: push files to Drive'), or wait a minute and re-run here.")
    tmp = os.path.join(tempfile.gettempdir(), "cs_" + os.path.basename(path))
    if not os.path.exists(tmp) or os.path.getmtime(tmp) < os.path.getmtime(path):
        shutil.copy(path, tmp)
    return gpd.read_file(tmp, layer=layer)


def load_config(root: str = DEFAULT_ROOT) -> dict:
    path = os.path.join(root, "config.json")
    cfg = dict(DEFAULT_CONFIG)
    if os.path.exists(path):
        with open(path) as fh:
            cfg.update(json.load(fh))
    return cfg


def save_config(cfg: dict, root: str = DEFAULT_ROOT) -> str:
    os.makedirs(root, exist_ok=True)
    path = os.path.join(root, "config.json")
    with open(path, "w") as fh:
        json.dump(cfg, fh, indent=2)
    return path


def utcnow() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


# ============================================================================
# 2. FIGURES AND TABLES FOR THE PAPER
# ============================================================================

MM = 1 / 25.4
FIG_SINGLE = 85 * MM     # single-column width (in)
FIG_DOUBLE = 175 * MM    # double-column width (in)

# Colour-blind-safe categorical palette (Okabe–Ito) + neutrals
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9",
           "#F0E442", "#000000", "#999999", "#7F3C8D", "#11A579", "#3969AC"]
C_SEA = "#0072B2"      # sea-level related
C_WAVE = "#D55E00"     # wave related
C_OBS = "#333333"


def set_style():
    """Journal-style matplotlib defaults (8 pt text, thin lines, no top/right spines)."""
    import matplotlib as mpl
    mpl.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
        "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
        "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "lines.linewidth": 1.0,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titleweight": "bold", "axes.titlelocation": "left",
        "legend.frameon": False, "figure.dpi": 110, "savefig.dpi": 300,
        "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


def panel_label(ax, letter, x=-0.02, y=1.02):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, fontsize=9, fontweight="bold",
            ha="right", va="bottom")


def _log_upsert(path, row, key):
    df = pd.read_csv(path) if os.path.exists(path) else pd.DataFrame()
    if not df.empty and key in df.columns:
        df = df[df[key] != row[key]]
    df = pd.concat([df, pd.DataFrame([row])], ignore_index=True)
    df.sort_values(key).to_csv(path, index=False)


def save_figure(fig, fig_id: str, caption: str, paths: dict, notebook: str,
                formats=("png", "pdf"), dpi: int = 300) -> list:
    """Save a figure as PNG (300 dpi) + PDF (vector) in figures/, and record its
    caption in figures/figure_log.csv so captions are ready when writing."""
    out = []
    for ext in formats:
        f = os.path.join(paths["figures"], f"{fig_id}.{ext}")
        fig.savefig(f, dpi=dpi)
        out.append(f)
    _log_upsert(os.path.join(paths["figures"], "figure_log.csv"),
                {"fig_id": fig_id, "notebook": notebook, "files": ";".join(os.path.basename(x) for x in out),
                 "caption": caption, "saved_utc": utcnow()}, "fig_id")
    return out


def save_table(df: pd.DataFrame, table_id: str, caption: str, paths: dict, notebook: str,
               float_format: str = "%.3f") -> str:
    f = os.path.join(paths["tables"], f"{table_id}.csv")
    df.to_csv(f, index=False, float_format=float_format)
    _log_upsert(os.path.join(paths["tables"], "table_log.csv"),
                {"table_id": table_id, "notebook": notebook, "file": os.path.basename(f),
                 "caption": caption, "rows": len(df), "saved_utc": utcnow()}, "table_id")
    return f


# ============================================================================
# 3. STUDY REGION
# ============================================================================
# Named boxes [west, south, east, north] chosen to cover Caribbean-facing coasts
# (including the Atlantic-facing north coasts of the Antilles) while excluding the
# Pacific coasts of Central America and the Gulf of Mexico. Only beaches that sit
# on OSM natural=coastline are kept, so lakes and lagoons inside a box drop out.
# Edit freely; the code is the record of what was included.

REGIONS = {
    "JAM": ("Jamaica", (-78.50, 17.60, -76.10, 18.60)),
    "CYM": ("Cayman Islands", (-81.50, 19.20, -79.70, 19.80)),
    "CUB": ("Cuba", (-85.10, 19.70, -74.00, 23.40)),
    "HIS": ("Hispaniola", (-74.60, 17.40, -68.20, 20.10)),
    "PRV": ("Puerto Rico & Virgin Is.", (-67.40, 17.60, -64.20, 18.80)),
    "LAN": ("Lesser Antilles (north)", (-63.50, 15.80, -60.80, 18.70)),
    "LAS": ("Lesser Antilles (south)", (-62.00, 11.90, -59.30, 15.80)),
    "TTO": ("Trinidad & Tobago", (-62.00, 10.00, -60.40, 11.40)),
    "ABC": ("ABC & Venezuelan islands", (-70.30, 10.90, -63.80, 12.70)),
    "VEN": ("Venezuela coast", (-72.00, 10.00, -62.00, 10.90)),
    "COL": ("Colombia (Caribbean)", (-77.00, 8.50, -71.00, 12.50)),
    "PAN": ("Panama (Caribbean)", (-82.90, 9.05, -77.00, 9.75)),
    "CRN": ("Costa Rica & Nicaragua (Caribbean)", (-84.20, 9.50, -82.50, 15.10)),
    "SAP": ("San Andrés & Providencia", (-81.90, 12.40, -81.30, 13.50)),
    "HON": ("Honduras (Caribbean)", (-88.30, 15.00, -83.10, 16.60)),
    "BLZ": ("Belize", (-89.30, 15.80, -87.40, 18.50)),
    "MEX": ("Mexico (Quintana Roo)", (-88.00, 18.00, -86.60, 21.65)),
    "BAH": ("Bahamas, Turks & Caicos", (-79.50, 20.80, -71.00, 27.30)),
}

# Region labels that are not search boxes of their own (sites moved here by site_corrections).
EXTRA_REGION_NAMES = {"GTM": "Guatemala (Caribbean)"}


def region_name(code):
    return REGIONS[code][0] if code in REGIONS else EXTRA_REGION_NAMES.get(code, code)


# Some search boxes overlap a neighbouring country, so a few beaches were labelled with the wrong region and
# 7 were found twice (once from each box). These rules were written after checking all 250 study sites on the
# map (v0.5.0). Each rule: (from_region, test on lat/lon, to_region, reason).
REGION_RULES = [
    ("BAH", lambda la, lo: (lo < -74.5) & (la < 23.3), "CUB", "Cuban north-coast cays inside the Bahamas box"),
    ("PAN", lambda la, lo: lo < -82.565, "CRN", "Costa Rica, west of the Sixaola river"),
    ("BLZ", lambda la, lo: (la < 16.0) & (lo > -88.25), "HON", "Honduras (Omoa-Tela) inside the Belize box"),
    ("BLZ", lambda la, lo: (la < 16.0) & (lo <= -88.25), "GTM", "Guatemala (Punta de Manabique) inside the Belize box"),
    ("ABC", lambda la, lo: ((lo < -69.6) & (la < 12.35)) | ((la < 11.7) & (lo < -68.0)), "VEN",
     "Venezuelan mainland (Paraguana, Falcon) inside the islands box"),
    ("VEN", lambda la, lo: (lo > -64.1) & ((la > 10.85) | ((la > 10.72) & (lo < -63.85))), "ABC",
     "Margarita and Coche islands inside the Venezuela-coast box"),
]


def site_corrections(sites, dup_dist_m=300.0, among=None):
    """Corrected region labels and duplicate flags for the study sites.
    Adds: region_orig, region (corrected), region_name, region_fix (reason or ''), duplicate_of (site_id or '').
    Duplicates: sites whose centres lie within dup_dist_m of each other, searched only among the study sites
    (`among`, a boolean mask; default: the `selected` column) so that a study site is never dropped in favour of
    an unselected candidate. The copy whose original region code matches its corrected region is kept (decided
    from location only, never from results); ties keep the lower site_id."""
    s = sites.copy()
    if "region_orig" not in s:
        s["region_orig"] = s["region"]
    s["region"] = s["region_orig"]
    s["region_fix"] = ""
    la, lo = s["lat"].to_numpy(float), s["lon"].to_numpy(float)
    for frm, test, to, why in REGION_RULES:
        m = (s["region_orig"].to_numpy() == frm) & np.asarray(test(la, lo))
        s.loc[m, "region"] = to
        s.loc[m, "region_fix"] = why
    s["region_name"] = s["region"].map(region_name)
    s["duplicate_of"] = ""
    lat_r, lon_r = np.radians(la), np.radians(lo)
    ids = s["site_id"].to_numpy()
    keep_pref = (s["region_orig"] == s["region"]).to_numpy()
    if among is None:
        among = s["selected"].astype(bool).to_numpy() if "selected" in s else np.ones(len(s), bool)
    among = np.asarray(among, bool)
    for i in np.where(among)[0]:
        d = 6371e3 * 2 * np.arcsin(np.sqrt(np.sin((lat_r - lat_r[i]) / 2) ** 2 + np.cos(lat_r[i]) * np.cos(lat_r)
                                           * np.sin((lon_r - lon_r[i]) / 2) ** 2))
        for j in np.where((d < dup_dist_m) & (np.arange(len(s)) > i) & among)[0]:
            a, b = i, j
            if keep_pref[b] and not keep_pref[a]:
                a, b = b, a
            elif keep_pref[a] == keep_pref[b] and ids[b] < ids[a]:
                a, b = b, a
            if s.iat[b, s.columns.get_loc("duplicate_of")] == "":
                s.iat[b, s.columns.get_loc("duplicate_of")] = ids[a]
    return s


def correction_summary(s):
    """Lines describing what site_corrections changed."""
    out = []
    moved = s[s.region_fix != ""]
    for (frm, to), g in moved.groupby(["region_orig", "region"]):
        out.append(f"  {len(g):2d} site(s) {frm} -> {to}: {g.region_fix.iloc[0]}")
    dup = s[s.duplicate_of != ""]
    for r in dup.itertuples():
        out.append(f"  {r.site_id} is the same beach as {r.duplicate_of}: dropped")
    return out


OPTIONAL_REGIONS = {"BAH"}
CARIB_BBOX = (-90.0, 8.0, -59.0, 28.0)


def active_regions(cfg: dict) -> dict:
    return {k: v for k, v in REGIONS.items()
            if k not in OPTIONAL_REGIONS or (k == "BAH" and cfg.get("include_bahamas"))}


def tile_bbox(bbox, size_deg=2.0):
    """Split a bbox into tiles of at most size_deg (Overpass is happier with small queries)."""
    w, s, e, n = bbox
    nx, ny = max(1, math.ceil((e - w) / size_deg)), max(1, math.ceil((n - s) / size_deg))
    dx, dy = (e - w) / nx, (n - s) / ny
    return [(w + i * dx, s + j * dy, w + (i + 1) * dx, s + (j + 1) * dy) for i in range(nx) for j in range(ny)]


# ============================================================================
# 4. OPENSTREETMAP (Overpass API)
# ============================================================================

OVERPASS_URLS = [
    "https://overpass-api.de/api/interpreter",
    "https://overpass.kumi.systems/api/interpreter",
    "https://overpass.private.coffee/api/interpreter",
]


def q_beaches(b):
    w, s, e, n = b
    return (f'[out:json][timeout:300];(way["natural"="beach"]({s},{w},{n},{e});'
            f'relation["natural"="beach"]({s},{w},{n},{e}););out geom;')


def q_coastline(b):
    w, s, e, n = b
    return f'[out:json][timeout:300];way["natural"="coastline"]({s},{w},{n},{e});out geom;'


def overpass(query: str, cache_file: str, retries: int = 4, pause: float = 5.0) -> dict:
    """Run an Overpass query, caching the raw JSON on Drive (re-runs are free)."""
    import requests
    if os.path.exists(cache_file) and os.path.getsize(cache_file) > 0:
        with open(cache_file) as fh:
            return json.load(fh)
    last = None
    for attempt in range(retries):
        url = OVERPASS_URLS[attempt % len(OVERPASS_URLS)]
        try:
            r = requests.post(url, data={"data": query}, timeout=360,
                              headers={"User-Agent": "carib-seasonality-research/0.1"})
            if r.status_code == 200:
                js = r.json()
                if "remark" in js and "runtime error" in str(js.get("remark", "")).lower():
                    raise RuntimeError(js["remark"])
                os.makedirs(os.path.dirname(cache_file), exist_ok=True)
                with open(cache_file, "w") as fh:
                    json.dump(js, fh)
                return js
            last = RuntimeError(f"HTTP {r.status_code} from {url}")
        except Exception as err:      # network / timeout / JSON
            last = err
        time.sleep(pause * (attempt + 1))
    raise RuntimeError(f"Overpass failed after {retries} attempts: {last}")


def _way_coords(el):
    return [(p["lon"], p["lat"]) for p in el.get("geometry", []) if p]


def osm_beaches_to_gdf(js: dict):
    """Overpass JSON -> GeoDataFrame of beach polygons (WGS84)."""
    import geopandas as gpd
    from shapely.geometry import Polygon, LineString
    from shapely.ops import polygonize, unary_union
    rows = []
    for el in js.get("elements", []):
        tags = el.get("tags", {}) or {}
        geom = None
        try:
            if el["type"] == "way":
                c = _way_coords(el)
                if len(c) >= 4 and c[0] == c[-1]:
                    geom = Polygon(c)
            elif el["type"] == "relation":
                outer, inner = [], []
                for m in el.get("members", []):
                    if m.get("type") != "way" or not m.get("geometry"):
                        continue
                    c = [(p["lon"], p["lat"]) for p in m["geometry"] if p]
                    if len(c) >= 2:
                        (inner if m.get("role") == "inner" else outer).append(LineString(c))
                polys = list(polygonize(unary_union(outer))) if outer else []
                if polys:
                    geom = unary_union(polys)
                    holes = list(polygonize(unary_union(inner))) if inner else []
                    if holes:
                        geom = geom.difference(unary_union(holes))
        except Exception:
            geom = None
        if geom is None or geom.is_empty:
            continue
        if not geom.is_valid:
            geom = geom.buffer(0)
        rows.append({"osm_type": el["type"], "osm_id": int(el["id"]), "name": tags.get("name", ""),
                     "surface": tags.get("surface", ""), "geometry": geom})
    gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs="EPSG:4326") if rows else \
        gpd.GeoDataFrame(columns=["osm_type", "osm_id", "name", "surface", "geometry"], geometry="geometry",
                         crs="EPSG:4326")
    return gdf.drop_duplicates(["osm_type", "osm_id"]).reset_index(drop=True)


def osm_coastline_to_gdf(js: dict):
    """Overpass JSON -> GeoDataFrame of coastline ways. OSM convention: land on the LEFT."""
    import geopandas as gpd
    from shapely.geometry import LineString
    rows = []
    for el in js.get("elements", []):
        if el.get("type") != "way":
            continue
        c = _way_coords(el)
        if len(c) >= 2:
            rows.append({"osm_id": int(el["id"]), "geometry": LineString(c)})
    gdf = gpd.GeoDataFrame(rows, geometry="geometry", crs="EPSG:4326") if rows else \
        gpd.GeoDataFrame(columns=["osm_id", "geometry"], geometry="geometry", crs="EPSG:4326")
    return gdf.drop_duplicates("osm_id").reset_index(drop=True)


NON_SAND = {"pebbles", "pebblestone", "shingle", "gravel", "stone", "stones", "rock", "rocks", "boulders",
            "cobblestone", "concrete", "paved", "asphalt", "mud", "shells"}


def is_sandy(surface: str) -> bool:
    return str(surface or "").strip().lower() not in NON_SAND


# ============================================================================
# 5. GEOMETRY: REFERENCE LINES AND TRANSECTS
# ============================================================================

def utm_epsg(lon: float, lat: float) -> int:
    zone = int((lon + 180) // 6) + 1
    return (32600 if lat >= 0 else 32700) + zone


def _resample_line(line, step):
    n = max(2, int(math.ceil(line.length / step)) + 1)
    d = np.linspace(0, line.length, n)
    return np.array([line.interpolate(x).coords[0] for x in d])


def smooth_line(line, step=10.0, window_m=90.0):
    """Resample to `step` m and smooth with a moving average (endpoints kept)."""
    from shapely.geometry import LineString
    pts = _resample_line(line, step)
    w = max(1, int(round(window_m / step)))
    if w < 3 or len(pts) < w + 2:
        return LineString(pts)
    k = np.ones(w) / w
    pad = w // 2
    xs = np.convolve(np.pad(pts[:, 0], pad, mode="edge"), k, mode="valid")[:len(pts)]
    ys = np.convolve(np.pad(pts[:, 1], pad, mode="edge"), k, mode="valid")[:len(pts)]
    xs[0], ys[0], xs[-1], ys[-1] = pts[0, 0], pts[0, 1], pts[-1, 0], pts[-1, 1]
    return LineString(np.column_stack([xs, ys]))


def central_substring(line, max_len):
    from shapely.ops import substring
    if line.length <= max_len:
        return line
    s = (line.length - max_len) / 2.0
    return substring(line, s, s + max_len)


def azimuth_deg(dx, dy):
    """Compass azimuth (deg clockwise from north) of a vector."""
    return (math.degrees(math.atan2(dx, dy)) + 360.0) % 360.0


def facing_octant(az):
    names = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
    return names[int(((az % 360) + 22.5) // 45) % 8]


def make_transects(refline, spacing, land_m, sea_m, tangent_half=25.0):
    """Shore-normal transects along a (projected) reference line.

    The reference line must keep the OSM coastline direction (land on the LEFT),
    so the seaward normal is the RIGHT-hand normal (dy, -dx).
    Returns a list of dicts: transect_id, x0,y0 (land), x1,y1 (sea), xr,yr (on refline), az.
    """
    L = refline.length
    if L < spacing:
        positions = [L / 2.0]
    else:
        n = int(L // spacing)
        offset = (L - (n - 1) * spacing) / 2.0 if n > 0 else L / 2.0
        positions = [offset + i * spacing for i in range(max(n, 1))]
    out = []
    for i, d in enumerate(positions):
        a = refline.interpolate(max(0.0, d - tangent_half)).coords[0]
        b = refline.interpolate(min(L, d + tangent_half)).coords[0]
        p = refline.interpolate(d).coords[0]
        tx, ty = b[0] - a[0], b[1] - a[1]
        norm = math.hypot(tx, ty) or 1.0
        tx, ty = tx / norm, ty / norm
        nx, ny = ty, -tx                       # right-hand normal -> sea
        out.append({"transect_id": i, "chainage_along_m": float(d),
                    "x0": p[0] - nx * land_m, "y0": p[1] - ny * land_m,
                    "x1": p[0] + nx * sea_m, "y1": p[1] + ny * sea_m,
                    "xr": p[0], "yr": p[1], "az": azimuth_deg(nx, ny)})
    return out


def circular_mean_deg(angles):
    a = np.radians(np.asarray(angles, float))
    return (math.degrees(math.atan2(np.mean(np.sin(a)), np.mean(np.cos(a)))) + 360) % 360


def coast_segment_for_beach(beach_poly_m, coast_union_m, tol_m):
    """Longest coastline piece within tol_m of a (projected) beach polygon, direction kept."""
    import shapely
    from shapely.geometry import LineString, MultiLineString
    seg = coast_union_m.intersection(beach_poly_m.buffer(tol_m))
    if seg.is_empty:
        return None
    lines = []
    if seg.geom_type == "LineString":
        lines = [seg]
    elif seg.geom_type in ("MultiLineString", "GeometryCollection"):
        lines = [g for g in getattr(seg, "geoms", []) if g.geom_type == "LineString"]
    if not lines:
        return None
    merged = shapely.line_merge(MultiLineString(lines), directed=True)
    parts = [merged] if merged.geom_type == "LineString" else list(getattr(merged, "geoms", []))
    parts = [p for p in parts if p.geom_type == "LineString"]
    return max(parts, key=lambda g: g.length) if parts else None


def build_region_sites(region_code, beaches, coast, cfg, progress=None):
    """Turn OSM beaches + coastline for one region into candidate sites.

    Returns (sites_gdf, reflines_gdf, transects_gdf), all EPSG:4326.
    """
    import geopandas as gpd
    from shapely.geometry import LineString, Point
    from shapely.ops import unary_union

    empty = (gpd.GeoDataFrame(geometry=[], crs="EPSG:4326"),) * 3
    if beaches.empty or coast.empty:
        return empty
    name, bbox = REGIONS[region_code]
    cx, cy = (bbox[0] + bbox[2]) / 2, (bbox[1] + bbox[3]) / 2
    reg_epsg = utm_epsg(cx, cy)
    b = beaches[beaches["surface"].map(is_sandy)].to_crs(reg_epsg)
    c = coast.to_crs(reg_epsg)
    # keep beaches whose centroid is inside the region box (avoid duplicates across regions)
    cent = b.geometry.centroid.to_crs("EPSG:4326")
    inside = (cent.x >= bbox[0]) & (cent.x <= bbox[2]) & (cent.y >= bbox[1]) & (cent.y <= bbox[3])
    b = b[inside.values]
    sindex = c.sindex
    tol = float(cfg["coast_match_tol_m"])
    sites, refl, trans = [], [], []
    for n_done, (idx, row) in enumerate(b.iterrows()):
        if progress and n_done % 200 == 0:
            progress(n_done, len(b))
        poly = row.geometry
        cand = list(sindex.query(poly.buffer(tol), predicate="intersects"))
        if not cand:
            continue
        coast_u = unary_union(list(c.geometry.iloc[cand]))
        seg = coast_segment_for_beach(poly, coast_u, tol)
        if seg is None or seg.length < float(cfg["min_beach_length_m"]):
            continue
        seg = central_substring(seg, float(cfg["max_site_length_m"]))
        # re-project the segment to the site's own UTM zone for exact distances
        mid = gpd.GeoSeries([seg.interpolate(0.5, normalized=True)], crs=reg_epsg).to_crs("EPSG:4326").iloc[0]
        epsg = utm_epsg(mid.x, mid.y)
        seg_site = gpd.GeoSeries([seg], crs=reg_epsg).to_crs(epsg).iloc[0]
        ref = smooth_line(seg_site, step=10.0, window_m=90.0)
        tr = make_transects(ref, cfg["transect_spacing_m"], cfg["transect_land_m"], cfg["transect_sea_m"])
        if len(tr) < 3:
            continue
        sites.append({"region": region_code, "region_name": name, "osm_type": row.osm_type,
                      "osm_id": row.osm_id, "name": row["name"], "surface": row.surface,
                      "length_m": round(ref.length, 1), "n_transects": len(tr),
                      "normal_az": round(circular_mean_deg([t["az"] for t in tr]), 1),
                      "lon": mid.x, "lat": mid.y, "epsg": epsg, "_ref": ref, "_tr": tr})
    if not sites:
        return empty
    # remove duplicates: overlapping reference lines (keep the longer)
    sites.sort(key=lambda s: -s["length_m"])
    kept = []
    for s in sites:
        g = gpd.GeoSeries([s["_ref"]], crs=s["epsg"]).to_crs(reg_epsg).iloc[0]
        if any(g.buffer(30).intersection(k_g).length > 0.5 * min(g.length, k_g.length) for _, k_g in kept):
            continue
        kept.append((s, g))
    out_sites, out_ref, out_tr = [], [], []
    for i, (s, _) in enumerate(sorted(kept, key=lambda t: (-t[0]["lat"], t[0]["lon"]))):
        sid = f"{region_code}_{i + 1:04d}"
        s["site_id"] = sid
        s["facing"] = facing_octant(s["normal_az"])
        ref_wgs = gpd.GeoSeries([s["_ref"]], crs=s["epsg"]).to_crs("EPSG:4326").iloc[0]
        out_ref.append({"site_id": sid, "geometry": ref_wgs})
        for t in s["_tr"]:
            ln = gpd.GeoSeries([LineString([(t["x0"], t["y0"]), (t["x1"], t["y1"])])], crs=s["epsg"]) \
                .to_crs("EPSG:4326").iloc[0]
            out_tr.append({"site_id": sid, "transect_id": t["transect_id"], "az": round(t["az"], 1),
                           "epsg": s["epsg"], "x0": t["x0"], "y0": t["y0"], "x1": t["x1"], "y1": t["y1"],
                           "geometry": ln})
        out_sites.append({k: v for k, v in s.items() if not k.startswith("_")})
    sites_gdf = gpd.GeoDataFrame(out_sites, geometry=[Point(s["lon"], s["lat"]) for s in out_sites],
                                 crs="EPSG:4326")
    return (sites_gdf, gpd.GeoDataFrame(out_ref, geometry="geometry", crs="EPSG:4326"),
            gpd.GeoDataFrame(out_tr, geometry="geometry", crs="EPSG:4326"))


def select_sites(sites, n_target, min_per_region=4, seed=42):
    """Stratified selection: quota per region ∝ sqrt(candidates) (min `min_per_region`),
    filled round-robin across facing octants, longest beaches first."""
    rng = np.random.default_rng(seed)
    counts = sites.groupby("region").size()
    w = np.sqrt(counts)
    quota = np.maximum(np.minimum(counts, min_per_region), np.floor(w / w.sum() * n_target)).astype(int)
    while quota.sum() < min(n_target, len(sites)):
        room = counts - quota
        if (room <= 0).all():
            break
        quota[(room / counts).idxmax()] += 1
    chosen = []
    for reg, q in quota.items():
        s = sites[sites["region"] == reg].sort_values("length_m", ascending=False)
        groups = {f: list(g["site_id"]) for f, g in s.groupby("facing")}
        order = list(groups)
        rng.shuffle(order)
        picked = []
        while len(picked) < q and any(groups.values()):
            for f in order:
                if groups[f] and len(picked) < q:
                    picked.append(groups[f].pop(0))
        chosen += picked
    return set(chosen)


def suggest_pilot(sites, region="JAM"):
    """Three contrasting pilot beaches: longest N-facing, S-facing and W-facing."""
    s = sites[sites["region"] == region].sort_values("length_m", ascending=False)
    picks = []
    for group in (("N", "NE", "NW"), ("S", "SE", "SW"), ("W",), ("E",)):
        g = s[s["facing"].isin(group) & ~s["site_id"].isin(picks)]
        if len(g):
            picks.append(g.iloc[0]["site_id"])
        if len(picks) == 3:
            break
    return picks


def transect_points(transects, step=10.0):
    """Sample points along every transect (land -> sea) for Earth Engine.
    Returns DataFrame site_id, transect_id, k, chainage_m, lon, lat."""
    from pyproj import Transformer
    rows = []
    for epsg, g in transects.groupby("epsg"):
        tf = Transformer.from_crs(int(epsg), 4326, always_xy=True)
        for r in g.itertuples():
            L = math.hypot(r.x1 - r.x0, r.y1 - r.y0)
            n = int(round(L / step))
            ks = np.arange(n + 1)
            xs = r.x0 + (r.x1 - r.x0) * ks / n
            ys = r.y0 + (r.y1 - r.y0) * ks / n
            lon, lat = tf.transform(xs, ys)
            for k, lo, la in zip(ks, lon, lat):
                rows.append((r.site_id, int(r.transect_id), int(k), float(k * step), float(lo), float(la)))
    return pd.DataFrame(rows, columns=["site_id", "transect_id", "k", "chainage_m", "lon", "lat"])


# ============================================================================
# 6. EARTH ENGINE (imported lazily; requires ee.Initialize first)
# ============================================================================

S2_COLLECTION = "COPERNICUS/S2_HARMONIZED"                       # TOA, full archive from 2015
CSP_COLLECTION = "GOOGLE/CLOUD_SCORE_PLUS/V1/S2_HARMONIZED"      # Cloud Score+
ACA_IMAGE = "ACA/reef_habitat/v2_0"                              # Allen Coral Atlas
ACA_REEF_CREST = 15
TS_EPOCH = 1420070400          # 2015-01-01T00:00:00Z; exports store seconds since this (fits int32)


def ee_init(project: str):
    import ee
    try:
        ee.Initialize(project=project)
    except Exception:
        ee.Authenticate()
        ee.Initialize(project=project)
    return ee


def ee_s2_collection(ee, aoi, start, end, cfg):
    """Sentinel-2 TOA linked to Cloud Score+, with AOI clear fraction and coverage."""
    cs_thr = float(cfg["cs_threshold"])
    col = (ee.ImageCollection(S2_COLLECTION).filterBounds(aoi).filterDate(start, end)
           .filter(ee.Filter.lte("CLOUDY_PIXEL_PERCENTAGE", float(cfg["tile_cloud_max"]))))
    col = col.linkCollection(ee.ImageCollection(CSP_COLLECTION), ["cs_cdf"])

    def add_stats(img):
        valid = img.select("B3").mask().gt(0)
        clear = img.select("cs_cdf").gte(cs_thr).And(valid)
        st = ee.Image.cat(valid.rename("cov"), clear.rename("clr")).unmask(0).reduceRegion(
            reducer=ee.Reducer.mean(), geometry=aoi, scale=20, maxPixels=1e8, bestEffort=True)
        cov = ee.Number(st.get("cov"))
        clr = ee.Number(st.get("clr"))
        return img.set({"coverage": cov, "clear_frac": clr.divide(cov.max(1e-6)),
                        "tile": img.get("MGRS_TILE")})
    return (col.map(add_stats)
            .filter(ee.Filter.gte("coverage", 0.5))
            .filter(ee.Filter.gte("clear_frac", float(cfg["min_clear_frac"]))))


def ee_points_fc(ee, pts_df):
    feats = [ee.Feature(ee.Geometry.Point([float(r.lon), float(r.lat)]), {"t": int(r.transect_id), "k": int(r.k)})
             for r in pts_df.itertuples()]
    return ee.FeatureCollection(feats)


def ee_sample_profiles(ee, col, pts_fc):
    """For each image: MNDWI (bilinear, sampled on a 2 m grid so values are interpolated
    between 10/20 m pixel centres) and Cloud Score+ at every profile point.
    Values stored as integers (mndwi*1e4, cs*100) to keep exports small."""
    def sample(img):
        proj = img.select("B3").projection()
        mndwi = (img.select(["B3", "B11"]).resample("bilinear")
                 .normalizedDifference(["B3", "B11"]).multiply(10000).round().toInt16().rename("mndwi"))
        cs = img.select("cs_cdf").multiply(100).round().toInt16().rename("cs")
        fc = mndwi.addBands(cs).reduceRegions(collection=pts_fc, reducer=ee.Reducer.first(),
                                              crs=proj.crs(), scale=2)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        tile = img.get("MGRS_TILE")
        return fc.map(lambda f: f.set({"ts": ts, "tile": tile}))
    return col.map(sample).flatten().filter(ee.Filter.notNull(["mndwi"]))


def ee_image_meta(ee, col):
    def meta(img):
        return ee.Feature(None, {
            "ts": ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt(),
            "date": ee.Date(img.get("system:time_start")).format("YYYY-MM-dd'T'HH:mm:ss'Z'"),
            "tile": img.get("MGRS_TILE"),
            "spacecraft": img.get("SPACECRAFT_NAME"), "clear_frac": img.get("clear_frac"),
            "coverage": img.get("coverage"), "cloud_tile": img.get("CLOUDY_PIXEL_PERCENTAGE"),
            "sun_zenith": img.get("MEAN_SOLAR_ZENITH_ANGLE"), "index": img.get("system:index")})
    return ee.FeatureCollection(col.map(meta))


PROFILE_COLUMNS = ["ts", "tile", "t", "k", "mndwi", "cs"]
META_COLUMNS = ["ts", "date", "tile", "spacecraft", "clear_frac", "coverage", "cloud_tile", "sun_zenith", "index"]


def ts_to_time(ts):
    """Export timestamps (integer seconds since 2015-01-01 UTC) -> pandas UTC datetimes."""
    return pd.to_datetime(np.asarray(ts, "int64") + TS_EPOCH, unit="s", utc=True)


# ============================================================================
# 7. SHORELINE DETECTION FROM PROFILES
# ============================================================================

def otsu_threshold(values, nbins=256):
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if v.size < 20:
        return np.nan
    hist, edges = np.histogram(v, bins=nbins)
    mids = (edges[:-1] + edges[1:]) / 2
    w0 = np.cumsum(hist)
    w1 = w0[-1] - w0
    m0 = np.cumsum(hist * mids)
    mu0 = np.divide(m0, w0, out=np.zeros_like(m0, dtype=float), where=w0 > 0)
    mu1 = np.divide(m0[-1] - m0, w1, out=np.zeros_like(m0, dtype=float), where=w1 > 0)
    between = w0 * w1 * (mu0 - mu1) ** 2
    return float(mids[int(np.argmax(between[:-1]))])


def upward_crossings(vals, step, thr, min_side_m):
    """Sub-pixel chainages where the profile goes from below thr (land) to above thr (water),
    seaward, with valid samples at least min_side_m on both sides and the right ordering
    (landward mean < thr < seaward mean)."""
    v = np.asarray(vals, float)
    n = len(v)
    side = max(1, int(round(min_side_m / step)))
    out = []
    for i in range(n - 1):
        a, b = v[i], v[i + 1]
        if not (np.isfinite(a) and np.isfinite(b)) or not (a < thr <= b):
            continue
        lo, hi = v[max(0, i - side + 1):i + 1], v[i + 1:i + 1 + side]
        if len(lo) < side or len(hi) < side or not (np.isfinite(lo).all() and np.isfinite(hi).all()):
            continue
        if not (lo.mean() < thr < hi.mean()):
            continue
        out.append((i + (thr - a) / (b - a)) * step)
    return out


def read_profiles(csv_path):
    df = pd.read_csv(csv_path)
    df = df[[c for c in PROFILE_COLUMNS if c in df.columns]].dropna(subset=["mndwi"])
    df["mndwi"] = df["mndwi"].astype(float) / 1e4
    df["cs"] = df["cs"].astype(float) / 100.0
    df["time"] = ts_to_time(df["ts"])
    df["t"] = df["t"].astype(int)
    df["k"] = df["k"].astype(int)
    return df


def extract_positions(prof: pd.DataFrame, site_id: str, n_k: int, cfg: dict, ref_chainage: float,
                      fixed_threshold: float | None = None, index_col: str = "mndwi",
                      thr_mask_col: str | None = None, min_class_n: int = 10, midpoint: bool = False):
    """Profiles of one site -> one shoreline chainage per (image, transect).

    Per image, a threshold on `index_col` is found and the shoreline is the seaward upward crossing on each
    transect; if several, the one nearest that transect's robust reference position (median of unambiguous
    detections, else the OSM coastline position) is used.

    Threshold options:
      * default: Otsu on all clear samples of the image (all land covers + water);
      * thr_mask_col: Otsu only on samples where this boolean column is True, e.g. samples classified as sand
        or water (CoastSat-style). Needs >= min_class_n sand AND water samples (column 'cls');
      * fixed_threshold: one value for every image;
      * midpoint=True: threshold half-way between the image's median 'sand' and median 'water' values of
        index_col (needs column 'cls'). Used with a single band (e.g. index_col='nB8', minus NIR reflectance):
        reflectance mixes linearly inside a pixel, so the half-way value marks the 50 % sand/water mix whatever
        the season does to sand or water brightness. Ratio indices (MNDWI, NDWI) do not have this property.
    """
    step = float(cfg["profile_step_m"])
    cs_thr = float(cfg["cs_threshold"])
    lo_b, hi_b = cfg["otsu_bounds"]
    min_frac = float(cfg["min_valid_profile_frac"])
    min_side = float(cfg["min_side_m"])
    records, img_rows = [], []
    prof = prof.copy()
    prof.loc[prof["cs"] < cs_thr, index_col] = np.nan
    for (tm, tile), g in prof.groupby(["time", "tile"], sort=True):
        if fixed_threshold is not None:
            thr, thr_ok = float(fixed_threshold), bool(np.isfinite(g[index_col]).sum() >= 20)
        elif midpoint:
            v = g[index_col]
            vs, vw = v[(g["cls"] == "sand") & np.isfinite(v)], v[(g["cls"] == "water") & np.isfinite(v)]
            thr = 0.5 * (vs.median() + vw.median()) if min(len(vs), len(vw)) >= min_class_n else np.nan
            thr_ok = bool(np.isfinite(thr))
        elif thr_mask_col is not None:
            mk = g[thr_mask_col].astype(bool) & np.isfinite(g[index_col])
            n_s = int((mk & (g["cls"] == "sand")).sum())
            n_w = int((mk & (g["cls"] == "water")).sum())
            thr = otsu_threshold(g.loc[mk, index_col].values) if min(n_s, n_w) >= min_class_n else np.nan
            thr_ok = np.isfinite(thr) and lo_b <= thr <= hi_b
        else:
            thr = otsu_threshold(g[index_col].values)
            thr_ok = np.isfinite(thr) and lo_b <= thr <= hi_b
        n_tr = 0
        if thr_ok:
            for t, gt in g.groupby("t"):
                arr = np.full(n_k, np.nan)
                kk = gt["k"].values
                ok = (kk >= 0) & (kk < n_k)
                arr[kk[ok]] = gt[index_col].values[ok]
                if np.isfinite(arr).mean() < min_frac:
                    continue
                cands = upward_crossings(arr, step, thr, min_side)
                if cands:
                    n_tr += 1
                    records.append((tm, tile, int(t), cands, thr))
        img_rows.append({"time": tm, "tile": tile, "threshold": thr, "threshold_ok": thr_ok,
                         "n_transects_detected": n_tr})
    if not records:
        return pd.DataFrame(), pd.DataFrame(img_rows)
    single = {}
    for tm, tile, t, cands, thr in records:
        if len(cands) == 1:
            single.setdefault(t, []).append(cands[0])
    ref = {t: float(np.median(v)) for t, v in single.items() if len(v) >= 5}
    rows = []
    for tm, tile, t, cands, thr in records:
        r = ref.get(t, ref_chainage)
        best = min(cands, key=lambda c: abs(c - r))
        rows.append({"site_id": site_id, "time": tm, "tile": tile, "transect_id": t,
                     "chainage_m": round(best, 2), "n_candidates": len(cands), "threshold": round(thr, 4)})
    pos = pd.DataFrame(rows)
    imgs = pd.DataFrame(img_rows)
    # one acquisition can appear as several MGRS tiles a few seconds apart: group images
    # less than 10 minutes apart and keep the tile with the most detections
    imgs = imgs.sort_values("time").reset_index(drop=True)
    gap = imgs["time"].diff() > pd.Timedelta(minutes=10)
    imgs["acq"] = gap.cumsum()
    best = (imgs.sort_values("n_transects_detected", ascending=False)
            .drop_duplicates("acq")[["time", "tile"]])
    pos = pos.merge(best, on=["time", "tile"], how="inner")
    imgs["kept_tile"] = imgs.set_index(["time", "tile"]).index.isin(best.set_index(["time", "tile"]).index)
    return pos.sort_values(["time", "transect_id"]).reset_index(drop=True), imgs


# ============================================================================
# 8. QUALITY CONTROL
# ============================================================================

def qc_positions(pos: pd.DataFrame, n_transects: int, cfg: dict) -> pd.DataFrame:
    """Flag (not delete) bad detections. Adds column 'qc' ('' = good)."""
    p = pos.copy()
    p["qc"] = ""
    # 1) images that detected too few transects
    cnt = p.groupby("time")["transect_id"].transform("count")
    p.loc[cnt < float(cfg["min_transect_frac"]) * n_transects, "qc"] = "few_transects"
    # 2) whole-image offsets (threshold or geolocation failure)
    good = p["qc"] == ""
    med_t = p[good].groupby("transect_id")["chainage_m"].median()
    p["_anom"] = p["chainage_m"] - p["transect_id"].map(med_t)
    img_med = p[good].groupby("time")["_anom"].median()
    bad_img = img_med[img_med.abs() > float(cfg["image_max_dev_m"])].index
    p.loc[p["time"].isin(bad_img) & (p["qc"] == ""), "qc"] = "image_offset"
    # 3) spikes along each transect's time series (rolling median of neighbours)
    maxdev = float(cfg["despike_max_dev_m"])
    for t, g in p[p["qc"] == ""].groupby("transect_id"):
        g = g.sort_values("time")
        x = g["chainage_m"].values
        if len(x) < 7:
            continue
        rm = pd.Series(x).rolling(7, center=True, min_periods=4).median().values
        spike = np.abs(x - rm) > maxdev
        p.loc[g.index[spike], "qc"] = "spike"
    return p.drop(columns="_anom")


# ============================================================================
# 9. TIDES
# ============================================================================

def tide_constituents(tide_dir, model="FES2022_extrapolated", exclude=("sa", "ssa")):
    """All constituents of the tide model except `exclude` (Sa/Ssa by default)."""
    import pyTMD
    m = pyTMD.io.model(directory=tide_dir).elevation(model)
    return [c for c in m.constituents if c.lower() not in {e.lower() for e in exclude}]


def model_tides_at(lon, lat, times, tide_dir, model="FES2022_extrapolated", constituents=None):
    """Tide height (m) at one point for each UTC time (same order as `times`)."""
    from eo_tides.model import model_tides
    t = pd.DatetimeIndex(pd.to_datetime(times, utc=True)).tz_convert(None)
    uniq = pd.DatetimeIndex(t.unique()).sort_values()
    df = model_tides(x=float(lon), y=float(lat), time=uniq, model=model, directory=tide_dir,
                     constituents=constituents, output_format="long", parallel=False)
    df = df.reset_index()
    lut = pd.Series(df["tide_height"].values, index=pd.DatetimeIndex(df["time"]))
    lut = lut[~lut.index.duplicated()]
    return lut.reindex(t).values.astype(float)


# ============================================================================
# 10. TIME-SERIES TOOLS: harmonics, periodogram, slope, bootstrap
# ============================================================================

EPOCH = pd.Timestamp("2000-01-01", tz="UTC")


def decimal_years(times):
    """Years since 2000-01-01 UTC; frac part ~ fraction of the calendar year."""
    t = pd.to_datetime(times, utc=True)
    return np.asarray((t - EPOCH) / pd.Timedelta(days=365.2425), float)


def ls_power(t, y, freqs):
    """Generalised Lomb–Scargle (floating mean): fraction of variance explained by a
    sinusoid at each frequency (cycles per unit of t)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m], y[m]
    y = y - y.mean()
    tss = float((y ** 2).sum()) or 1.0
    out = np.empty(len(freqs))
    for i, f in enumerate(freqs):
        w = 2 * np.pi * f * t
        X = np.column_stack([np.ones_like(t), np.cos(w), np.sin(w)])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        out[i] = 1.0 - float(((y - X @ beta) ** 2).sum()) / tss
    return out


@dataclass
class HarmonicFit:
    n: int
    trend: float          # m/yr
    A1: float             # annual amplitude (m)
    phi1: float           # radians, y ~ A1 cos(2πt - phi1)
    A2: float
    phi2: float
    resid_std: float
    r2: float
    p_annual: float       # F-test p-value: adding annual+semiannual vs trend only
    mean0: float = 0.0    # intercept at t0
    t0: float = 0.0       # mean time of the fit (years)

    def detrend(self, t_years, y):
        """y minus the fitted mean and linear trend (keeps the seasonal signal + noise)."""
        return np.asarray(y, float) - (self.mean0 + self.trend * (np.asarray(t_years, float) - self.t0))

    @property
    def month_max1(self):
        """Calendar month (1.0–12.99) of the annual MAXIMUM (most seaward)."""
        return 1.0 + ((self.phi1 / (2 * np.pi)) % 1.0) * 12.0

    @property
    def month_min1(self):
        """Calendar month of the annual MINIMUM (most landward shoreline)."""
        return 1.0 + (((self.phi1 / (2 * np.pi)) + 0.5) % 1.0) * 12.0


def harmonic_fit(t_years, y, n_harm=2, trend=True) -> HarmonicFit:
    t, y = np.asarray(t_years, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m], y[m]
    tc = t - t.mean()
    cols = [np.ones_like(t)] + ([tc] if trend else [])
    base_k = len(cols)
    for k in range(1, n_harm + 1):
        cols += [np.cos(2 * np.pi * k * t), np.sin(2 * np.pi * k * t)]
    X = np.column_stack(cols)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    rss = float((resid ** 2).sum())
    X0 = X[:, :base_k]
    b0, *_ = np.linalg.lstsq(X0, y, rcond=None)
    rss0 = float(((y - X0 @ b0) ** 2).sum())
    q, dof = X.shape[1] - base_k, len(y) - X.shape[1]
    from scipy import stats
    F = ((rss0 - rss) / q) / (rss / dof) if dof > 0 and rss > 0 else np.nan
    p = float(stats.f.sf(F, q, dof)) if np.isfinite(F) else np.nan
    a1, b1 = beta[base_k], beta[base_k + 1]
    a2, b2 = (beta[base_k + 2], beta[base_k + 3]) if n_harm >= 2 else (0.0, 0.0)
    tss = float(((y - y.mean()) ** 2).sum()) or 1.0
    return HarmonicFit(n=len(y), trend=float(beta[1]) if trend else 0.0,
                       A1=float(np.hypot(a1, b1)), phi1=float(np.arctan2(b1, a1)),
                       A2=float(np.hypot(a2, b2)), phi2=float(np.arctan2(b2, a2)),
                       resid_std=float(np.sqrt(rss / max(dof, 1))), r2=1 - rss / tss, p_annual=p,
                       mean0=float(beta[0]), t0=float(t.mean()))


def harmonic_curve(fit: HarmonicFit, frac_year):
    """Seasonal curve (no mean, no trend) at fractions of the year."""
    w = 2 * np.pi * np.asarray(frac_year)
    return fit.A1 * np.cos(w - fit.phi1) + fit.A2 * np.cos(2 * w - fit.phi2)


def block_bootstrap_harmonics(t_years, y, n_boot=1000, block_days=60, seed=0, **kw):
    """Moving-block bootstrap (blocks of `block_days`) of the harmonic fit to respect
    serial correlation. Returns DataFrame of A1, month_min1, A2, trend per replicate."""
    rng = np.random.default_rng(seed)
    t, y = np.asarray(t_years, float), np.asarray(y, float)
    m = np.isfinite(t) & np.isfinite(y)
    t, y = t[m], y[m]
    order = np.argsort(t)
    t, y = t[order], y[order]
    bl = block_days / 365.2425
    starts = np.arange(t.min(), t.max(), bl)
    blocks = [np.where((t >= s) & (t < s + bl))[0] for s in starts]
    blocks = [b for b in blocks if len(b)]
    out = []
    for _ in range(int(n_boot)):
        idx = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
        f = harmonic_fit(t[idx], y[idx], **kw)
        out.append((f.A1, f.month_min1, f.A2, f.trend))
    return pd.DataFrame(out, columns=["A1", "month_min1", "A2", "trend"])


def circular_month_ci(months, alpha=0.05):
    """Circular mean and (1-alpha) interval for months on a 12-month circle."""
    a = (np.asarray(months, float) - 1.0) / 12.0 * 2 * np.pi
    mean = math.atan2(np.sin(a).mean(), np.cos(a).mean())
    d = (a - mean + np.pi) % (2 * np.pi) - np.pi
    lo, hi = np.quantile(d, [alpha / 2, 1 - alpha / 2])
    to_m = lambda r: 1.0 + ((r / (2 * np.pi)) % 1.0) * 12.0  # noqa: E731
    return to_m(mean), to_m(mean + lo), to_m(mean + hi)


def site_mean_anomaly(pos: pd.DataFrame, value="chainage_m", min_frac=0.5, n_transects=None):
    """Alongshore-mean anomaly per image: mean over transects of (x - transect mean).
    Images detecting fewer than min_frac of transects are dropped."""
    p = pos.copy()
    p["_a"] = p[value] - p.groupby("transect_id")[value].transform("mean")
    g = p.groupby("time").agg(anom=("_a", "mean"), n=("_a", "size"))
    if n_transects:
        g = g[g["n"] >= min_frac * n_transects]
    return g.reset_index()


def tide_alias_bands(t_years, eta, fmax=40.0, df=0.01, rel=0.3,
                     exclude=((0.0, 0.6), (0.75, 1.25), (1.75, 2.25))):
    """Frequencies (cycles/yr) where the tide SAMPLED AT IMAGE TIMES has power, excluding
    the trend, annual and semi-annual bands (which hold the signal under test)."""
    f = np.arange(df, fmax, df)
    pw = ls_power(t_years, eta, f)
    allowed = np.ones_like(f, bool)
    for a, b in exclude:
        allowed &= ~((f >= a) & (f <= b))
    if not allowed.any() or not np.isfinite(pw[allowed]).any():
        return f, pw, np.zeros_like(f, bool)
    sel = allowed & (pw >= rel * np.nanmax(pw[allowed]))
    return f, pw, sel


def estimate_slope(t_years, x, eta, slopes=None, **band_kw):
    """Beach-face slope from the satellite record itself (after Vos et al., 2020):
    choose tanβ that minimises the tide-aliased energy left in x + eta/tanβ.
    Annual/semi-annual bands are excluded so the seasonal signal can't bias β.
    Returns dict(slope, slopes, energy, at_bound, freqs, band)."""
    slopes = np.arange(0.01, 0.2001, 0.0025) if slopes is None else np.asarray(slopes)
    t, x, eta = (np.asarray(a, float) for a in (t_years, x, eta))
    m = np.isfinite(t) & np.isfinite(x) & np.isfinite(eta)
    t, x, eta = t[m], x[m], eta[m]
    f, pw, band = tide_alias_bands(t, eta, **band_kw)
    fb = f[band]
    if fb.size == 0:
        return {"slope": np.nan, "slopes": slopes, "energy": np.full(len(slopes), np.nan),
                "at_bound": True, "freqs": f, "band": band}
    energy = []
    for s in slopes:
        xc = x + eta / s
        xc = xc - np.polyval(np.polyfit(t, xc, 1), t)
        energy.append(float(np.sum(ls_power(t, xc, fb) * np.var(xc))))
    energy = np.asarray(energy)
    i = int(np.nanargmin(energy))
    return {"slope": float(slopes[i]), "slopes": slopes, "energy": energy,
            "at_bound": i in (0, len(slopes) - 1), "freqs": f, "band": band}


def monthly_climatology(times, y):
    d = pd.DataFrame({"m": pd.DatetimeIndex(pd.to_datetime(times, utc=True)).month,
                      "y": np.asarray(y, float)}).dropna()
    g = d.groupby("m")["y"].agg(["mean", "std", "count"]).reindex(range(1, 13))
    g["se"] = g["std"] / np.sqrt(g["count"])
    return g


# ============================================================================
# 11. EXTRA HELPERS (site geometry, Earth Engine downloads, batched tides, maps)
# ============================================================================

def site_aoi(transects_site, buffer_m=30.0):
    """WGS84 polygon around one site's transects (used as the Earth Engine AOI)."""
    import geopandas as gpd
    from shapely.geometry import MultiPoint
    epsg = int(transects_site["epsg"].iloc[0])
    pts = [(r.x0, r.y0) for r in transects_site.itertuples()] + [(r.x1, r.y1) for r in transects_site.itertuples()]
    hull = MultiPoint(pts).convex_hull.buffer(buffer_m)
    return gpd.GeoSeries([hull], crs=epsg).to_crs("EPSG:4326").iloc[0]


def site_square(transects_site, margin_m=150.0):
    """WGS84 polygon of a square (in the site's UTM zone) centred on the site, for map figures."""
    import geopandas as gpd
    from shapely.geometry import box
    g = transects_site
    epsg = int(g["epsg"].iloc[0])
    xs = np.r_[g.x0.values, g.x1.values]
    ys = np.r_[g.y0.values, g.y1.values]
    cx, cy = (xs.min() + xs.max()) / 2, (ys.min() + ys.max()) / 2
    h = max(xs.max() - xs.min(), ys.max() - ys.min()) / 2 + margin_m
    return gpd.GeoSeries([box(cx - h, cy - h, cx + h, cy + h)], crs=epsg).to_crs("EPSG:4326").iloc[0], \
        (cx - h, cy - h, cx + h, cy + h)


def seaward_ribbons(transects, land_m, dist_m=1000.0):
    """Per site, the strip from the reference line to `dist_m` seaward (WGS84).
    Used for reef statistics in front of each beach."""
    import geopandas as gpd
    from shapely.geometry import Polygon
    rows = []
    for sid, g in transects.groupby("site_id"):
        g = g.sort_values("transect_id")
        epsg = int(g["epsg"].iloc[0])
        p, q = [], []
        for r in g.itertuples():
            L = math.hypot(r.x1 - r.x0, r.y1 - r.y0) or 1.0
            nx, ny = (r.x1 - r.x0) / L, (r.y1 - r.y0) / L
            px, py = r.x0 + nx * land_m, r.y0 + ny * land_m
            p.append((px, py))
            q.append((px + nx * dist_m, py + ny * dist_m))
        if len(p) < 2:
            continue
        poly = Polygon(p + q[::-1]).buffer(0)
        rows.append({"site_id": sid, "geometry": gpd.GeoSeries([poly], crs=epsg).to_crs("EPSG:4326").iloc[0]})
    return gpd.GeoDataFrame(rows, geometry="geometry", crs="EPSG:4326")


def sea_point(transects_site):
    """(lon, lat) of the seaward end of the middle transect: where tides are modelled."""
    from pyproj import Transformer
    g = transects_site.sort_values("transect_id")
    r = g.iloc[len(g) // 2]
    lon, lat = Transformer.from_crs(int(r.epsg), 4326, always_xy=True).transform(r.x1, r.y1)
    return float(lon), float(lat)


def ee_reef_stats(ee, ribbons, chunk=150):
    """Allen Coral Atlas statistics in each seaward ribbon: reef fraction and reef-crest
    fraction. Returns DataFrame site_id, reef_frac, crest_frac."""
    img = ee.Image(ACA_IMAGE)
    stack = ee.Image.cat(img.select("reef_mask").eq(1).unmask(0).rename("reef_frac"),
                         img.select("geomorphic").eq(ACA_REEF_CREST).unmask(0).rename("crest_frac"))
    out = []
    for i in range(0, len(ribbons), chunk):
        part = ribbons.iloc[i:i + chunk]
        fc = ee.FeatureCollection([ee.Feature(ee.Geometry(g.__geo_interface__), {"site_id": s})
                                   for s, g in zip(part["site_id"], part.geometry)])
        res = stack.reduceRegions(collection=fc, reducer=ee.Reducer.mean(), scale=10).getInfo()
        for f in res["features"]:
            pr = f["properties"]
            out.append({"site_id": pr["site_id"], "reef_frac": pr.get("reef_frac"),
                        "crest_frac": pr.get("crest_frac")})
    return pd.DataFrame(out)


def ee_download_geotiff(ee, image, region, scale, crs, out_path):
    """Download a small Earth Engine image as GeoTIFF (for figures)."""
    import requests
    url = image.getDownloadURL({"region": region, "scale": scale, "crs": crs, "format": "GEO_TIFF"})
    r = requests.get(url, timeout=300)
    r.raise_for_status()
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "wb") as fh:
        fh.write(r.content)
    return out_path


def ee_clear_composite(ee, region, start, end, cs_thr=0.6, bands=("B4", "B3", "B2")):
    col = (ee.ImageCollection(S2_COLLECTION).filterBounds(region).filterDate(start, end)
           .linkCollection(ee.ImageCollection(CSP_COLLECTION), ["cs_cdf"])
           .map(lambda i: i.updateMask(i.select("cs_cdf").gte(cs_thr))))
    return col.select(list(bands)).median()


def model_tides_pairs(lons, lats, times, tide_dir, model="FES2022_extrapolated", constituents=None,
                      chunk=50000):
    """Tide height (m) for paired (lon, lat, time) rows, in input order (one-to-one mode).
    One call for many sites: the tide model files are read once per chunk."""
    from eo_tides.model import model_tides
    lons, lats = np.asarray(lons, float), np.asarray(lats, float)
    t = pd.DatetimeIndex(pd.to_datetime(times, utc=True)).tz_convert(None)
    out = np.full(len(t), np.nan)
    for i in range(0, len(t), chunk):
        sl = slice(i, i + chunk)
        df = model_tides(x=list(lons[sl]), y=list(lats[sl]), time=t[sl], model=model, directory=tide_dir,
                         constituents=constituents, mode="one-to-one", output_format="long", parallel=False)
        out[sl] = df["tide_height"].values.astype(float)
    return out


def _halo(color):
    import matplotlib.patheffects as pe
    return [pe.withStroke(linewidth=2.2, foreground="black" if color == "white" else "white")]


def add_scalebar(ax, length_m, loc=(0.05, 0.06), color="white", lw=2.5):
    """Scale bar for axes in projected metres (outlined so it shows on sand and water)."""
    import matplotlib.patheffects as pe
    x0, x1 = ax.get_xlim()
    y0, y1 = ax.get_ylim()
    x = x0 + loc[0] * (x1 - x0)
    y = y0 + loc[1] * (y1 - y0)
    ax.plot([x, x + length_m], [y, y], color=color, lw=lw, solid_capstyle="butt",
            path_effects=[pe.Stroke(linewidth=lw + 1.6, foreground="black"), pe.Normal()])
    lab = f"{length_m / 1000:g} km" if length_m >= 1000 else f"{length_m:g} m"
    ax.text(x + length_m / 2, y + 0.025 * (y1 - y0), lab, color=color, ha="center", va="bottom", fontsize=7,
            path_effects=_halo(color))


def add_north_arrow(ax, loc=(0.92, 0.80), color="white"):
    import matplotlib.patheffects as pe
    ax.annotate("N", xy=(loc[0], loc[1] + 0.12), xytext=(loc[0], loc[1]), xycoords="axes fraction",
                ha="center", va="top", color=color, fontsize=8, fontweight="bold", path_effects=_halo(color),
                arrowprops=dict(facecolor=color, edgecolor="black", width=2.2, headwidth=7, headlength=6, lw=0.6))


def stretch_rgb(arr, p=(2, 98)):
    """(bands, rows, cols) reflectance -> (rows, cols, 3) display RGB with percentile stretch."""
    a = np.moveaxis(np.asarray(arr, float), 0, -1)
    out = np.zeros_like(a)
    for i in range(a.shape[-1]):
        v = a[..., i]
        lo, hi = np.nanpercentile(v[v > 0], p) if np.any(v > 0) else (0, 1)
        out[..., i] = np.clip((v - lo) / (hi - lo + 1e-9), 0, 1)
    return out


# ============================================================================
# 12. MULTI-BAND PROFILES, SAMPLE CLASSES, STORM WINDOWS  (method check, v0.2)
# ============================================================================

MB_BANDS = ["B2", "B3", "B4", "B8", "B11", "B12"]
MB_PROFILE_COLUMNS = ["ts", "tile", "t", "k"] + MB_BANDS + ["cs"]
CLASS_COLORS = {"water": "#0072B2", "sand": "#E6C27A", "whitewater": "#BBBBBB", "veg": "#009E73", "other": "#7F3C8D"}


def ee_sample_profiles_mb(ee, col, pts_fc):
    """As ee_sample_profiles, but exports TOA reflectance (x1e4, bilinear) of six bands so samples can be
    classified (sand / water / whitewater / vegetation) and several water indices tested."""
    def sample(img):
        proj = img.select("B3").projection()
        refl = img.select(MB_BANDS).resample("bilinear").round().toInt32()
        cs = img.select("cs_cdf").multiply(100).round().toInt16().rename("cs")
        fc = refl.addBands(cs).reduceRegions(collection=pts_fc, reducer=ee.Reducer.first(),
                                             crs=proj.crs(), scale=2)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        tile = img.get("MGRS_TILE")
        return fc.map(lambda f: f.set({"ts": ts, "tile": tile}))
    return col.map(sample).flatten().filter(ee.Filter.notNull(["B3"]))


def _nd(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (a - b) / (a + b)


def classify_samples(df):
    """Rule-based labels for Sentinel-2 TOA reflectance samples (columns B2..B12 as reflectance 0–1).

    water      : dark in NIR and SWIR, MNDWI > 0
    whitewater : bright green, moderately bright NIR, dark SWIR (breaking waves / foam)
    veg        : NDVI > 0.30
    sand       : bright SWIR, low NDVI, MNDWI < 0
    other      : everything else (wet sand, mixed pixels, built surfaces, rock, seagrass ...)
    Only 'sand' and 'water' samples set the threshold in the sand/water method (cf. CoastSat)."""
    b3, b4, b8, b11 = (df[c].values for c in ("B3", "B4", "B8", "B11"))
    ndvi, mndwi = _nd(b8, b4), _nd(b3, b11)
    cls = np.full(len(df), "other", dtype=object)
    cls[(ndvi > 0.30)] = "veg"
    sand = (b11 > 0.12) & (ndvi < 0.25) & (b3 > 0.08) & (mndwi < 0.0)
    cls[sand] = "sand"
    ww = (b3 > 0.15) & (b8 > 0.08) & (b11 < 0.10) & (ndvi < 0.10) & (mndwi > 0.30)
    cls[ww] = "whitewater"
    water = (b8 < 0.08) & (b11 < 0.06) & (mndwi > 0.0) & ~ww
    cls[water] = "water"
    return cls


def read_mb_profiles(csv_path):
    """Multi-band export -> DataFrame with reflectances, indices (mndwi, ndwi, ndvi), class and 'sw' flag."""
    df = pd.read_csv(csv_path)
    df = df[[c for c in MB_PROFILE_COLUMNS if c in df.columns]].dropna(subset=["B3", "B11"])
    for b in MB_BANDS:
        df[b] = df[b].astype(float) / 1e4
    df["cs"] = df["cs"].astype(float) / 100.0
    df["time"] = ts_to_time(df["ts"])
    df["t"] = df["t"].astype(int)
    df["k"] = df["k"].astype(int)
    df["mndwi"] = _nd(df["B3"], df["B11"])
    df["ndwi"] = _nd(df["B3"], df["B8"])
    df["ndvi"] = _nd(df["B8"], df["B4"])
    df["nB8"] = -df["B8"]           # land (bright) below water (dark): same crossing direction as water indices
    df["nB11"] = -df["B11"]
    df["cls"] = classify_samples(df)
    df["sw"] = df["cls"].isin(["sand", "water"])
    return df


IBTRACS_NA_URL = ("https://www.ncei.noaa.gov/data/international-best-track-archive-for-climate-stewardship-ibtracs/"
                  "v04r01/access/csv/ibtracs.NA.list.v04r01.csv")


def load_ibtracs(cache_file, start="2015-01-01"):
    """North Atlantic IBTrACS (downloaded once to cache_file)."""
    if not os.path.exists(cache_file):
        import requests
        r = requests.get(IBTRACS_NA_URL, timeout=600)
        r.raise_for_status()
        os.makedirs(os.path.dirname(cache_file), exist_ok=True)
        with open(cache_file, "wb") as fh:
            fh.write(r.content)
    ib = pd.read_csv(cache_file, skiprows=[1], usecols=["SID", "NAME", "ISO_TIME", "LAT", "LON", "USA_WIND"],
                     low_memory=False)
    ib["time"] = pd.to_datetime(ib["ISO_TIME"], utc=True)
    ib = ib[ib.time >= pd.Timestamp(start, tz="UTC")].copy()
    for c in ("LAT", "LON", "USA_WIND"):
        ib[c] = pd.to_numeric(ib[c], errors="coerce")
    ib["LON"] = ((ib["LON"] + 180) % 360) - 180
    return ib


def haversine_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(np.asarray(lon2) - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def storm_windows(lat, lon, ib, radius_km=300, recovery_days=45, min_wind_kt=34):
    """[(start, end, name)] for every storm passing within radius_km at >= min_wind_kt."""
    hit = ib[(haversine_km(lat, lon, ib.LAT, ib.LON) <= radius_km) & (ib.USA_WIND >= min_wind_kt)]
    out = []
    for sid_, g in hit.groupby("SID"):
        out.append((g.time.min() - pd.Timedelta(days=1), g.time.max() + pd.Timedelta(days=recovery_days),
                    str(g.NAME.iloc[0])))
    return out


def drop_windows(df, windows, time_col="time"):
    t = pd.to_datetime(df[time_col], utc=True)
    keep = np.ones(len(df), bool)
    for w in windows:
        keep &= ~((t >= w[0]) & (t <= w[1])).values
    return df[keep]


# Detection methods compared in 02b_method_check (name -> extract_positions keyword arguments)
METHODS = {
    "otsu_all":   dict(index_col="mndwi"),                          # v0.1 default
    "fixed":      dict(index_col="mndwi"),                          # + fixed_threshold set per site
    "sw_mndwi":   dict(index_col="mndwi", thr_mask_col="sw"),       # CoastSat-style sand/water Otsu
    "mid_nir":    dict(index_col="nB8", midpoint=True),             # linear unmixing, NIR (10 m)
    "mid_swir":   dict(index_col="nB11", midpoint=True),            # linear unmixing, SWIR-1 (20 m)
}
METHOD_LABELS = {"otsu_all": "MNDWI, image Otsu", "fixed": "MNDWI, fixed threshold",
                 "sw_mndwi": "MNDWI, sand/water Otsu", "mid_nir": "NIR half-way (unmixing)",
                 "mid_swir": "SWIR half-way (unmixing)"}


# ============================================================================
# 13. MULTI-SENSOR: LANDSAT 8/9 AND SENTINEL-1  (option B, v0.3)
# ============================================================================

LANDSAT_START = "2013-04-11"
L_TOA = ["LANDSAT/LC08/C02/T1_TOA", "LANDSAT/LC09/C02/T1_TOA"]
L_BANDS = ["B2", "B3", "B4", "B5", "B6", "B7"]          # blue, green, red, NIR, SWIR1, SWIR2
L_AS_S2 = ["B2", "B3", "B4", "B8", "B11", "B12"]        # renamed so S2 code (indices, classes) can be reused
S1_GRD = "COPERNICUS/S1_GRD"
S1_PROFILE_COLUMNS = ["ts", "tile", "t", "k", "VV", "VH"]


def ee_landsat_collection(ee, aoi, start, end, cfg):
    """Landsat 8 + 9 Collection-2 TOA, bands renamed to Sentinel-2 names, 'cs_cdf' = 1 for clear pixels
    (QA_PIXEL: no dilated cloud, cirrus, cloud or shadow), AOI clear fraction and coverage."""
    col = ee.ImageCollection(L_TOA[0]).merge(ee.ImageCollection(L_TOA[1])).filterBounds(aoi).filterDate(start, end)

    def prep(img):
        qa = img.select("QA_PIXEL")
        clear = qa.bitwiseAnd(0b11110).eq(0)
        out = img.select(L_BANDS, L_AS_S2).multiply(10000).addBands(clear.rename("cs_cdf"))   # TOA 0–1 -> S2-like DN
        valid = img.select("B3").mask().gt(0)
        st = ee.Image.cat(valid.rename("cov"), clear.And(valid).rename("clr")).unmask(0).reduceRegion(
            reducer=ee.Reducer.mean(), geometry=aoi, scale=30, maxPixels=1e8, bestEffort=True)
        cov, clr = ee.Number(st.get("cov")), ee.Number(st.get("clr"))
        tile = ee.String(img.get("SPACECRAFT_ID")).slice(-1).cat("_").cat(
            ee.Number(img.get("WRS_PATH")).int().format("%03d")).cat(ee.Number(img.get("WRS_ROW")).int().format("%03d"))
        return (out.copyProperties(img, ["system:time_start"])
                .set({"coverage": cov, "clear_frac": clr.divide(cov.max(1e-6)), "MGRS_TILE": tile,
                      "SPACECRAFT_NAME": img.get("SPACECRAFT_ID"), "MEAN_SOLAR_ZENITH_ANGLE":
                      ee.Number(90).subtract(ee.Number(img.get("SUN_ELEVATION"))),
                      "CLOUDY_PIXEL_PERCENTAGE": img.get("CLOUD_COVER")}))
    return (col.map(prep).filter(ee.Filter.gte("coverage", 0.5))
            .filter(ee.Filter.gte("clear_frac", float(cfg["min_clear_frac"]))))


def ee_s1_collection(ee, aoi, start, end):
    """Sentinel-1 IW GRD with VV and VH (dB), speckle reduced with a 20 m focal median.
    'MGRS_TILE' holds the pass and relative orbit, e.g. 'A_092' (each geometry gets its own offset)."""
    col = (ee.ImageCollection(S1_GRD).filterBounds(aoi).filterDate(start, end)
           .filter(ee.Filter.eq("instrumentMode", "IW"))
           .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
           .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH")))

    def prep(img):
        sm = img.select(["VV", "VH"]).focalMedian(20, "circle", "meters")
        cov = img.select("VV").mask().gt(0).unmask(0).reduceRegion(ee.Reducer.mean(), aoi, 20, maxPixels=1e8,
                                                                     bestEffort=True).get("VV")
        geom = ee.String(img.get("orbitProperties_pass")).slice(0, 1).cat("_").cat(
            ee.Number(img.get("relativeOrbitNumber_start")).int().format("%03d"))
        return (sm.copyProperties(img, ["system:time_start"])
                .set({"coverage": cov, "MGRS_TILE": geom, "clear_frac": 1}))
    return col.map(prep).filter(ee.Filter.gte("coverage", 0.5))


def ee_sample_profiles_s1(ee, col, pts_fc):
    def sample(img):
        proj = img.select("VV").projection()
        db = img.select(["VV", "VH"]).resample("bilinear").multiply(100).round().toInt16()
        fc = db.reduceRegions(collection=pts_fc, reducer=ee.Reducer.first(), crs=proj.crs(), scale=2)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        return fc.map(lambda f: f.set({"ts": ts, "tile": img.get("MGRS_TILE")}))
    return col.map(sample).flatten().filter(ee.Filter.notNull(["VV"]))


def read_s1_profiles(csv_path):
    """S1 export -> DataFrame; 'nVV' = minus VV (dB) so that the land(bright)->water(dark) edge is an upward
    crossing like the optical indices; 'cs' = 1 (no clouds for radar)."""
    df = pd.read_csv(csv_path)
    df = df[[c for c in S1_PROFILE_COLUMNS if c in df.columns]].dropna(subset=["VV"])
    df["VV"] = df["VV"].astype(float) / 100.0
    if "VH" in df:
        df["VH"] = df["VH"].astype(float) / 100.0
    df["nVV"] = -df["VV"]
    df["cs"] = 1.0
    df["time"] = ts_to_time(df["ts"])
    df["t"] = df["t"].astype(int)
    df["k"] = df["k"].astype(int)
    return df


def glint_index(prof, n_k, n_sea=5, cs_thr=0.6, band="B11"):
    """Per image: median `band` reflectance of the most seaward samples (open water). Clear, unglinted water
    is ~0.01 in SWIR-1; sun glint raises it."""
    sea = prof[(prof.k >= n_k - n_sea) & (prof.cs >= cs_thr)]
    return sea.groupby("time")[band].median().rename("glint")


def harmonic_fit_groups(t_years, y, groups, n_harm=2, trend=True):
    """Trend + harmonics with a separate constant offset per group (sensor / orbit geometry).
    Returns (HarmonicFit, offsets: dict group -> offset in m). Seasonal terms are shared by all groups,
    so a sensor that only samples part of the year still constrains the common cycle."""
    t = np.asarray(t_years, float)
    y = np.asarray(y, float)
    g = np.asarray(groups).astype(str)
    m = np.isfinite(t) & np.isfinite(y)
    t, y, g = t[m], y[m], g[m]
    levels = sorted(set(g))
    tc = t - t.mean()
    D = np.column_stack([(g == L).astype(float) for L in levels])
    base = [D] + ([tc[:, None]] if trend else [])
    Xb = np.column_stack(base)
    H = []
    for k in range(1, n_harm + 1):
        H += [np.cos(2 * np.pi * k * t), np.sin(2 * np.pi * k * t)]
    X = np.column_stack([Xb] + H)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    rss = float(((y - X @ beta) ** 2).sum())
    b0, *_ = np.linalg.lstsq(Xb, y, rcond=None)
    rss0 = float(((y - Xb @ b0) ** 2).sum())
    q, dof = X.shape[1] - Xb.shape[1], len(y) - X.shape[1]
    from scipy import stats
    F = ((rss0 - rss) / q) / (rss / dof) if dof > 0 and rss > 0 else np.nan
    p = float(stats.f.sf(F, q, dof)) if np.isfinite(F) else np.nan
    nb = Xb.shape[1]
    a1, b1 = beta[nb], beta[nb + 1]
    a2, b2 = (beta[nb + 2], beta[nb + 3]) if n_harm >= 2 else (0.0, 0.0)
    offsets = {L: float(beta[i]) for i, L in enumerate(levels)}
    tss = float(((y - y.mean()) ** 2).sum()) or 1.0
    fit = HarmonicFit(n=len(y), trend=float(beta[len(levels)]) if trend else 0.0,
                      A1=float(np.hypot(a1, b1)), phi1=float(np.arctan2(b1, a1)),
                      A2=float(np.hypot(a2, b2)), phi2=float(np.arctan2(b2, a2)),
                      resid_std=float(np.sqrt(rss / max(dof, 1))), r2=1 - rss / tss, p_annual=p,
                      mean0=0.0, t0=float(t.mean()))
    return fit, offsets


def block_bootstrap_groups(t_years, y, groups, n_boot=300, block_days=60, seed=0):
    rng = np.random.default_rng(seed)
    t, y, g = np.asarray(t_years, float), np.asarray(y, float), np.asarray(groups).astype(str)
    order = np.argsort(t)
    t, y, g = t[order], y[order], g[order]
    bl = block_days / 365.2425
    blocks = [np.where((t >= s_) & (t < s_ + bl))[0] for s_ in np.arange(t.min(), t.max(), bl)]
    blocks = [b for b in blocks if len(b)]
    out = []
    for _ in range(int(n_boot)):
        idx = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
        try:
            f, _ = harmonic_fit_groups(t[idx], y[idx], g[idx])
            out.append((f.A1, f.month_min1))
        except Exception:
            continue
    return pd.DataFrame(out, columns=["A1", "month_min1"])


# ============================================================================
# 14. FULL RUN: compact exports and per-site processing  (v0.4)
# ============================================================================
# Kinds of export per site (file name = <site>_<kind>.csv, gzipped after processing):
#   "s2c"  Sentinel-2 : ts, tile, t, k, mndwi (x1e4), b11 (x1e4, for glint), cs (x100)
#   "lsc"  Landsat 8/9: same columns (cs = 100 clear / 0 not clear)
#   "s1c"  Sentinel-1 : ts, tile (= pass_relorbit), t, k, VV (dB x100)
OPT_COMPACT_COLUMNS = ["ts", "tile", "t", "k", "mndwi", "b11", "cs"]
S1_COMPACT_COLUMNS = ["ts", "tile", "t", "k", "VV"]
FULL_KINDS = {"s2c": "S2", "lsc": "Landsat", "s1c": "Sentinel-1"}
GLINT_MAX_DEFAULT = 0.025


def ee_sample_profiles_compact(ee, col, pts_fc):
    """Optical (S2 or Landsat renamed to S2 bands, reflectance x1e4): MNDWI, SWIR-1 and clear score at every
    profile point (bilinear on a 2 m grid), as small integers."""
    def sample(img):
        proj = img.select("B3").projection()
        b = img.select(["B3", "B11"]).resample("bilinear")
        mndwi = b.normalizedDifference(["B3", "B11"]).multiply(10000).round().toInt16().rename("mndwi")
        b11 = b.select("B11").round().toInt16().rename("b11")
        cs_ = img.select("cs_cdf").multiply(100).round().toInt16().rename("cs")
        fc = ee.Image.cat(mndwi, b11, cs_).reduceRegions(collection=pts_fc, reducer=ee.Reducer.first(),
                                                         crs=proj.crs(), scale=2)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        return fc.map(lambda f: f.set({"ts": ts, "tile": img.get("MGRS_TILE")}))
    return col.map(sample).flatten().filter(ee.Filter.notNull(["mndwi"]))


def ee_sample_profiles_s1_compact(ee, col, pts_fc):
    def sample(img):
        proj = img.select("VV").projection()
        vv = img.select("VV").resample("bilinear").multiply(100).round().toInt16()
        # single-band image: name the output explicitly, otherwise Earth Engine calls it "first"
        fc = vv.reduceRegions(collection=pts_fc, reducer=ee.Reducer.first().setOutputs(["VV"]),
                              crs=proj.crs(), scale=2)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        return fc.map(lambda f: f.set({"ts": ts, "tile": img.get("MGRS_TILE")}))
    return col.map(sample).flatten().filter(ee.Filter.notNull(["VV"]))


def read_compact(path, kind):
    """Read a compact export (.csv or .csv.gz)."""
    if kind == "s1c":
        return read_s1_profiles(path)
    df = pd.read_csv(path)
    df = df[[c for c in OPT_COMPACT_COLUMNS if c in df.columns]].dropna(subset=["mndwi"])
    df["mndwi"] = df["mndwi"].astype(float) / 1e4
    df["B11"] = df["b11"].astype(float) / 1e4
    df["cs"] = df["cs"].astype(float) / 100.0
    df["time"] = ts_to_time(df["ts"])
    df["t"] = df["t"].astype(int)
    df["k"] = df["k"].astype(int)
    return df.drop(columns=["b11"])


def find_export(folder, sid, kind):
    import glob as _g
    f = sorted(_g.glob(os.path.join(folder, f"{sid}_{kind}*.csv*")), key=os.path.getmtime)
    return f[-1] if f else None


def gzip_file(path):
    """Compress an export in place (x.csv -> x.csv.gz) to save Drive space; returns the new path."""
    import gzip, shutil as _sh
    if path.endswith(".gz"):
        return path
    with open(path, "rb") as fi, gzip.open(path + ".gz", "wb", compresslevel=6) as fo:
        _sh.copyfileobj(fi, fo)
    os.remove(path)
    return path + ".gz"


def process_site_full(sid, folder, n_k, n_transects, cfg, kinds=("s2c", "lsc", "s1c")):
    """All sensors for one site -> one positions table with columns:
    site_id, time, tile, transect_id, chainage_m, n_candidates, threshold, sensor, group, method, glint."""
    out = []
    land = cfg["transect_land_m"]
    for kind in kinds:
        f = find_export(folder, sid, kind)
        if f is None:
            continue
        prof = read_compact(f, kind)
        if prof.empty:
            print(f"  warning: {os.path.basename(f)} has no rows ({FULL_KINDS[kind]} skipped for {sid})")
            continue
        sensor = FULL_KINDS[kind]
        if kind == "s1c":
            c_ = dict(cfg, otsu_bounds=[-100.0, 100.0])
            col, gl = "nVV", None
        else:
            c_ = dict(cfg, cs_threshold=cfg["cs_threshold"] if kind == "s2c" else 0.5)
            col = "mndwi"
            gl = glint_index(prof, n_k, cs_thr=c_["cs_threshold"], band="B11").rename("glint").reset_index()
        base = None
        for m_ in ("otsu_all", "fixed"):
            kw = {"index_col": col}
            if m_ == "fixed":
                if base is None or not base.threshold_ok.astype(bool).any():
                    continue
                kw["fixed_threshold"] = float(base.loc[base.threshold_ok.astype(bool), "threshold"].median())
            pos, imgs = extract_positions(prof, sid, n_k, c_, land, **kw)
            if m_ == "otsu_all":
                base = imgs
            if pos.empty:
                continue
            pos["time"] = pd.to_datetime(pos["time"], utc=True)
            pos["sensor"], pos["method"] = sensor, m_
            pos["group"] = ("S1_" + pos["tile"].astype(str)) if kind == "s1c" else ("S2" if kind == "s2c" else "L")
            pos = pos.merge(gl, on="time", how="left") if gl is not None else pos.assign(glint=0.0)
            out.append(pos)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def paired_sensitivity(anom, ref_sensor="S2", other="Sentinel-1", max_days=3):
    """Pairs of alongshore-mean anomalies (ref vs other within max_days). Returns (n, r, rma_slope, lo, hi)."""
    ref = anom[anom.sensor == ref_sensor].sort_values("time")
    o = anom[anom.sensor == other]
    if ref.empty or o.empty:
        return 0, np.nan, np.nan, np.nan, np.nan
    rt = pd.DatetimeIndex(ref.time).tz_convert(None).values
    xs, ys = [], []
    for tm, a in zip(pd.DatetimeIndex(o.time).tz_convert(None).values, o.anom.values):
        i = np.searchsorted(rt, tm)
        cand = [j for j in (i - 1, i) if 0 <= j < len(rt)]
        if not cand:
            continue
        j = min(cand, key=lambda j: abs(rt[j] - tm))
        if abs(rt[j] - tm) <= np.timedelta64(max_days, "D"):
            xs.append(ref.anom.values[j]); ys.append(a)
    if len(xs) < 10:
        return len(xs), np.nan, np.nan, np.nan, np.nan
    x, y = np.array(xs), np.array(ys)
    def rma(x_, y_):
        r_ = np.corrcoef(x_, y_)[0, 1]
        return r_, np.sign(r_) * np.std(y_) / np.std(x_)
    r, sl = rma(x, y)
    rng = np.random.default_rng(0)
    bs = [rma(x[ii], y[ii])[1] for ii in (rng.integers(0, len(x), len(x)) for _ in range(300))]
    return len(x), float(r), float(sl), float(np.quantile(bs, .025)), float(np.quantile(bs, .975))


def sensor_ok(r, lo, hi, r_min=0.3, s_min=0.7, s_max=1.4):
    """Sensor accepted at a site if it correlates with Sentinel-2 and its slope interval reaches the 0.7–1.4 band."""
    return bool(np.isfinite(r) and r > r_min and hi >= s_min and lo <= s_max)


# ---------------------------------------------------------------------------------------------------------------
# Bright-water diagnostics (notebook 02e, v0.5.0)
# ---------------------------------------------------------------------------------------------------------------
SPEC_BANDS = ["B2", "B3", "B4", "B8", "B8A", "B11", "B12"]
SPEC_MISSING = -999.0


def band_polygon(transects_site, land_m, d0, d1):
    """Strip between d0 and d1 metres seaward of the reference line of one site (shapely, WGS84)."""
    import geopandas as gpd
    from shapely.geometry import Polygon
    g = transects_site.sort_values("transect_id")
    epsg = int(g["epsg"].iloc[0])
    p, q = [], []
    for r in g.itertuples():
        L = math.hypot(r.x1 - r.x0, r.y1 - r.y0) or 1.0
        nx, ny = (r.x1 - r.x0) / L, (r.y1 - r.y0) / L
        p.append((r.x0 + nx * (land_m + d0), r.y0 + ny * (land_m + d0)))
        q.append((r.x0 + nx * (land_m + d1), r.y0 + ny * (land_m + d1)))
    poly = Polygon(p + q[::-1]).buffer(0)
    return gpd.GeoSeries([poly], crs=epsg).to_crs("EPSG:4326").iloc[0]


def ee_acquisition_dates(ee, lon, lat, cfg):
    """Every Sentinel-2 and Landsat 8/9 acquisition over a point, as unique UTC dates (no cloud filter)."""
    pt = ee.Geometry.Point([float(lon), float(lat)])
    s2 = ee.ImageCollection(S2_COLLECTION).filterBounds(pt).filterDate(cfg["start_date"], cfg["end_date"])
    ls = (ee.ImageCollection(L_TOA[0]).merge(ee.ImageCollection(L_TOA[1])).filterBounds(pt)
          .filterDate(LANDSAT_START, cfg["end_date"]))
    out = {}
    for sen, col in (("S2", s2), ("Landsat", ls)):
        ms = col.aggregate_array("system:time_start").getInfo() or []
        out[sen] = sorted(set(pd.to_datetime(ms, unit="ms", utc=True).strftime("%Y-%m-%d")))
    return out


def ee_water_spectra(ee, near_geom, far_geom, start, end, cs_thr=0.6, fai_thr=0.02):
    """One feature per Sentinel-2 image: median TOA reflectance of open water (ESA WorldCover water, Cloud Score+
    clear) in a near-shore and an offshore strip, the Floating Algae Index (FAI, Hu 2009) and the share of water
    pixels with FAI > fai_thr, the clear share of each strip, and sun/view angles from the image metadata."""
    water = ee.ImageCollection("ESA/WorldCover/v200").first().select("Map").eq(80)
    col = (ee.ImageCollection(S2_COLLECTION).filterBounds(near_geom).filterDate(start, end)
           .linkCollection(ee.ImageCollection(CSP_COLLECTION), ["cs_cdf"]))
    red = ee.Reducer.median().combine(ee.Reducer.mean(), sharedInputs=True)

    def per_img(img):
        r = img.select(SPEC_BANDS).divide(1e4)
        fai = r.expression("n - (r + (s - r) * (865.0 - 665.0) / (1610.0 - 665.0))",
                           {"n": r.select("B8A"), "r": r.select("B4"), "s": r.select("B11")}).rename("FAI")
        clear = img.select("cs_cdf").gte(cs_thr)
        m = water.And(clear)
        stack = (r.addBands(fai).addBands(fai.gt(fai_thr).toFloat().rename("algae")).updateMask(m)
                 .addBands(clear.toFloat().rename("clr").updateMask(water)))
        props = {}
        for name, geom in (("near", near_geom), ("far", far_geom)):
            st = ee.Dictionary(stack.reduceRegion(reducer=red, geometry=geom, scale=20, maxPixels=1e8,
                                                  bestEffort=True))
            for b in SPEC_BANDS + ["FAI"]:
                props[f"{name}_{b}"] = st.get(f"{b}_median", SPEC_MISSING)
            props[f"{name}_algae"] = st.get("algae_mean", SPEC_MISSING)
            props[f"{name}_clear"] = st.get("clr_mean", SPEC_MISSING)
        ts = ee.Number(img.get("system:time_start")).divide(1000).subtract(TS_EPOCH).round().toInt()
        props.update({"ts": ts, "tile": img.get("MGRS_TILE"), "cloud_tile": img.get("CLOUDY_PIXEL_PERCENTAGE"),
                      "sza": img.get("MEAN_SOLAR_ZENITH_ANGLE"), "saa": img.get("MEAN_SOLAR_AZIMUTH_ANGLE"),
                      "vza": img.get("MEAN_INCIDENCE_ZENITH_ANGLE_B8A"),
                      "vaa": img.get("MEAN_INCIDENCE_AZIMUTH_ANGLE_B8A")})
        return ee.Feature(None, props)
    return ee.FeatureCollection(col.map(per_img))


SPEC_COLUMNS = (["ts", "tile", "cloud_tile", "sza", "saa", "vza", "vaa"]
                + [f"{r}_{b}" for r in ("near", "far") for b in SPEC_BANDS + ["FAI", "algae", "clear"]])


def read_spectra(path):
    d = pd.read_csv(path)
    num = [c for c in d.columns if c.startswith(("near_", "far_"))] + ["sza", "saa", "vza", "vaa", "cloud_tile"]
    for c in num:
        if c in d:
            d[c] = pd.to_numeric(d[c], errors="coerce")
            d.loc[d[c] <= SPEC_MISSING + 1, c] = np.nan
    d["time"] = ts_to_time(d["ts"])
    d["date"] = d["time"].dt.strftime("%Y-%m-%d")
    return d


def glint_angle(sza, saa, vza, vaa):
    """Angle (deg) between the view direction and the direction of mirror reflection of the sun off a flat sea.
    Small angles (< ~20-25 deg) mean sun glint is likely. Inputs in degrees (azimuths clockwise from north,
    view azimuth = direction from the ground to the satellite)."""
    r = np.radians
    c = np.cos(r(sza)) * np.cos(r(vza)) - np.sin(r(sza)) * np.sin(r(vza)) * np.cos(r(np.asarray(saa) - np.asarray(vaa)))
    return np.degrees(np.arccos(np.clip(c, -1, 1)))



# ---------------------------------------------------------------------------------------------------------------
# Glint-aware seasonal fit (notebook 05b, v0.6.0)
# ---------------------------------------------------------------------------------------------------------------
GLINT_SENSORS = ("S2", "Landsat")


def _glint_design(t_years, groups, glint, sensors, n_harm=2, trend=True):
    t = np.asarray(t_years, float)
    g = np.asarray(groups).astype(str)
    levels = sorted(set(g))
    cols = [(g == L).astype(float) for L in levels]
    if trend:
        cols.append(t - t.mean())
    for k in range(1, n_harm + 1):
        cols += [np.cos(2 * np.pi * k * t), np.sin(2 * np.pi * k * t)]
    base = np.column_stack(cols)
    gl = np.nan_to_num(np.asarray(glint, float))
    sen = np.asarray(sensors).astype(str)
    G = np.column_stack([gl * (sen == S) for S in GLINT_SENSORS])
    return base, G


def glint_slopes(t_years, y, groups, glint, sensors, n_harm=2, min_n=40, min_glint_sd=0.005, extra=None):
    """Joint least-squares fit: one offset per sensor/orbit group + trend + annual and semi-annual harmonics + one
    linear glint term per optical sensor (shoreline shift in m per unit of open-water SWIR-1 reflectance).
    Returns {sensor: dict(beta, se, n, glint_sd, r2_season)}; r2_season is the share of that sensor's glint
    variation explained by season, offsets and trend (near 1 = the glint effect cannot be told from the season).
    Sensors with fewer than min_n images or too little glint variation get beta = NaN."""
    y = np.asarray(y, float)
    base, G = _glint_design(t_years, groups, glint, sensors, n_harm)
    if extra is not None:                                  # extra covariates (e.g. wind speed), one column each
        ex = np.asarray(extra, float).reshape(len(y), -1)
        base = np.column_stack([base, ex - np.nanmean(ex, axis=0)])
    sen = np.asarray(sensors).astype(str)
    gl = np.nan_to_num(np.asarray(glint, float))
    keep = [j for j, S in enumerate(GLINT_SENSORS)
            if (sen == S).sum() >= min_n and np.std(gl[sen == S]) >= min_glint_sd]
    out = {S: {"beta": np.nan, "se": np.nan, "n": int((sen == S).sum()),
               "glint_sd": float(np.std(gl[sen == S])) if (sen == S).any() else np.nan, "r2_season": np.nan}
           for S in GLINT_SENSORS}
    if not keep:
        return out
    X = np.column_stack([base, G[:, keep]])
    m = np.isfinite(y)
    X, yy = X[m], y[m]
    coef, *_ = np.linalg.lstsq(X, yy, rcond=None)
    res = yy - X @ coef
    dof = max(len(yy) - X.shape[1], 1)
    s2 = float(res @ res) / dof
    try:
        cov = s2 * np.linalg.pinv(X.T @ X)
    except Exception:
        cov = np.full((X.shape[1], X.shape[1]), np.nan)
    nb = base.shape[1]
    for i, j in enumerate(keep):
        S = GLINT_SENSORS[j]
        col = X[:, nb + i]
        others = np.delete(X, nb + i, axis=1)
        c2, *_ = np.linalg.lstsq(others, col, rcond=None)
        r_ = col - others @ c2
        tss = float(((col - col.mean()) ** 2).sum()) or np.nan
        out[S].update(beta=float(coef[nb + i]), se=float(np.sqrt(cov[nb + i, nb + i])),
                      r2_season=float(1 - (r_ @ r_) / tss))
    return out


def glint_corrected(y, glint, sensors, beta):
    """y minus beta[sensor] * glint for the optical sensors (radar unchanged)."""
    y = np.asarray(y, float).copy()
    gl = np.nan_to_num(np.asarray(glint, float))
    sen = np.asarray(sensors).astype(str)
    for S in GLINT_SENSORS:
        b = beta.get(S, 0.0)
        if np.isfinite(b):
            y[sen == S] -= b * gl[sen == S]
    return y


def block_bootstrap_glint(t_years, y, groups, glint, sensors, beta_draws, block_days=60, seed=0):
    """Moving-block bootstrap of the glint-corrected seasonal fit. beta_draws: list of {sensor: beta}, one per
    replicate (drawn from the pooled-slope bootstrap), so the uncertainty of the glint correction is carried into
    the amplitude and timing intervals."""
    rng = np.random.default_rng(seed)
    t = np.asarray(t_years, float)
    order = np.argsort(t)
    t, y = t[order], np.asarray(y, float)[order]
    g, gl, sen = np.asarray(groups).astype(str)[order], np.asarray(glint, float)[order], np.asarray(sensors).astype(str)[order]
    bl = block_days / 365.2425
    blocks = [np.where((t >= s_) & (t < s_ + bl))[0] for s_ in np.arange(t.min(), t.max(), bl)]
    blocks = [b for b in blocks if len(b)]
    out = []
    for bd in beta_draws:
        idx = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
        try:
            f, _ = harmonic_fit_groups(t[idx], glint_corrected(y[idx], gl[idx], sen[idx], bd), g[idx])
            out.append((f.A1, f.month_min1))
        except Exception:
            continue
    return pd.DataFrame(out, columns=["A1", "month_min1"])


def month_diff(a, b):
    """Smallest difference between two calendar months on a 12-month circle (0-6)."""
    return np.abs(((np.asarray(a, float) - np.asarray(b, float)) + 6) % 12 - 6)



# ---------------------------------------------------------------------------------------------------------------
# Forcing: ERA5 waves and wind (CDS point time series), satellite sea level (Copernicus Marine)  (notebook 06, v0.7.0)
# ---------------------------------------------------------------------------------------------------------------
ERA5_TS_DATASET = "reanalysis-era5-single-levels-timeseries"
ERA5_TS_VARS = ["10m_u_component_of_wind", "10m_v_component_of_wind",
                "significant_height_of_combined_wind_waves_and_swell", "mean_wave_period", "mean_wave_direction"]
ERA5_ALIASES = {"10m_u_component_of_wind": "u10", "10m_v_component_of_wind": "v10",
                "significant_height_of_combined_wind_waves_and_swell": "swh", "mean_wave_period": "mwp",
                "mean_wave_direction": "mwd"}
SLA_MONTHLY_ID = "cmems_obs-sl_glo_phy-ssh_my_allsat-l4-duacs-0.125deg_P1M-m"
CARIB_BBOX = (-93.0, 5.0, -56.0, 30.0)     # W, S, E, N


def offshore_point(lon, lat, normal_az, dist_km):
    """Point dist_km from (lon, lat) along the seaward normal (azimuth, degrees clockwise from north)."""
    a = math.radians(normal_az)
    dlat = dist_km * math.cos(a) / 111.2
    dlon = dist_km * math.sin(a) / (111.2 * math.cos(math.radians(lat)))
    return lon + dlon, lat + dlat


def cds_era5_point(client, lon, lat, start, end, out_path):
    """Hourly ERA5 wind (0.25 deg) and wave (0.5 deg) series at the grid points nearest (lon, lat), as CSV."""
    req = {"variable": ERA5_TS_VARS, "location": {"longitude": round(float(lon), 3), "latitude": round(float(lat), 3)},
           "date": [f"{start}/{end}"], "data_format": "csv"}
    client.retrieve(ERA5_TS_DATASET, req, out_path)
    return out_path


def read_era5_timeseries(path):
    """Read a CDS time-series download (a CSV, or a zip of one CSV per grid). Returns time-indexed u10, v10, swh,
    mwp, mwd (any missing variable is NaN)."""
    import zipfile, io as _io
    tables = []
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                if name.lower().endswith(".csv"):
                    tables.append(pd.read_csv(_io.BytesIO(z.read(name)), comment="#"))
    else:
        tables.append(pd.read_csv(path, comment="#"))
    out = None
    for d in tables:
        d.columns = [c.strip().lower() for c in d.columns]
        d = d.rename(columns=ERA5_ALIASES)
        tcol = next((c for c in ("valid_time", "datetime", "time", "timestamp", "date") if c in d.columns), None)
        if tcol is None:
            continue
        d["time"] = pd.to_datetime(d[tcol], utc=True)
        keep = [c for c in ("u10", "v10", "swh", "mwp", "mwd") if c in d.columns]
        d = d[["time"] + keep].groupby("time").mean()
        out = d if out is None else out.join(d, how="outer", rsuffix="_dup")
    if out is None:
        raise ValueError(f"no time column found in {path}")
    for c in ("u10", "v10", "swh", "mwp", "mwd"):
        if c not in out:
            out[c] = np.nan
    return out[["u10", "v10", "swh", "mwp", "mwd"]].sort_index()


def cmems_sla_monthly(start, end, out_dir, out_name, bbox=CARIB_BBOX, username=None, password=None):
    """Monthly gridded sea-level anomaly (DUACS, 0.125 deg) over the Caribbean from Copernicus Marine."""
    import copernicusmarine
    w, s_, e, n = bbox
    login = {k: v for k, v in (("username", username), ("password", password)) if v}
    copernicusmarine.subset(dataset_id=SLA_MONTHLY_ID, variables=["sla"], minimum_longitude=w, maximum_longitude=e,
                            minimum_latitude=s_, maximum_latitude=n, start_datetime=start, end_datetime=end,
                            output_directory=out_dir, output_filename=out_name, **login)
    return os.path.join(out_dir, out_name)


def nearest_valid_cell(lats, lons, valid, lat0, lon0, max_km=60.0):
    """Index (i, j) and distance (km) of the nearest grid cell with valid data; (None, None, inf) if none within
    max_km."""
    LA, LO = np.meshgrid(np.asarray(lats, float), np.asarray(lons, float), indexing="ij")
    d = 6371.0 * 2 * np.arcsin(np.sqrt(np.sin(np.radians(LA - lat0) / 2) ** 2 + np.cos(np.radians(lat0))
                                       * np.cos(np.radians(LA)) * np.sin(np.radians(LO - lon0) / 2) ** 2))
    d = np.where(np.asarray(valid, bool), d, np.inf)
    i, j = np.unravel_index(np.argmin(d), d.shape)
    return (int(i), int(j), float(d[i, j])) if d[i, j] <= max_km else (None, None, np.inf)


def wave_wind_monthly(h, normal_az):
    """Monthly means from hourly ERA5: wave height, deep-water wave power P = 0.49 Hs^2 T (kW/m, T = mean wave
    period), shore-normal wave power (P x cos of the angle between the wave direction and the seaward normal,
    onshore only), wind speed and the onshore wind component (+ = blowing from the sea)."""
    d = h.copy()
    d["P"] = 0.49 * d.swh ** 2 * d.mwp
    ang = np.radians(d.mwd - normal_az)                     # mwd: direction waves come FROM
    d["Pn"] = d.P * np.clip(np.cos(ang), 0, None)
    d["wind"] = np.hypot(d.u10, d.v10)
    wfrom = (np.degrees(np.arctan2(-d.u10, -d.v10)) + 360) % 360     # direction the wind blows FROM
    d["wind_on"] = d.wind * np.cos(np.radians(wfrom - normal_az))
    m = d[["swh", "P", "Pn", "wind", "wind_on"]].resample("MS").mean()
    m.index = m.index.tz_convert("UTC") if m.index.tz is not None else m.index.tz_localize("UTC")
    return m


def annual_peak(monthly):
    """Annual harmonic of a monthly series: (month of maximum 1.0-12.99, amplitude, p). NaN if too short."""
    s = monthly.dropna()
    if len(s) < 24:
        return np.nan, np.nan, np.nan
    f = harmonic_fit(decimal_years(s.index + pd.Timedelta(days=14)), s.values, n_harm=1, trend=True)
    return f.month_max1, f.A1, f.p_annual



# ---------------------------------------------------------------------------------------------------------------
# Attribution (notebook 07, v0.8.0)
# ---------------------------------------------------------------------------------------------------------------
def monthly_shoreline(an, beta, min_n=2):
    """Monthly mean glint-corrected shoreline (Otsu) from a 05b anomaly table: the pooled glint correction and the
    per-sensor/orbit offsets removed, optical images only, months with >= min_n images. Returns a Series indexed by
    month start (UTC)."""
    h = an[an.method == "otsu_all"].copy()
    if len(h) < 20:
        return pd.Series(dtype=float)
    h["time"] = pd.to_datetime(h["time"], utc=True)
    ty = decimal_years(h.time)
    y_c = glint_corrected(h.anom.values, h.glint.values, h.sensor.values, beta)
    f, off = harmonic_fit_groups(ty, y_c, h.group.values)
    h["y"] = y_c - h.group.astype(str).map(off).values
    h = h[h.sensor.isin(GLINT_SENSORS)]
    h["month"] = h.time.dt.tz_convert("UTC").dt.tz_localize(None).dt.to_period("M").dt.to_timestamp().dt.tz_localize("UTC")
    g = h.groupby("month").y.agg(["mean", "size"])
    return g.loc[g["size"] >= min_n, "mean"]


def ols(y, X):
    """Least-squares coefficients (no intercept added)."""
    c, *_ = np.linalg.lstsq(np.asarray(X, float), np.asarray(y, float), rcond=None)
    return c


def block_bootstrap_ols(y, X, block=12, n_boot=2000, seed=0):
    """Moving-block bootstrap of OLS coefficients over consecutive rows (months)."""
    rng = np.random.default_rng(seed)
    y, X = np.asarray(y, float), np.asarray(X, float)
    n = len(y)
    starts = np.arange(0, max(n - block + 1, 1))
    k = int(np.ceil(n / block))
    out = np.empty((n_boot, X.shape[1]))
    for b in range(n_boot):
        idx = np.concatenate([np.arange(s0, min(s0 + block, n)) for s0 in rng.choice(starts, k)])[:n]
        out[b] = ols(y[idx], X[idx])
    return out


def zscore(x):
    x = np.asarray(x, float)
    sd = np.nanstd(x)
    return (x - np.nanmean(x)) / sd if sd > 0 else x * 0


def circ_mean_month(m):
    """Circular mean and circular standard deviation (months) of months 1.0-12.99."""
    a = 2 * np.pi * (np.asarray(m, float) - 1) / 12
    a = a[np.isfinite(a)]
    if not len(a):
        return np.nan, np.nan
    C, S = np.cos(a).mean(), np.sin(a).mean()
    R = np.hypot(C, S)
    mean = (np.degrees(np.arctan2(S, C)) % 360) / 30 + 1
    sd = np.sqrt(-2 * np.log(max(R, 1e-9))) * 12 / (2 * np.pi)
    return mean, sd


def quadrant(normal_az):
    """N, E, S or W from the seaward azimuth (sectors centred on the cardinal directions)."""
    a = np.asarray(normal_az, float) % 360
    return np.select([(a >= 315) | (a < 45), a < 135, a < 225], ["N", "E", "S"], default="W")

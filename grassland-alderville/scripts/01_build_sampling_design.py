#!/usr/bin/env python3
"""
01_build_sampling_design.py — Alderville grassland sampling design (core + composite)

WHAT THIS DOES
  1. Reads the KML sampling design (14 single cores + 24 composite plots) and the
     restoration polygons (Alderville_Restoration.geojson, attribute `Restoratio`).
  2. Tags every site with its area (BOS = Black Oak Savanna, PEM = Pemadash),
     its restoration-age bin, and the polygon (unit) it falls in.
  3. Tops up any area x age-bin cell that is below the minimum design:
         >= MIN_CORES single cores  and  >= MIN_COMPOSITES composite plots.
     Added sites are placed at random inside a polygon of that cell, at least
     MIN_SPACING_M from every other site, and flagged site_source = "added_fill".
  4. Writes the four corner sub-sample locations for every composite plot
     (composite = 4 corners of a 20 x 20 m plot bulked into one sample).
  5. Gives the added sites mock SOC / BD profiles from the same model as
     build_field_data_from_kml.py. The original 38 sites keep their original
     (also mock) values.

ALL SOC / BD VALUES ARE SIMULATED TEST DATA (data_status = "TEST - simulated"). NOT FOR REPORTING.

Stdlib only. Run from anywhere:  python3 scripts/01_build_sampling_design.py
"""

import csv
import json
import math
import os
import random
import re
import sys
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import build_field_data_from_kml as kml  # noqa: E402  (reuse parser + mock model)

ROOT = os.path.normpath(os.path.join(HERE, ".."))
SOURCE = os.path.join(ROOT, "data", "field", "source")
OUT = os.path.join(ROOT, "data", "field")

KML_PATH = os.path.join(SOURCE, "Alderville_CarbonProject_SamplingSites.kml")
POLY_PATH = os.path.join(ROOT, "data", "boundary", "Alderville_Restoration.geojson")
ORIG_SAMPLES = os.path.join(SOURCE, "core_samples_kml_TEST_simulated.csv")

LOCATIONS_OUT = os.path.join(OUT, "alderville_TEST_site_locations.csv")
SAMPLES_OUT = os.path.join(OUT, "alderville_TEST_simulated_samples.csv")

# Every row of the field sheets carries this label. The soil values are simulated,
# so they are TEST data. When real lab results replace them, change the label too
DATA_STATUS = "TEST - simulated"

# ── Design rules ─────────────────────────────────────────────────────────────
MIN_CORES = 3            # single cores per area x age bin
MIN_COMPOSITES = 2       # composite plots per area x age bin
PLOT_SIDE_M = 20.0       # composite plot = 20 x 20 m (matches KML, area_m2 = 400)
MIN_SPACING_M = 30.0     # added site must be this far from all other sites
SEED = 2026
MONITORING_YEAR = 2026
STRATA_ORDER = ["0_5", "5_10", "10_15", "15_20", "Remnant"]

M_PER_DEG_LAT = 111_132.0


def m_per_deg_lon(lat):
    return 111_320.0 * math.cos(math.radians(lat))


def dist_m(a, b):
    lat = (a[1] + b[1]) / 2
    dx = (a[0] - b[0]) * m_per_deg_lon(lat)
    dy = (a[1] - b[1]) * M_PER_DEG_LAT
    return math.hypot(dx, dy)


def square_corners(lon, lat, side_m):
    """Four corners (SW, SE, NE, NW) of a side_m square centred on lon/lat."""
    h = side_m / 2
    dlon = h / m_per_deg_lon(lat)
    dlat = h / M_PER_DEG_LAT
    return [("SW", lon - dlon, lat - dlat), ("SE", lon + dlon, lat - dlat),
            ("NE", lon + dlon, lat + dlat), ("NW", lon - dlon, lat + dlat)]


# ── Inputs ───────────────────────────────────────────────────────────────────
def kml_composite_corners(kml_path):
    """{core_id: [(corner, lon, lat) x4]} from the KML composite polygons."""
    root = ET.parse(kml_path).getroot()
    doc = root.find(f"{kml.KML_NS}Document")
    out = {}
    for top in doc.findall(f"{kml.KML_NS}Folder"):
        site = kml.site_of(top.find(f"{kml.KML_NS}name").text or "")
        for pm in top.iter(f"{kml.KML_NS}Placemark"):
            coords = pm.find(f".//{kml.KML_NS}Polygon//{kml.KML_NS}coordinates")
            if coords is None:
                continue
            pts = [tuple(map(float, c.split(",")[:2])) for c in coords.text.split()]
            pts = pts[:-1] if pts[0] == pts[-1] else pts      # drop closing vertex
            # Label corners by position, so labels mean the same thing for every plot.
            cx = sum(p[0] for p in pts) / len(pts)
            cy = sum(p[1] for p in pts) / len(pts)
            lab = lambda p: ("N" if p[1] > cy else "S") + ("E" if p[0] > cx else "W")
            corners = sorted(((lab(p), p[0], p[1]) for p in pts),
                             key=lambda c: ["SW", "SE", "NE", "NW"].index(c[0]))
            out[f"{site}-{pm.find(f'{kml.KML_NS}name').text}"] = corners
    return out


def tag_unit(sites, feats):
    """Add polygon Title (unit) and area (BOS/PEM) from the polygon a site falls in."""
    for s in sites:
        s["unit"] = next((f["properties"]["Title"] for f in feats
                          if kml.point_in_polygon(s["longitude"], s["latitude"], f["geometry"])),
                         "outside")
    return sites


def area_of_polygon(f):
    return "PEM" if f["properties"]["Title"] == "Pemadash" else "BOS"


# ── Top-up ───────────────────────────────────────────────────────────────────
def random_point_in(geom, rng, tries=5000):
    pts = geom["coordinates"][0]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    for _ in range(tries):
        x, y = rng.uniform(min(xs), max(xs)), rng.uniform(min(ys), max(ys))
        if kml.point_in_polygon(x, y, geom):
            yield x, y


def place_site(cell_polys, existing, core_type, rng):
    """Random location in one of the cell's polygons, spaced from all sites.
    Composite plots must have all four corners inside the polygon."""
    for f in rng.sample(cell_polys, len(cell_polys)):
        for x, y in random_point_in(f["geometry"], rng):
            if any(dist_m((x, y), e) < MIN_SPACING_M for e in existing):
                continue
            if core_type == "composite" and not all(
                    kml.point_in_polygon(cx, cy, f["geometry"])
                    for _, cx, cy in square_corners(x, y, PLOT_SIDE_M)):
                continue
            return x, y, f["properties"]["Title"]
    return None


def top_up(sites, feats, rng):
    cells = defaultdict(list)                 # (area, stratum) -> polygons
    for f in feats:
        cells[(area_of_polygon(f), f["properties"]["Restoratio"])].append(f)

    existing = [(s["longitude"], s["latitude"]) for s in sites]
    added, shortfalls = [], []
    for (area, stratum) in sorted(cells, key=lambda k: (k[0], STRATA_ORDER.index(k[1]))):
        for core_type, minimum in (("HR", MIN_CORES), ("composite", MIN_COMPOSITES)):
            have = sum(1 for s in sites + added
                       if s["site"] == area and s["stratum"] == stratum
                       and s["core_type"] == core_type)
            for i in range(have, minimum):
                spot = place_site(cells[(area, stratum)], existing, core_type, rng)
                if spot is None:
                    shortfalls.append((area, stratum, core_type))
                    continue
                x, y, unit = spot
                tag = "RA" if core_type == "HR" else "COMP_A"   # A = added (vs KML R1.., COMP_P/U)
                n = sum(1 for a in added if a["site"] == area and a["core_type"] == core_type) + 1
                added.append({
                    "core_id": f"{area}-{tag}{n:02d}" if core_type == "HR" else f"{area}-{tag}_{n:03d}",
                    "site": area, "core_type": core_type, "stratum": stratum,
                    "longitude": x, "latitude": y, "unit": unit,
                    "stratum_source": "within", "site_source": "added_fill",
                })
                existing.append((x, y))
    return added, shortfalls


# ── Main ─────────────────────────────────────────────────────────────────────
def main():
    rng = random.Random(SEED)
    feats = json.load(open(POLY_PATH))["features"]

    sites = kml.assign_strata(kml.collect_sites(KML_PATH), POLY_PATH)
    sites = tag_unit(sites, feats)
    for s in sites:
        s["site_source"] = "kml_design"

    added, shortfalls = top_up(sites, feats, rng)
    all_sites = sorted(sites + added,
                       key=lambda s: (s["site"], STRATA_ORDER.index(s["stratum"]),
                                      s["core_type"], s["core_id"]))

    def sample_type(s):
        return "core" if s["core_type"] == "HR" else "composite"

    # Site locations — one row per core or composite plot
    with open(LOCATIONS_OUT, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["core_id", "longitude", "latitude", "stratum", "monitoring_year",
                    "core_type", "sample_type", "area", "unit", "site_source", "data_status"])
        for s in all_sites:
            w.writerow([s["core_id"], round(s["longitude"], 7), round(s["latitude"], 7),
                        s["stratum"], MONITORING_YEAR, s["core_type"], sample_type(s),
                        s["site"], s["unit"], s["site_source"], DATA_STATUS])

    # composite_corners.csv — the 4 bulked sub-sample points per composite
    kml_corners = kml_composite_corners(KML_PATH)
    corner_rows = []
    for s in all_sites:
        if s["core_type"] != "composite":
            continue
        corners = kml_corners.get(s["core_id"]) or square_corners(
            s["longitude"], s["latitude"], PLOT_SIDE_M)
        for lab, x, y in corners:
            corner_rows.append([s["core_id"], f"{s['core_id']}_{lab}", lab,
                                round(x, 7), round(y, 7)])
    with open(os.path.join(OUT, "composite_corners.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["core_id", "subsample_id", "corner", "longitude", "latitude"])
        w.writerows(corner_rows)

    # Samples — the original simulated rows + simulated rows for the added sites
    with open(ORIG_SAMPLES) as fh:
        orig = list(csv.DictReader(fh))
    new_rows = kml.make_samples(added, random.Random(SEED + 1))
    all_rows = [dict(r, data_status=DATA_STATUS) for r in orig + new_rows]
    with open(SAMPLES_OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["core_id", "depth_top_cm", "depth_bottom_cm",
                                           "soc_g_kg", "bulk_density_g_cm3", "data_status"])
        w.writeheader()
        w.writerows(all_rows)

    # sampling_design.geojson — cores as points, composites as 20 m squares
    feats_out = []
    for s in all_sites:
        props = {k: s[k] for k in ("core_id", "stratum", "core_type", "unit", "site_source")}
        props.update(area=s["site"], sample_type=sample_type(s), data_status=DATA_STATUS)
        if s["core_type"] == "HR":
            geom = {"type": "Point", "coordinates": [s["longitude"], s["latitude"]]}
        else:
            c = kml_corners.get(s["core_id"]) or square_corners(
                s["longitude"], s["latitude"], PLOT_SIDE_M)
            ring = [[x, y] for _, x, y in c]
            geom = {"type": "Polygon", "coordinates": [ring + [ring[0]]]}
        feats_out.append({"type": "Feature", "properties": props, "geometry": geom})
    json.dump({"type": "FeatureCollection", "features": feats_out},
              open(os.path.join(OUT, "sampling_design.geojson"), "w"))

    # Summary table: area x age bin x sample type
    cnt = Counter((s["site"], s["stratum"], sample_type(s), s["site_source"]) for s in all_sites)
    with open(os.path.join(ROOT, "outputs", "sampling_design_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["area", "stratum", "cores_kml", "cores_added",
                    "composites_kml", "composites_added", "cores_total", "composites_total"])
        for area, stratum in sorted({(a, b) for a, b, _, _ in cnt},
                                    key=lambda k: (k[0], STRATA_ORDER.index(k[1]))):
            g = lambda t, src: cnt[(area, stratum, t, src)]
            ck, ca = g("core", "kml_design"), g("core", "added_fill")
            pk, pa = g("composite", "kml_design"), g("composite", "added_fill")
            w.writerow([area, stratum, ck, ca, pk, pa, ck + ca, pk + pa])

    print(f"KML sites: {len(sites)}  added: {len(added)}  total: {len(all_sites)}")
    print("By sample type:", dict(Counter(sample_type(s) for s in all_sites)))
    print(f"Composite corner sub-samples: {len(corner_rows)}")
    print(f"Simulated (TEST) sample rows: {len(orig)} original + {len(new_rows)} added")
    outside = [s["core_id"] for s in all_sites if s["unit"] == "outside"]
    if outside:
        print("WARNING sites outside all polygons:", outside)
    if shortfalls:
        print("WARNING could not place:", shortfalls)


if __name__ == "__main__":
    main()

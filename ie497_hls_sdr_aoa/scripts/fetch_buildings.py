#!/usr/bin/env python3
"""
fetch_buildings.py - Collect building footprints for the SIL simulation from
OpenStreetMap via the Overpass API.

For a receiver position and simulation radius, queries the Overpass API for every
building footprint (way with a building=* tag) inside that radius, projects the
WGS84 footprints into the receiver's local 2D frame used by the C++ ray tracer
(origin = receiver, +x east, +y true north, meters), and writes a serialized
.buildings file that src/buildings.cpp's load_buildings() reads.

Serialized schema (one building per line):
    <way_id> | <height_m> | x0,y0,x1,y1,...,xN,yN | <tags...>
where (x,y) vertices are receiver-local meters and height_m is the OSM height
(i.e. "20" or "12.5"), or "0" when the tag is absent. Lines starting with '#'
and blank lines are ignored.

Projection is a local equirectangular approximation, which is accurate to well
under a meter over the <=1 km simulation radius.

Overpass truncates results to a max size by default; for dense urban regions the
default maxQueryTime / maxsize should suffice for a ~1 km radius, but see the
Overpass API docs if you need to raise --size.

Stdlib only (urllib), matching the rest of the project's Python tooling.
"""

import argparse
import json
import math
import sys
import urllib.parse
import urllib.request
from pathlib import Path

EARTH_RADIUS_M = 6371008.8

# Overpass requires a recognizable User-Agent (name + contact) so operators can reach the
# author of abusive queries. Generic/UUID agents get rejected or rate-limited.
USER_AGENT = "silsim-student-project (mrodr292@illinois.edu)"


def project(lat0_deg, lon0_deg, lat_deg, lon_deg):
    """Project a WGS84 lat/lon to receiver-local meters (x east, y north)."""
    lat0 = math.radians(lat0_deg)
    lat = math.radians(lat_deg)
    x = (lon_deg - lon0_deg) * EARTH_RADIUS_M * math.cos(lat0) * math.pi / 180.0
    y = (lat - lat0) * EARTH_RADIUS_M
    return x, y


OVERPASS_ENDPOINTS = [
    # Overpass API endpoints, tried in order. Individual mirrors are frequently
    # rate-limited or down, so we fail over across them.
    "https://overpass-api.de/api/interpreter",
    "https://overpass.kumi.systems/api/interpreter",
    "https://maps.mail.ru/osm/tools/overpass/api/interpreter",
]


def overpass_query(bbox):
    """Return raw JSON of all building ways in the bounding box (lat0,lon0,lat1,lon1)."""
    query = f"""
    [out:json][timeout:60];
    way["building"]({bbox[0]:.6f},{bbox[1]:.6f},{bbox[2]:.6f},{bbox[3]:.6f});
    out geom;
    """
    # Overpass expects the raw POST body to be the urlencoded form field `data=...`
    # (including the trailing '=' -- the `data=` prefix is part of the body). Some
    # mirrors reject dict-form urlencode, so we build the body literally.
    body = "data=" + urllib.parse.quote_plus(query)
    last_err = None
    for url in OVERPASS_ENDPOINTS:
        req = urllib.request.Request(
            url, data=body.encode(),
            headers={"User-Agent": "sdr-aoa-sil/1.0 (buildings fetch)",
                     "Content-Type": "application/x-www-form-urlencoded"})
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                return json.load(resp)
        except Exception as e:  # try the next mirror
            last_err = e
            print(f"overpass mirror {url} failed: {e}", file=sys.stderr)
    raise RuntimeError(f"all Overpass mirrors failed; last error: {last_err}")


def building_height(tags):
    """Building height in meters from OSM tags, or 0.0 if unknown."""
    raw = tags.get("height")
    if not raw:
        return 0.0
    try:
        # OSM height allows suffixes like "m" or ranges "10-20"; take the leading number.
        num = raw.split()[0].split("-")[0].rstrip("m")
        return float(num)
    except ValueError:
        return 0.0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lat", type=float, required=True, help="receiver latitude (deg, WGS84)")
    ap.add_argument("--lon", type=float, required=True, help="receiver longitude (deg, WGS84)")
    ap.add_argument("--radius", type=float, default=1000.0,
                    help="simulation radius in meters (default 1000)")
    ap.add_argument("--out", type=Path, required=True, help="output .buildings file path")
    ap.add_argument("--force", action="store_true",
                    help="re-fetch even if the cache file already exists")
    args = ap.parse_args()

    # Cache key on receiver + radius so reruns don't hammer the API.
    cache = args.out.with_suffix(f".{args.lat:.4f}_{args.lon:.4f}_{int(args.radius)}.buildings")
    if cache.exists() and not args.force:
        print(f"cache hit: {cache} (use --force to re-fetch)", file=sys.stderr)
        args.out.write_text(cache.read_text())
        return

    # Bounding box padded to the radius (~0.009 deg lat = 1 km; lon scaled by cos(lat)).
    dlat = args.radius / (math.pi / 180.0 * EARTH_RADIUS_M)
    dlon = dlat / math.cos(math.radians(args.lat))
    bbox = (args.lat - dlat, args.lon - dlon, args.lat + dlat, args.lon + dlon)

    print(f"querying Overpass for buildings within {args.radius:.0f} m of "
          f"({args.lat:.5f}, {args.lon:.5f}) ...", file=sys.stderr)
    data = overpass_query(bbox)

    lines = ["# receiver_local_frame: origin=(lat,lon) x=east y=north meters"]
    n = 0
    for el in data.get("elements", []):
        if el.get("type") != "way" or "geometry" not in el:
            continue
        tags = el.get("tags", {})
        height = building_height(tags)
        geoms = el["geometry"]
        pts = [project(args.lat, args.lon, g["lat"], g["lon"]) for g in geoms]
        poly = ",".join(f"{x:.3f},{y:.3f}" for x, y in pts)
        tagtxt = " ".join(f"{k}={v}" for k, v in sorted(tags.items()) if k in ("building", "height"))
        lines.append(f"{el['id']} | {height:g} | {poly} | {tagtxt}".rstrip(" |"))
        n += 1

    payload = "\n".join(lines) + "\n"
    cache.write_text(payload)
    args.out.write_text(payload)
    print(f"wrote {n} buildings to {cache}")


if __name__ == "__main__":
    sys.exit(main())
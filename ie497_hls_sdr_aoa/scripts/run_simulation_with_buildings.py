#!/usr/bin/env python3
"""
run_simulation_with_buildings.py - Run the SIL simulation with OSM building data.

This script:
1. Fetches building footprints from OpenStreetMap via Overpass API
2. Runs the geographic SIL simulation with those buildings
3. Optionally applies additional processing (reflection, diffraction, etc.)

Usage:
    python scripts/run_simulation_with_buildings.py --lat 41.792 --lon -87.601 --angle 45

The simulation executable must be built first:
    cd ie497_hls_sdr_aoa && mkdir -p build && cd build && cmake .. && cmake --build .
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--lat", type=float, required=True, help="receiver latitude (deg, WGS84)")
    ap.add_argument("--lon", type=float, required=True, help="receiver longitude (deg, WGS84)")
    ap.add_argument("--angle", type=float, required=True, help="baseline azimuth (deg, 0=north, +90=east)")
    
    # Simulation parameters
    ap.add_argument("--radius", type=float, default=1000.0, help="simulation radius (m, default 1000)")
    ap.add_argument("--nrays", type=int, default=4000, help="rays per wavefront (default 4000)")
    ap.add_argument("--duration", type=float, default=0.1, help="IQ duration (s, default 0.1)")
    ap.add_argument("--fs", type=float, default=12.5e6, help="sample rate (Hz, default 12.5M)")
    ap.add_argument("--center", type=float, default=95.5e6, help="center frequency (Hz, default 95.5M)")
    ap.add_argument("--spacing", type=float, default=0.8318, help="antenna spacing (m, default 0.8318)")
    
    # Path parameters
    ap.add_argument("--stations", type=str, 
                    default="data/chicago_fm_station_metadata_erp.csv",
                    help="station metadata CSV (default: data/chicago_fm_station_metadata_erp.csv)")
    ap.add_argument("--buildings-out", type=str,
                    default="data/buildings.osm",
                    help="output buildings file (default: data/buildings.osm)")
    ap.add_argument("--output", type=str,
                    default="output/geographic_sil_capture_with_buildings.iq",
                    help="output IQ file (default: output/geographic_sil_capture_with_buildings.iq)")
    
    # Building fetch parameters
    ap.add_argument("--buildings-radius", type=float, default=1000.0,
                    help="radius for building fetch (m, default matches simulation radius)")
    ap.add_argument("--force-fetch", action="store_true",
                    help="force re-fetching buildings even if cached")

    # Multipath parameters
    ap.add_argument("--receiver-height", type=float, default=1.5,
                    help="receiver antenna height above ground (m, default 1.5)")
    ap.add_argument("--default-building-height", type=float, default=10.0,
                    help="assumed height for OSM buildings without height tag (m, default 10)")
    ap.add_argument("--penetration-loss", type=float, default=5.0,
                    help="wall penetration loss (dB, default 5.0)")
    ap.add_argument("--max-bounces", type=int, default=2,
                    help="maximum reflection bounces per ray (default 2)")
    ap.add_argument("--min-power-ratio", type=float, default=0.01,
                    help="power cutoff as ratio of parent/initial ray power (default 0.01)")
    ap.add_argument("--polarization", choices=["te", "tm"], default="te",
                    help="wall reflection polarization (default te)")

    args = ap.parse_args()

    project_root = Path(__file__).resolve().parent.parent
    stations_path = Path(args.stations)
    if not stations_path.is_absolute():
        stations_path = project_root / stations_path
    buildings_out = Path(args.buildings_out)
    if not buildings_out.is_absolute():
        buildings_out = project_root / buildings_out
    output_path = Path(args.output)
    if not output_path.is_absolute():
        output_path = project_root / output_path

    # Step 1: Fetch buildings from OSM
    print("Step 1: Fetching building footprints from OpenStreetMap...")
    fetch_script = Path(__file__).resolve().parent / "fetch_buildings.py"
    buildings_cmd = [
        sys.executable, str(fetch_script),
        "--lat", str(args.lat),
        "--lon", str(args.lon),
        "--radius", str(args.buildings_radius),
        "--out", str(buildings_out),
    ]
    if args.force_fetch:
        buildings_cmd.append("--force")

    print(f"  Command: {' '.join(buildings_cmd)}")
    result = subprocess.run(buildings_cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"Building fetch failed: {result.stderr}", file=sys.stderr)
        return 1
    print(f"  {result.stdout.strip()}")

    # Step 2: Run the SIL simulation
    print("\nStep 2: Running geographic SIL simulation...")

    # Check if the simulation executable exists (handle Windows .exe suffix).
    candidates = [
        project_root / "output" / "geographic_sil_simulation.exe",
        project_root / "output" / "geographic_sil_simulation",
        project_root / "build" / "output" / "geographic_sil_simulation.exe",
        project_root / "build" / "output" / "geographic_sil_simulation",
    ]
    sim_exe = next((p for p in candidates if p.exists()), None)
    if sim_exe is None:
        print(
            "Simulation executable not found under output/ or build/output/. "
            "Build the project first with:\n"
            "  cd ie497_hls_sdr_aoa && mkdir -p build && cd build && cmake .. && cmake --build .",
            file=sys.stderr
        )
        return 1

    sim_cmd = [
        str(sim_exe),
        "--lat", str(args.lat),
        "--lon", str(args.lon),
        "--angle", str(args.angle),
        "--stations", str(stations_path),
        "--buildings", str(buildings_out),
        "--output", str(output_path),
        "--radius", str(args.radius),
        "--nrays", str(args.nrays),
        "--duration", str(args.duration),
        "--fs", str(args.fs),
        "--center", str(args.center),
        "--spacing", str(args.spacing),
        "--receiver-height", str(args.receiver_height),
        "--default-building-height", str(args.default_building_height),
        "--penetration-loss", str(args.penetration_loss),
        "--max-bounces", str(args.max_bounces),
        "--min-power-ratio", str(args.min_power_ratio),
        "--polarization", args.polarization,
    ]
    
    print(f"  Command: {' '.join(sim_cmd)}")
    result = subprocess.run(sim_cmd, capture_output=True, text=True)
    print(result.stdout)
    if result.returncode != 0:
        print(f"Simulation failed: {result.stderr}", file=sys.stderr)
        return 1
    
    print(f"\nSimulation complete. Output written to: {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

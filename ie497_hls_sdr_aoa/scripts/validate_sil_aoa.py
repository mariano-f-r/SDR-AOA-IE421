#!/usr/bin/env python3
"""
validate_sil_aoa.py — End-to-end validation of the SIL simulation + AoA estimation pipeline.

This script automates the workflow:
1. Run geographic_sil_simulation with a known receiver position and baseline angle
2. Run test_golden_sil on the generated IQ capture
3. Compare measured AoA against expected values

The goal is to verify that the SIL simulation produces IQ data that the CPU golden
reference can accurately process, validating the entire pipeline from simulation
to estimation.

CONVENTIONS
-----------
- Geographic coordinates: WGS84 latitude/longitude
- Baseline angle: 0° = true north, +90° = east (matches --angle flag convention)
- Array baseline: d = 0.8318 m (fixed by hardware)
- Capture center: 95.5 MHz (Chicago FM band center)
- Sample rate: 12.5 MHz (provisional pin via 19 kHz FM stereo pilot)

USAGE
-----
# Basic validation with default configuration
python scripts/validate_sil_aoa.py

# Custom receiver position and baseline angle
python scripts/validate_sil_aoa.py --lat 41.8746 --lon -87.6301 --angle 0 --output data/sil_test.iq

# Validate with multiple baseline angles to test the sin/cos relationship
python scripts/validate_sil_aoa.py --angle-sweep -60,-30,0,30,60

# Run in "golden" mode: compare measured vs expected AoA for all stations
python scripts/validate_sil_aoa.py --golden --csv-out validation_results.csv
"""

import argparse
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

C = 299_792_458.0  # speed of light, m/s

# Default configuration (Chicago area)
DEFAULT_LAT = 41.8746
DEFAULT_LON = -87.6301
DEFAULT_ANGLE = 0.0
DEFAULT_CENTER = 95.5e6
DEFAULT_FS = 12.5e6
DEFAULT_SPACING = 0.8318
DEFAULT_RADIUS = 1000.0  # meters
DEFAULT_NRAYS = 4000
DEFAULT_DURATION = 0.1


def parse_args():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter
    )
    
    # Receiver configuration
    p.add_argument("--lat", type=float, default=DEFAULT_LAT,
                   help=f"Receiver latitude (default: {DEFAULT_LAT})")
    p.add_argument("--lon", type=float, default=DEFAULT_LON,
                   help=f"Receiver longitude (default: {DEFAULT_LON})")
    p.add_argument("--angle", type=float, default=DEFAULT_ANGLE,
                   help=f"Baseline azimuth (default: {DEFAULT_ANGLE}°)")
    p.add_argument("--angle-sweep", type=str, default=None,
                   help="Comma-separated angles to test (e.g., '-60,-30,0,30,60')")
    
    # SDR configuration
    p.add_argument("--center", type=float, default=DEFAULT_CENTER / 1e6,
                   help=f"RF center frequency in MHz (default: {DEFAULT_CENTER/1e6})")
    p.add_argument("--fs", type=float, default=DEFAULT_FS / 1e6,
                   help=f"Sample rate in MHz (default: {DEFAULT_FS/1e6})")
    p.add_argument("--spacing", type=float, default=DEFAULT_SPACING,
                   help=f"Antenna spacing in m (default: {DEFAULT_SPACING})")
    
    # Simulation configuration
    p.add_argument("--radius", type=float, default=DEFAULT_RADIUS,
                   help=f"Simulation radius in meters (default: {DEFAULT_RADIUS})")
    p.add_argument("--nrays", type=int, default=DEFAULT_NRAYS,
                   help=f"Rays per wavefront (default: {DEFAULT_NRAYS})")
    p.add_argument("--duration", type=float, default=DEFAULT_DURATION,
                   help=f"IQ capture duration in seconds (default: {DEFAULT_DURATION})")
    
    # Output configuration
    p.add_argument("--output", type=str, default=None,
                   help="Output IQ file path (default: auto-generated)")
    p.add_argument("--csv-out", type=str, default=None,
                   help="CSV output for validation results")
    p.add_argument("--verbose", action="store_true",
                   help="Show detailed output from subprocesses")
    
    # Validation modes
    p.add_argument("--golden", action="store_true",
                   help="Run golden reference validation (compare measured vs expected)")
    p.add_argument("--test", action="store_true",
                   help="Run CMake test target instead of manual workflow")
    
    return p.parse_args()


def check_executables():
    """Check that required executables exist."""
    project_root = Path(__file__).parent.parent
    build_dirs = [project_root / name for name in ("build_gpp", "output", "build")]
    build_dir = next(
        (directory for directory in build_dirs
         if (directory / "geographic_sil_simulation.exe").exists()
         and (directory / "test_golden_sil.exe").exists()),
        None,
    )
    if build_dir is None:
        print("ERROR: Missing executables:")
        for directory in build_dirs:
            print(f"  - {directory / 'geographic_sil_simulation.exe'}")
            print(f"  - {directory / 'test_golden_sil.exe'}")
        print("\nBuild the project first:")
        print("  g++ ... -o build_gpp/geographic_sil_simulation.exe")
        sys.exit(1)
    
    return build_dir


def build_sil_command(build_dir, lat, lon, angle, output_file, args):
    """Build the geographic_sil_simulation command."""
    exe = build_dir / "geographic_sil_simulation.exe"
    
    # Use Chicago FM station metadata
    metadata_file = Path(__file__).parent.parent / "data" / "chicago_fm_station_metadata_erp.csv"
    
    cmd = [
        str(exe),
        "--lat", str(lat),
        "--lon", str(lon),
        "--angle", str(angle),
        "--file", str(metadata_file),
        "--stations", str(metadata_file),
        "--output", str(output_file),
        "--radius", str(args.radius),
        "--nrays", str(args.nrays),
        "--duration", str(args.duration),
        "--fs", str(args.fs * 1e6),
        "--center", str(args.center * 1e6),
        "--spacing", str(args.spacing),
    ]
    
    return cmd


def build_golden_command(build_dir, csv_file, iq_file, lat, lon, center_fs, args):
    """Build the test_golden_sil command."""
    exe = build_dir / "test_golden_sil.exe"
    
    cmd = [
        str(exe),
        str(csv_file),
        str(iq_file),
        str(lat),
        str(lon),
        str(center_fs),
        str(args.fs),
        str(args.angle),
    ]
    
    return cmd


def run_command(cmd, verbose=False):
    """Run a command and return (success, output)."""
    try:
        result = subprocess.run(
            cmd,
            shell=False,
            capture_output=True,
            text=True,
            cwd=os.getcwd()
        )
        
        if verbose:
            print(result.stdout)
            if result.stderr:
                print("STDERR:", result.stderr)
        
        return result.returncode == 0, result.stdout, result.stderr
    except Exception as e:
        return False, "", str(e)


def calculate_expected_aoa(bearing_deg, baseline_angle_deg):
    """
    Calculate expected AoA for a station given its bearing and baseline orientation.
    
    The formula is:
        theta = asin(cos(bearing - baseline))  [in radians]
    
    This comes from the horizontal-plane geometry where:
    - theta is the AoA relative to broadside (what the estimator returns)
    - bearing is the true-north bearing to the station
    - baseline is the compass azimuth of the antenna array
    
    At broadside (bearing == baseline), theta = 0°.
    At end-fire (bearing == baseline ± 90°), theta = ±90°.
    """
    angle_diff_rad = math.radians(bearing_deg - baseline_angle_deg)
    sin_theta = math.cos(angle_diff_rad)
    
    # Clamp to valid range
    sin_theta = max(-1.0, min(1.0, sin_theta))
    theta_rad = math.asin(sin_theta)
    
    return math.degrees(theta_rad)


def parse_golden_output(output):
    """
    Parse test_golden_sil output and return a dict of {callsign: (measured, expected, error)}.
    
    Example line:
    WNIJ        89.500      0.22603       8.3295        8.3092        0.0204
    """
    results = {}
    
    for line in output.split('\n'):
        # Skip header lines and empty lines
        if not line.strip() or 'CALLSIGN' in line or '-' * 10 in line:
            continue
        
        parts = line.split()
        if len(parts) >= 6:
            try:
                callsign = parts[0]
                freq_mhz = float(parts[1])
                dphi_rad = float(parts[2])
                measured_deg = float(parts[3])
                expected_deg = float(parts[4])
                error_deg = float(parts[5])
                
                results[callsign] = {
                    'freq_mhz': freq_mhz,
                    'dphi_rad': dphi_rad,
                    'measured_deg': measured_deg,
                    'expected_deg': expected_deg,
                    'error_deg': error_deg,
                }
            except (ValueError, IndexError):
                continue
    
    return results


def summarize_validation(results, output_csv=None):
    """Print and optionally save a summary of the validation results."""
    if not results:
        print("No validation results to summarize.")
        return
    
    errors = [r['error_deg'] for r in results.values()]
    abs_errors = [abs(e) for e in errors]
    
    print("\n" + "=" * 70)
    print("VALIDATION SUMMARY")
    print("=" * 70)
    print(f"Stations tested: {len(results)}")
    print(f"Mean error:      {np.mean(errors):.4f}°")
    print(f"RMSE:            {np.sqrt(np.mean([e**2 for e in errors])):.4f}°")
    print(f"Max abs error:   {np.max(abs_errors):.4f}°")
    print(f"Min abs error:   {np.min(abs_errors):.4f}°")
    print(f"Std error:       {np.std(errors):.4f}°")
    
    # Station-by-station breakdown
    print("\n" + "-" * 70)
    print("STATION-BY-STATION RESULTS")
    print("-" * 70)
    print(f"{'CALLSIGN':<12} {'FREQ(MHz)':>10} {'MEASURED':>10} {'EXPECTED':>10} {'ERROR':>10}")
    print("-" * 70)
    
    for callsign in sorted(results.keys(), key=lambda x: results[x]['freq_mhz']):
        r = results[callsign]
        print(f"{callsign:<12} {r['freq_mhz']:>10.3f} {r['measured_deg']:>10.4f} "
              f"{r['expected_deg']:>10.4f} {r['error_deg']:>10.4f}")
    
    # Save to CSV if requested
    if output_csv:
        import csv
        with open(output_csv, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['callsign', 'freq_mhz', 'measured_deg', 'expected_deg', 'error_deg'])
            for callsign in sorted(results.keys(), key=lambda x: results[x]['freq_mhz']):
                r = results[callsign]
                writer.writerow([callsign, r['freq_mhz'], r['measured_deg'],
                               r['expected_deg'], r['error_deg']])
        print(f"\nResults saved to: {output_csv}")


def main():
    args = parse_args()
    
    # Check executables
    build_dir = check_executables()
    
    # Create output directory if needed
    output_dir = Path(__file__).parent.parent / "output"
    output_dir.mkdir(exist_ok=True)
    
    # Determine output file
    if args.output:
        iq_file = Path(args.output)
    else:
        iq_file = output_dir / f"sil_validation_lat{args.lat:.4f}_lon{args.lon:.4f}_ang{args.angle:.0f}.iq"
    
    print("=" * 70)
    print("SIL AoA Validation Pipeline")
    print("=" * 70)
    print(f"Receiver position: ({args.lat:.4f}°, {args.lon:.4f}°)")
    print(f"Baseline angle:    {args.angle:.1f}°")
    print(f"Output IQ file:    {iq_file}")
    print()
    
    # Handle angle sweep
    if args.angle_sweep:
        angles = [float(a) for a in args.angle_sweep.split(',')]
        print(f"Running angle sweep: {angles}")
        
        all_results = {}
        for angle in angles:
            print(f"\n--- Testing baseline angle: {angle}° ---")
            
            # Step 1: Run SIL simulation
            print("Step 1: Running geographic_sil_simulation...")
            cmd1 = build_sil_command(build_dir, args.lat, args.lon, angle, iq_file, args)
            success, stdout, stderr = run_command(cmd1, args.verbose)
            
            if not success:
                print(f"ERROR: SIL simulation failed")
                if stderr:
                    print(f"  {stderr}")
                continue
            
            print("  [OK] IQ capture generated")
            
            # Step 2: Run golden reference
            print("Step 2: Running test_golden_sil...")
            center_mhz = args.center
            cmd2 = build_golden_command(build_dir, 
                                       Path(__file__).parent.parent / "data" / "chicago_fm_station_metadata_erp.csv",
                                       iq_file, args.lat, args.lon, center_mhz, args)
            success, stdout, stderr = run_command(cmd2, args.verbose)
            
            if not success:
                print(f"ERROR: Golden reference failed")
                if stderr:
                    print(f"  {stderr}")
                continue
            
            # Parse results
            results = parse_golden_output(stdout)
            
            if not results:
                print("  WARNING: No stations processed")
                continue
            
            print(f"  [OK] Processed {len(results)} stations")
            
            # Store results with angle key
            all_results[angle] = results
            
            # Summary for this angle
            errors = [r['error_deg'] for r in results.values()]
            print(f"  RMSE: {np.sqrt(np.mean([e**2 for e in errors])):.4f}°")
        
        # Overall summary
        if all_results:
            print("\n" + "=" * 70)
            print("ANGLE SWEEP SUMMARY")
            print("=" * 70)
            for angle in sorted(all_results.keys()):
                results = all_results[angle]
                errors = [r['error_deg'] for r in results.values()]
                rmse = np.sqrt(np.mean([e**2 for e in errors]))
                print(f"Angle {angle:+6.1f}°: {len(results):3d} stations, RMSE = {rmse:.4f}°")
        
        return
    
    # Single validation run
    print("Step 1: Running geographic_sil_simulation...")
    cmd1 = build_sil_command(build_dir, args.lat, args.lon, args.angle, iq_file, args)
    success, stdout, stderr = run_command(cmd1, args.verbose)
    
    if not success:
        print(f"ERROR: SIL simulation failed")
        if stderr:
            print(f"  {stderr}")
        sys.exit(1)
    
    print("  [OK] IQ capture generated")
    
    if args.test:
        # Run CMake test instead
        print("\nStep 2: Running CMake test target...")
        try:
            result = subprocess.run(
                ["ctest", "-R", "test_golden_sil", "-V"],
                cwd=str(build_dir),
                capture_output=True,
                text=True
            )
            print(result.stdout)
            if result.returncode != 0:
                print(f"Test failed with code {result.returncode}")
                sys.exit(1)
        except Exception as e:
            print(f"ERROR running ctest: {e}")
            sys.exit(1)
    else:
        # Step 2: Run golden reference
        print("Step 2: Running test_golden_sil...")
        center_mhz = args.center
        cmd2 = build_golden_command(build_dir,
                                   Path(__file__).parent.parent / "data" / "chicago_fm_station_metadata_erp.csv",
                                   iq_file, args.lat, args.lon, center_mhz, args)
        success, stdout, stderr = run_command(cmd2, args.verbose)
        
        if not success:
            print(f"ERROR: Golden reference failed")
            if stderr:
                print(f"  {stderr}")
            sys.exit(1)
        
        print()
        print(stdout)
        
        # Parse and summarize
        results = parse_golden_output(stdout)
        
        if args.golden:
            summarize_validation(results, args.csv_out)
        else:
            # Just show the key metrics
            if results:
                errors = [r['error_deg'] for r in results.values()]
                rmse = np.sqrt(np.mean([e**2 for e in errors]))
                print(f"\nValidation complete: {len(results)} stations tested")
                print(f"RMSE: {rmse:.4f}°")


if __name__ == "__main__":
    main()

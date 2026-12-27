# Multipath Ray Tracing Features

This document describes the multipath ray tracing extensions added to the SIL simulation.

## Overview

The SIL simulation now supports several multipath propagation effects:
1. **Reflection** - Rays bouncing off building walls with Fresnel coefficients
2. **Transmission** - Rays penetrating through walls with penetration loss
3. **Blocking** - Buildings blocking direct paths based on height
4. **Knife-edge diffraction** - Diffraction at building edges/corners

## Implementation Details

### Files Added/Modified

- `src/rays.h` - Extended Ray struct with bounce tracking
- `src/rays.cpp` - Original ray tracing code
- `src/rays_extensions.h` - **NEW** - Multipath effects (reflection, transmission, diffraction)
- `src/sil_receiver.h` - Simulation config with multipath parameters
- `src/sil_receiver.cpp` - Multipath ray tracing implementation
- `scripts/run_simulation_with_buildings.py` - **NEW** - Script to run simulation with OSM buildings

### Ray Structure Extension

The `Ray` struct now includes:
```cpp
int bounce_count = 0;        // Number of reflections so far
double power_W_Hz = 0.0;     // Power spectral density for fading checks
```

### Multipath Configuration

The `SilSimulationConfig` now includes:
```cpp
double receiver_height_m = 121.92;   // Receiver antenna height (400 ft)
double penetration_loss_db = 5.0;    // Penetration loss through walls (dB)
int max_bounces = 2;                 // Maximum reflection bounces per ray
double min_power_ratio = 0.01;       // Power cutoff as ratio of parent power
```

### Key Functions

#### 1. Fresnel Reflection Coefficient
```cpp
double fresnel_reflection(double incident_angle_rad, 
                          double rel_permittivity,
                          double conductivity_si, 
                          int polarization);
```
Computes the reflection coefficient based on:
- Incident angle
- Relative permittivity (P.2040 values: concrete ~4-6)
- Conductivity (P.2040 values: concrete ~0.01 S/m)
- Polarization (0 = TE/s, 1 = TM/p)

#### 2. Spawn Reflections
```cpp
std::vector<Ray> spawn_reflections(const Ray& incident, 
                                   const Vec2& hit_point,
                                   const Vec2& wall_normal, 
                                   const Building& wall,
                                   double min_power_ratio, 
                                   int max_bounces);
```
Spawns reflected rays with:
- Reflection direction: R = I - 2*(I·N)*N
- Power reduced by Fresnel coefficient
- Bounce limit enforcement

#### 3. Spawn Transmission
```cpp
std::vector<Ray> spawn_transmission(const Ray& incident,
                                    const Vec2& hit_point,
                                    const Vec2& wall_normal,
                                    const Building& wall,
                                    double penetration_loss_db);
```
Spawns transmitted rays with:
- Continues in same direction
- Power reduced by penetration loss (dB)

#### 4. Building Block Detection
```cpp
bool building_blocks_direct_path(const Building& building,
                                 double receiver_height_m,
                                 const Vec2& rx_pos, 
                                 const Vec2& tx_pos);
```
Checks if a building blocks the direct path based on height.

#### 5. Knife-Edge Diffraction Loss
```cpp
double knife_edge_loss_db(double path_unobstructed_m,
                          double path_over_edge_m,
                          double wavelength_m);
```
Computes diffraction loss using the Diffraction Parameter v (IEEE recommendations).

#### 6. Corner Diffraction
```cpp
std::vector<Ray> spawn_corner_diffraction(const Ray& incident,
                                          const Vec2& corner,
                                          const Vec2& rx_pos,
                                          const SilFmStation& station);
```
Spawns diffracted rays from building corners visible from the receiver.

## OSM Data Fetching

The `scripts/run_simulation_with_buildings.py` script automates:
1. Fetching building footprints from OpenStreetMap via Overpass API
2. Running the SIL simulation with those buildings
3. Applying multipath effects

Usage:
```bash
cd ie497_hls_sdr_aoa/scripts
python run_simulation_with_buildings.py \
    --lat 41.792 --lon -87.601 --angle 45 \
    --radius 1000 --nrays 4000
```

### Building Data Format

Buildings are stored as `.buildings` files with format:
```
# receiver_local_frame: origin=(lat,lon) x=east y=north meters
<way_id> | <height_m> | x0,y0,x1,y1,...,xN,yN | <tags...>
```

## Usage Example

```bash
# 1. Fetch buildings for a location
python scripts/fetch_buildings.py \
    --lat 41.792 --lon -87.601 \
    --radius 1000 \
    --out data/buildings.osm

# 2. Run simulation with buildings
./output/geographic_sil_simulation \
    --lat 41.792 --lon -87.601 --angle 45 \
    --stations data/chicago_fm_station_metadata_erp.csv \
    --buildings data/buildings.osm \
    --output output/capture_with_multipath.iq \
    --radius 1000 --nrays 4000
```

## Power Tracking and Cutoff

The simulation enforces power limits to prevent infinite ray spawning:
- Each reflection/transmission/diffraction reduces power
- Child rays are discarded if power < parent * min_power_ratio
- Bounce limit prevents infinite reflection chains

## Limitations and Future Work

1. **Building geometry** - Simplified to 2D polygons (no vertical structure)
2. **Material properties** - Uses fixed permittivity/conductivity values (can be improved with P.2040 tables)
3. **Multiple scattering** - Limited to single bounces (can increase max_bounces)
4. **Polarization** - Simplified TE/TM model (real materials have more complex behavior)

## References

- ITU-R P.2040 - "Propagation data and prediction methods for the design of terrestrial systems"
- IEEE Trans. Antennas Prop., vol. AP-13, pp. 569-574, July 1965 - Knife-edge diffraction
- Seidel & Rappaport - "Radio frequency propagation via ray tracing for site-specific wireless channel modeling"

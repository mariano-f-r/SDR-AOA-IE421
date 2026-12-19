// plane_waves.h
//
// Part 2 of the geographic SIL simulation: place a plane wave at the edge of the
// simulation radius for each radio station, and generate its parallel rays.
//
// Local frame: origin = receiver, +x = east, +y = true north, +z = up (meters).
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "fm_stations.h"

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;
};
inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
inline Vec3 operator*(double s, Vec3 a) { return {s * a.x, s * a.y, s * a.z}; }
inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(Vec3 a, Vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm(Vec3 a) { return std::sqrt(dot(a, a)); }

// A plane wave arriving at the receiver from one station. Its wavefront is a disk
// of radius `radius_m`, centered on the sphere's edge in the station's direction and
// perpendicular to the propagation direction. Every ray in it is parallel.
struct PlaneWave {
    std::size_t wave_index = 0;   // index into the RadioWave vector
    Vec3 to_source;               // unit vector, receiver -> station
    Vec3 direction;               // unit propagation direction (= -to_source)
    Vec3 center;                  // wavefront disk center = radius_m * to_source
    Vec3 e1, e2;                  // orthonormal basis spanning the wavefront disk
    double radius_m = 0.0;        // simulation radius = wavefront disk radius
    bool source_inside_radius = false;  // station closer than the sim radius: the
                                        // plane-wave-at-the-edge assumption is shaky
};

// One ray of a plane wave. Waveform data and attenuation get attached later.
struct Ray {
    std::size_t wave_index = 0;
    Vec3 origin;                  // launch point on the wavefront disk (m)
    Vec3 direction;               // unit vector
    double power_w = 0.0;         // pre-attenuation share: erp_w / nrays
    double phase_rad = 0.0;       // phase at the launch plane (equal for all rays of a wave)
    double path_m = 0.0;          // distance traveled so far (phase advances 2*pi*path/lambda)
};

// Build one PlaneWave per RadioWave using the station's bearing (true north, deg,
// positive east). `elevation_deg` is the arrival elevation, 0 = horizontal.
std::vector<PlaneWave> make_plane_waves(const std::vector<RadioWave>& waves,
                                        double radius_m, double elevation_deg = 0.0);

// Launch `nrays` parallel rays across the wavefront disk (equal-area sunflower
// pattern). Power is split evenly, so the sum of ray power equals the station's ERP.
std::vector<Ray> generate_rays(const PlaneWave& plane, const RadioWave& wave, long nrays);
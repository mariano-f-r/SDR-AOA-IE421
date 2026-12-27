// rays.h
//
// Wavefront / ray construction for the SIL simulation. Given a transmitter and the receiver
// (the origin), build the set of rays to ray-trace. There are two distinct cases:
//
//   * transmitter OUTSIDE the sim circle: the wavefront is approximated as an ARC tangent to
//     the sim circle at the wavefront's entry point, curving with radius = the distance from
//     the transmitter to that entry point. Rays leave the arc radially (perpendicular to the
//     arc), i.e. diverging from the transmitter, exactly like the real spherical wave. The
//     arc spans the angle the whole sim circle subtends at the transmitter, so its rays can
//     reach anywhere in the scene.
//
//   * transmitter INSIDE the sim circle: no far-field arc applies (there is no wavefront to
//     place at a boundary). The transmitter radiates directly: emit rays uniformly over the
//     full circle so the whole scene is covered.
//
// This is a 2D approximation: every ray lies in the horizontal plane (+x east, +y true north)
// with elevation ignored, so all geometry below is 2D.
//
// Local frame: origin = receiver, +x = east, +y = true north.
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "fm_stations.h"

constexpr double kDefaultReceiverHeightM = 121.92; // 400 ft

// A point or horizontal vector in the local 2D frame (receiver at the origin).
struct Vec2 {
    double x = 0.0, y = 0.0;
};
inline Vec2 operator+(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 operator-(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Vec2 operator*(double s, Vec2 a) { return {s * a.x, s * a.y}; }
inline double dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline double norm(Vec2 a) { return std::sqrt(dot(a, a)); }

// One ray to ray-trace. Geometry, carrier wavelength, and received power are
// assigned when the wavefront is converted into rays.
struct Ray {
    Vec2 origin;                  // launch point (on the arc, or at the transmitter)
    Vec2 direction;               // unit vector
    double power_w = 0.0;         // received power assigned to this coherent ray contribution
    double wavelength_m = 0.0;    // carrier wavelength used to advance phase along this ray
    double phase_rad = 0.0;       // phase at the launch point (equal for all rays of a wave)
    double path_m = 0.0;          // distance traveled so far (phase advances 2*pi*path/lambda)
};

// Propagation state for one station's wavefront at the receiver. All power and
// path-loss decisions are made here, before the ray vector is synthesized.
struct Wavefront {
    SilFmStation station;
    double distance_m = 0.0;
    double free_space_loss_db = 0.0;
    double itm_loss_db = 0.0;
    double received_power_w = 0.0;
    double radio_horizon_m = 0.0;
    bool beyond_radio_horizon = false;
    bool used_itm = false;
};

Wavefront make_wavefront(const SilFmStation& station,
                         double rx_lat_deg, double rx_lon_deg,
                         double receiver_height_m = kDefaultReceiverHeightM);

// Every ray from a prepared wavefront carries that wavefront's attenuated
// received power. Reception-sphere hit selection is performed by the receiver.
std::vector<Ray> rays_on_arc(const Wavefront& wavefront,
                             double rx_lat_deg, double rx_lon_deg,
                             double sim_radius_m, long nrays,
                             double reception_sphere_m);
std::vector<Ray> rays_around_transmitter(const Wavefront& wavefront,
                                         double rx_lat_deg, double rx_lon_deg,
                                         long nrays, double reception_sphere_m);

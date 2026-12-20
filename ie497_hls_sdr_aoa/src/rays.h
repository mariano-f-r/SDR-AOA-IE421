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

// A point or horizontal vector in the local 2D frame (receiver at the origin).
struct Vec2 {
    double x = 0.0, y = 0.0;
};
inline Vec2 operator+(Vec2 a, Vec2 b) { return {a.x + b.x, a.y + b.y}; }
inline Vec2 operator-(Vec2 a, Vec2 b) { return {a.x - b.x, a.y - b.y}; }
inline Vec2 operator*(double s, Vec2 a) { return {s * a.x, s * a.y}; }
inline double dot(Vec2 a, Vec2 b) { return a.x * b.x + a.y * b.y; }
inline double norm(Vec2 a) { return std::sqrt(dot(a, a)); }

// One ray to ray-trace. Waveform data and attenuation get attached later.
struct Ray {
    Vec2 origin;                  // launch point (on the arc, or at the transmitter)
    Vec2 direction;               // unit vector
    double power_w = 0.0;         // pre-attenuation share: erp_w / nrays
    double phase_rad = 0.0;       // phase at the launch point -- common to all rays of a wave
                                  // (no en-route reflections before the sim boundary)
    double path_m = 0.0;          // distance traveled from the initial simulation wavefront (the
                                  // transmitter or the arc); phase advances -2*pi*path/lambda
    int bounce_count = 0;         // number of reflections so far (for bounce limit)
    int transmission_count = 0;   // number of wall transmissions so far
    double power_W_Hz = 0.0;      // power tracking mirror (W/Hz or W, optional)
    bool is_diffracted = false;   // true for single-corner diffracted rays (normalized to full LOS field)
};

// Rays for a transmitter OUTSIDE the sim circle. The wavefront is the ARC tangent to the sim
// circle at the entry point (sim_radius_m from the receiver, on the line toward the station),
// curving with radius = distance from the transmitter to that entry point. Rays leave the arc
// radially (normal to the arc), i.e. each travels straight away from the transmitter. The arc
// spans the angle the full sim circle subtends at the transmitter, so its rays can reach any
// point in the scene.
std::vector<Ray> rays_on_arc(const SilFmStation& station,
                             double rx_lat_deg, double rx_lon_deg,
                             double sim_radius_m, long nrays);

// Rays for a transmitter INSIDE the sim circle. There is no wavefront to place at an edge, so
// the transmitter radiates directly: nrays are emitted uniformly over the full circle, each
// traveling outward from the transmitter, covering the whole scene.
std::vector<Ray> rays_around_transmitter(const SilFmStation& station,
                                         double rx_lat_deg, double rx_lon_deg,
                                         long nrays);

// For multipath propagation extensions (Fresnel reflections, wall transmission, blocking,
// rooftop knife-edge loss, and corner diffraction), include "rays_extensions.h" after
// "buildings.h".

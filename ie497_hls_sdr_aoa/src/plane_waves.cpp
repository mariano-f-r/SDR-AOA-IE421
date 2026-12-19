// plane_waves.cpp
#include "plane_waves.h"

#include <stdexcept>

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kGoldenAngle = 2.39996322972865332;  // pi * (3 - sqrt(5))
}  // namespace

std::vector<PlaneWave> make_plane_waves(const std::vector<RadioWave>& waves,
                                        double radius_m, double elevation_deg) {
    if (!(radius_m > 0.0)) throw std::invalid_argument("radius must be positive");

    const double el = elevation_deg * kPi / 180.0;
    std::vector<PlaneWave> planes;
    planes.reserve(waves.size());

    for (std::size_t i = 0; i < waves.size(); ++i) {
        const double b = waves[i].bearing_deg * kPi / 180.0;  // from north, positive east

        PlaneWave p;
        p.wave_index = i;
        p.radius_m = radius_m;
        p.to_source = {std::sin(b) * std::cos(el), std::cos(b) * std::cos(el), std::sin(el)};
        p.direction = -1.0 * p.to_source;
        p.center = radius_m * p.to_source;
        // e1 is horizontal and perpendicular to to_source for any elevation;
        // e2 completes a right-handed set (e1, e2, to_source).
        p.e1 = {std::cos(b), -std::sin(b), 0.0};
        p.e2 = cross(p.to_source, p.e1);
        p.source_inside_radius = waves[i].distance_m < radius_m;
        planes.push_back(p);
    }
    return planes;
}

std::vector<Ray> generate_rays(const PlaneWave& plane, const RadioWave& wave, long nrays) {
    if (nrays <= 0) throw std::invalid_argument("nrays must be positive");

    std::vector<Ray> rays;
    rays.reserve(static_cast<std::size_t>(nrays));
    const double n = static_cast<double>(nrays);
    for (long i = 0; i < nrays; ++i) {
        const double r = plane.radius_m * std::sqrt((static_cast<double>(i) + 0.5) / n);
        const double th = static_cast<double>(i) * kGoldenAngle;
        Ray ray;
        ray.wave_index = plane.wave_index;
        ray.origin = plane.center + (r * std::cos(th)) * plane.e1 + (r * std::sin(th)) * plane.e2;
        ray.direction = plane.direction;
        ray.power_w = wave.erp_w / n;
        rays.push_back(ray);
    }
    return rays;
}
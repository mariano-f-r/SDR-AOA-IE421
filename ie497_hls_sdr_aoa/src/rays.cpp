// rays.cpp
#include "rays.h"

#include <algorithm>
#include <stdexcept>

namespace {
constexpr double kPi = 3.14159265358979323846;
}  // namespace

std::vector<Ray> rays_on_arc(const SilFmStation& station,
                             double rx_lat_deg, double rx_lon_deg,
                             double sim_radius_m, long nrays) {
    if (!(sim_radius_m > 0.0)) throw std::invalid_argument("sim radius must be positive");
    if (nrays <= 0) throw std::invalid_argument("nrays must be positive");

    const double beta =
        initial_bearing_deg(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon) * kPi / 180.0;
    const double d_s =
        haversine_distance_m(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon);

    // Transmitter position in the local frame (receiver at the origin).
    const Vec2 tx = d_s * Vec2{std::sin(beta), std::cos(beta)};

    // Unit vector from the transmitter toward the receiver, and its horizontal perpendicular.
    const Vec2 to_rx = {-std::sin(beta), -std::cos(beta)};
    const Vec2 per = {std::cos(beta), -std::sin(beta)};

    // Arc radius of curvature = distance from the transmitter to the wavefront entry point
    // (which sits sim_radius_m from the receiver, on the line toward the station).
    const double arc_radius = d_s - sim_radius_m;

    // Let the rays reach any point in the sim circle by spanning the angle the full circle
    // subtends at the transmitter (half-angle = asin(sim_radius / d_s)).
    const double half_span = std::asin(std::clamp(sim_radius_m / d_s, 0.0, 1.0));

    std::vector<Ray> rays;
    rays.reserve(static_cast<std::size_t>(nrays));
    const double n = static_cast<double>(nrays);
    const double power = station.erp_w / n;
    for (long i = 0; i < nrays; ++i) {
        // Uniform sample across the angular span [-half_span, +half_span].
        const double theta = (static_cast<double>(i) + 0.5) / n * (2.0 * half_span) - half_span;
        // Radial unit direction away from the transmitter (perpendicular to the wavefront arc).
        const Vec2 dir = std::cos(theta) * to_rx + std::sin(theta) * per;
        Ray ray;
        ray.origin = tx + arc_radius * dir;  // a point on the wavefront arc
        ray.direction = dir;                 // diverges from the transmitter, into the scene
        ray.power_w = power;
        ray.phase_rad = 0.0;   // common launch phase for all rays of this wave (no en-route reflections)
        // The initial simulation wavefront is the arc, so rays begin with zero simulated path.
        // (The en-route distance before the arc is a common constant we don't model.)
        ray.path_m = 0.0;
        rays.push_back(ray);
    }
    return rays;
}

std::vector<Ray> rays_around_transmitter(const SilFmStation& station,
                                         double rx_lat_deg, double rx_lon_deg,
                                         long nrays) {
    if (nrays <= 0) throw std::invalid_argument("nrays must be positive");

    const double beta =
        initial_bearing_deg(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon) * kPi / 180.0;
    const double d_s =
        haversine_distance_m(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon);

    // Transmitter position in the local frame (receiver at the origin).
    const Vec2 tx = d_s * Vec2{std::sin(beta), std::cos(beta)};

    std::vector<Ray> rays;
    rays.reserve(static_cast<std::size_t>(nrays));
    const double n = static_cast<double>(nrays);
    const double power = station.erp_w / n;
    for (long i = 0; i < nrays; ++i) {
        // Uniformly cover the full circle from the transmitter.
        const double theta = (static_cast<double>(i) + 0.5) / n * 2.0 * kPi;
        const Vec2 dir = {std::sin(theta), std::cos(theta)};
        Ray ray;
        ray.origin = tx;   // the transmitter itself
        ray.direction = dir;
        ray.power_w = power;
        ray.phase_rad = 0.0;  // common launch phase for all rays of this wave
        ray.path_m = 0.0;     // rays start at the transmitter: no distance traveled yet
        rays.push_back(ray);
    }
    return rays;
}

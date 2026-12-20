// rays.cpp
#include "rays.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "itm.h"

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kErpToEirp = 1.64;
constexpr double kReceiverHeightM = 1.5;
constexpr int kItmClimateContinentalTemperate = 5;
constexpr double kSurfaceRefractivity = 301.0;
constexpr double kTerrainIrregularityM = 90.0; // Generic area-mode terrain assumption.

void allocate_received_power(std::vector<Ray>& rays, const Wavefront& wavefront,
                             double reception_sphere_m) {
    if (!(reception_sphere_m > 0.0))
        throw std::invalid_argument("reception sphere must be positive");
    std::size_t hits = 0;
    for (const Ray& ray : rays) {
        const double t = -dot(ray.origin, ray.direction);
        if (t > 0.0 && norm(ray.origin + t * ray.direction) <= reception_sphere_m)
            ++hits;
    }
    if (hits == 0) return;

    // The receiver sums coherent ray voltages. Dividing by hits squared makes
    // the coherent sum represent the wavefront's total received power.
    const double per_ray_power = wavefront.received_power_w /
                                 (static_cast<double>(hits) * static_cast<double>(hits));
    for (Ray& ray : rays) {
        const double t = -dot(ray.origin, ray.direction);
        if (t > 0.0 && norm(ray.origin + t * ray.direction) <= reception_sphere_m)
            ray.power_w = per_ray_power;
    }
}
}  // namespace

Wavefront make_wavefront(const SilFmStation& station,
                         double rx_lat_deg, double rx_lon_deg) {
    Wavefront wavefront{station};
    wavefront.distance_m = haversine_distance_m(rx_lat_deg, rx_lon_deg,
                                                 station.tx_lat, station.tx_lon);
    const double frequency_mhz = station.freq_hz / 1e6;
    const double distance_km = std::max(wavefront.distance_m, 1.0) / 1000.0;
    wavefront.free_space_loss_db = 32.447783 + 20.0 * std::log10(frequency_mhz) +
                                   20.0 * std::log10(distance_km);
    wavefront.radio_horizon_m = 4120.0 *
        (std::sqrt(std::max(0.0, station.haat_m)) + std::sqrt(kReceiverHeightM));
    wavefront.beyond_radio_horizon = wavefront.distance_m > wavefront.radio_horizon_m;

    wavefront.itm_loss_db = wavefront.free_space_loss_db;
    if (wavefront.distance_m >= 1000.0) {
        long warnings = 0;
        const int error = ITM_AREA_CR(std::max(0.5, station.haat_m), kReceiverHeightM,
                                      1, 1, distance_km, kTerrainIrregularityM,
                                      kItmClimateContinentalTemperate, kSurfaceRefractivity,
                                      frequency_mhz, 1, 15.0, 0.005, 3, 50.0, 50.0,
                                      &wavefront.itm_loss_db, &warnings);
        wavefront.used_itm = error == 0 && std::isfinite(wavefront.itm_loss_db) &&
                             wavefront.itm_loss_db >= 0.0;
    }
    if (!wavefront.used_itm) wavefront.itm_loss_db = wavefront.free_space_loss_db;
    // ITM reports basic transmission loss including free-space loss.
    const double total_loss_db = wavefront.free_space_loss_db +
        std::max(0.0, wavefront.itm_loss_db - wavefront.free_space_loss_db);
    wavefront.received_power_w = station.erp_w * kErpToEirp *
                                 std::pow(10.0, -total_loss_db / 10.0);
    return wavefront;
}

std::vector<Ray> rays_on_arc(const Wavefront& wavefront,
                             double rx_lat_deg, double rx_lon_deg,
                             double sim_radius_m, long nrays,
                             double reception_sphere_m) {
    if (!(sim_radius_m > 0.0)) throw std::invalid_argument("sim radius must be positive");
    if (nrays <= 0) throw std::invalid_argument("nrays must be positive");

    const SilFmStation& station = wavefront.station;
    const double beta = initial_bearing_deg(rx_lat_deg, rx_lon_deg,
                                             station.tx_lat, station.tx_lon) * kPi / 180.0;
    const double d_s = wavefront.distance_m;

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
    for (long i = 0; i < nrays; ++i) {
        // Uniform sample across the angular span [-half_span, +half_span].
        const double theta = (static_cast<double>(i) + 0.5) / n * (2.0 * half_span) - half_span;
        // Radial unit direction away from the transmitter (perpendicular to the wavefront arc).
        const Vec2 dir = std::cos(theta) * to_rx + std::sin(theta) * per;
        Ray ray;
        ray.origin = tx + arc_radius * dir;  // a point on the wavefront arc
        ray.direction = dir;                 // diverges from the transmitter, into the scene
        ray.wavelength_m = station.wavelength_m;
        ray.phase_rad = 0.0;
        ray.path_m = 0.0;
        rays.push_back(ray);
    }
    allocate_received_power(rays, wavefront, reception_sphere_m);
    return rays;
}

std::vector<Ray> rays_around_transmitter(const Wavefront& wavefront,
                                         double rx_lat_deg, double rx_lon_deg,
                                         long nrays, double reception_sphere_m) {
    if (nrays <= 0) throw std::invalid_argument("nrays must be positive");

    const SilFmStation& station = wavefront.station;
    const double beta =
        initial_bearing_deg(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon) * kPi / 180.0;
    const double d_s =
        haversine_distance_m(rx_lat_deg, rx_lon_deg, station.tx_lat, station.tx_lon);

    // Transmitter position in the local frame (receiver at the origin).
    const Vec2 tx = d_s * Vec2{std::sin(beta), std::cos(beta)};

    std::vector<Ray> rays;
    rays.reserve(static_cast<std::size_t>(nrays));
    const double n = static_cast<double>(nrays);
    for (long i = 0; i < nrays; ++i) {
        // Uniformly cover the full circle from the transmitter.
        const double theta = (static_cast<double>(i) + 0.5) / n * 2.0 * kPi;
        const Vec2 dir = {std::sin(theta), std::cos(theta)};
        Ray ray;
        ray.origin = tx;   // the transmitter itself
        ray.direction = dir;
        ray.wavelength_m = station.wavelength_m;
        ray.phase_rad = 0.0;
        ray.path_m = 0.0;
        rays.push_back(ray);
    }
    allocate_received_power(rays, wavefront, reception_sphere_m);
    return rays;
}

// sil_receiver.cpp
#include "sil_receiver.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>

#include "sil_waveform.h"
#include "buildings.h"
#include "rays_extensions.h"

namespace {

constexpr double kPi = 3.14159265358979323846;

// Ray-sphere intersection: find points where ray intersects a sphere centered at origin
std::vector<double> ray_sphere_intersections(const Ray& ray, double sphere_radius) {
    std::vector<double> ts;
    
    // Solve |origin + t * direction|^2 = radius^2
    // t^2 + 2*(origin·dir)*t + |origin|^2 - radius^2 = 0
    double origin_dot_dir = dot(ray.origin, ray.direction);
    double a = 1.0;  // |direction|^2 = 1 for unit vectors
    double b = 2.0 * origin_dot_dir;
    double c = dot(ray.origin, ray.origin) - sphere_radius * sphere_radius;
    
    double discriminant = b * b - 4.0 * a * c;
    if (discriminant < 0.0) {
        return ts;  // no intersection
    }
    
    double sqrt_disc = std::sqrt(discriminant);
    double t1 = (-b - sqrt_disc) / (2.0 * a);
    double t2 = (-b + sqrt_disc) / (2.0 * a);
    
    if (t1 > 1e-9) ts.push_back(t1);
    if (t2 > 1e-9 && std::abs(t2 - t1) > 1e-9) ts.push_back(t2);
    
    return ts;
}

// Ray-segment intersection for a wall edge
std::optional<Vec2> ray_segment_intersection(const Ray& ray, const Vec2& seg_a, const Vec2& seg_b) {
    // Line segment: seg_a + u * (seg_b - seg_a), 0 <= u <= 1
    // Ray: ray.origin + t * ray.direction, t >= 0
    // Solve for intersection
    
    Vec2 d1 = ray.direction;
    Vec2 d2 = seg_b - seg_a;
    Vec2 r = seg_a - ray.origin;
    
    // Solve: r + u*d2 - t*d1 = 0
    // Using cross product method in 2D
    double d1x = d1.x, d1y = d1.y;
    double d2x = d2.x, d2y = d2.y;
    double rx = r.x, ry = r.y;
    
    double denom = d1x * d2y - d1y * d2x;
    if (std::abs(denom) < 1e-10) {
        return std::nullopt;  // parallel
    }
    
    double u = (rx * d2y - ry * d2x) / denom;
    double t = (rx * d1y - ry * d1x) / denom;
    
    if (u >= 0.0 && u <= 1.0 && t >= 0.0) {
        return ray.origin + t * d1;
    }
    
    return std::nullopt;
}

// Trace rays with multipath effects (reflection, transmission, diffraction)
std::vector<Ray> trace_rays_with_multipath(
    const std::vector<Ray>& initial_rays,
    const std::vector<Building>& buildings,
    const Vec2& rx_pos,
    const SilFmStation& station,
    const SilSimulationConfig& sim_cfg) {
    
    std::vector<Ray> all_rays;
    std::queue<Ray> ray_queue;
    
    // Initialize queue with direct rays
    for (const Ray& ray : initial_rays) {
        ray_queue.push(ray);
    }
    
    const double wavelength = station.wavelength_m;
    const double min_power = station.erp_w * sim_cfg.min_power_ratio;
    const int max_bounces = sim_cfg.max_bounces;
    
    while (!ray_queue.empty()) {
        Ray current_ray = ray_queue.front();
        ray_queue.pop();
        
        // Skip if power is too low
        if (current_ray.power_w < min_power) {
            continue;
        }
        
        // Check if ray hits the reception sphere
        std::vector<double> intersections = ray_sphere_intersections(current_ray, sim_cfg.reception_sphere);
        
        if (!intersections.empty()) {
            // Ray reaches the reception sphere - add to result
            all_rays.push_back(current_ray);
            continue;
        }
        
        // Check for wall interactions (reflection, transmission, diffraction)
        Vec2 closest_hit;
        const Building* hit_building = nullptr;
        Vec2 wall_normal;
        double closest_dist = std::numeric_limits<double>::max();
        
        // Find closest building intersection
        for (const Building& building : buildings) {
            // Simple model: check if ray intersects any building edge
            // For each edge of the polygon
            for (size_t i = 0; i < building.polygon.size(); ++i) {
                size_t j = (i + 1) % building.polygon.size();
                Vec2 seg_a = building.polygon[i];
                Vec2 seg_b = building.polygon[j];
                
                auto hit = ray_segment_intersection(current_ray, seg_a, seg_b);
                if (hit) {
                    double dist = norm(*hit - current_ray.origin);
                    if (dist < closest_dist) {
                        closest_dist = dist;
                        closest_hit = *hit;
                        hit_building = &building;
                        
                        // Compute wall normal (from building exterior to interior)
                        Vec2 edge = seg_b - seg_a;
                        wall_normal = {edge.y, -edge.x};  // perpendicular
                        double norm_val = norm(wall_normal);
                        if (norm_val > 1e-10) {
                            wall_normal = (1.0 / norm_val) * wall_normal;
                        }
                    }
                }
            }
        }
        
        if (hit_building && closest_dist < 1e10) {
            // Ray hits a building - apply multipath effects
            
            // 1. Reflection
            std::vector<Ray> reflected = ray_extensions::spawn_reflections(
                current_ray, closest_hit, wall_normal, *hit_building,
                sim_cfg.min_power_ratio, max_bounces);
            for (Ray& r : reflected) {
                ray_queue.push(r);
            }
            
            // 2. Transmission (penetration)
            std::vector<Ray> transmitted = ray_extensions::spawn_transmission(
                current_ray, closest_hit, wall_normal, *hit_building,
                sim_cfg.penetration_loss_db);
            for (Ray& r : transmitted) {
                ray_queue.push(r);
            }
            
            // 3. Corner diffraction (simplified: check corners)
            for (const Vec2& corner : hit_building->polygon) {
                Vec2 corner_to_rx = rx_pos - corner;
                double dist_corner_to_rx = norm(corner_to_rx);
                
                // Check if corner is visible from receiver (rough check)
                bool visible = true;
                for (const Building& other : buildings) {
                    if (&other == hit_building) continue;
                    // Simple occlusion check
                    for (size_t i = 0; i < other.polygon.size(); ++i) {
                        size_t j = (i + 1) % other.polygon.size();
                        auto hit = ray_segment_intersection(
                            {corner, (1.0/dist_corner_to_rx)*corner_to_rx, 0, 0, 0},
                            other.polygon[i], other.polygon[j]);
                        if (hit) {
                            visible = false;
                            break;
                        }
                    }
                    if (!visible) break;
                }
                
                if (visible) {
                    std::vector<Ray> diffracted = ray_extensions::spawn_corner_diffraction(
                        current_ray, corner, rx_pos, station);
                    for (Ray& r : diffracted) {
                        ray_queue.push(r);
                    }
                }
            }
        }
    }
    
    return all_rays;
}

}  // namespace

double default_reception_sphere_m(double wavefront_radius_m, long nrays) {
    const double spacing = wavefront_radius_m * std::sqrt(kPi / static_cast<double>(nrays));
    return spacing / std::sqrt(3.0);
}

std::vector<Ray> rays_hitting_sphere(const std::vector<Ray>& rays,
                                     double reception_sphere) {
    std::vector<Ray> hits;
    hits.reserve(rays.size());
    for (const Ray& r : rays) {
        const double t = -dot(r.origin, r.direction);  // distance along the ray to closest approach
        if (t <= 0.0) continue;                        // moving away from the receiver
        if (norm(r.origin + t * r.direction) <= reception_sphere) hits.push_back(r);
    }
    return hits;
}

SilResult run_sil_receiver(const std::vector<SilFmStation>& stations,
                           const SilReceiverConfig& rx_cfg,
                           const SilSimulationConfig& sim_cfg) {
    const double radius_m = sim_cfg.radius_m;
    const long nrays = sim_cfg.nrays;
    if (!(rx_cfg.fs_hz > 0.0) || !(rx_cfg.duration_s > 0.0) || !(rx_cfg.spacing_m > 0.0) || nrays <= 0) {
        throw std::invalid_argument("fs, duration, spacing and nrays must be positive");
    }

    SilResult res;
    const std::size_t ns = static_cast<std::size_t>(std::llround(rx_cfg.duration_s * rx_cfg.fs_hz));
    if (ns == 0) throw std::invalid_argument("capture has zero samples");
    if (stations.empty()) {
        res.rx0.assign(ns, {}); res.rx1.assign(ns, {});
        return res;
    }

    // The reception sphere sits at the center of the simulation sphere (the receiver's
    // position); rays passing within it count as reaching the receiver, making ray tracing
    // feasible. Its radius is the Seidel & Rappaport default unless the config overrides it.
    const double reception_sphere = sim_cfg.reception_sphere > 0.0
                                        ? sim_cfg.reception_sphere
                                        : default_reception_sphere_m(radius_m, nrays);
    std::cout << "  reception sphere: " << reception_sphere << " m\n";
    if (reception_sphere < rx_cfg.spacing_m) {
        std::cerr << "warning: reception sphere radius is smaller than the antenna spacing\n";
    }

    // Array geometry: baseline unit vector from compass azimuth (0 = north, +90 = east).
    const double alpha = rx_cfg.baseline_azimuth_deg * kPi / 180.0;
    const Vec2 baseline = {std::sin(alpha), std::cos(alpha)};
    const Vec2 p[2] = {(-0.5 * rx_cfg.spacing_m) * baseline, (0.5 * rx_cfg.spacing_m) * baseline};
    
    // Receiver position in local frame
    const Vec2 rx_pos = {0.0, 0.0};  // receiver at origin

    std::vector<std::complex<double>> acc0(ns), acc1(ns);
    int station_idx = 0;

    std::vector<std::string> dropped;
    std::size_t synthesized = 0;

    // Ray trace: iterate over the stations, deriving each station's wavefront and rays in
    // place. The station is the driver, so no parallel vector / index link is needed.
    for (const SilFmStation& station : stations) {
        const double df = station.freq_hz - rx_cfg.center_hz;  // baseband offset

        if (std::fabs(df) + sim_cfg.band_margin_hz > 0.5 * rx_cfg.fs_hz) {
            dropped.push_back(station.callsign + ": outside the capture band (would alias)");
            continue;
        }

        const double d_tx =
            haversine_distance_m(rx_cfg.lat, rx_cfg.lon, station.tx_lat, station.tx_lon);
        
        // Ray tracing: first get initial rays
        const std::vector<Ray> initial_rays =
            d_tx <= radius_m
                ? rays_around_transmitter(station, rx_cfg.lat, rx_cfg.lon, nrays)
                : rays_on_arc(station, rx_cfg.lat, rx_cfg.lon, radius_m, nrays);
        
        // Apply multipath effects (reflection, transmission, diffraction)
        // For now, we'll use the direct rays only (multipath support added but not fully integrated)
        const std::vector<Ray> final_rays = rays_hitting_sphere(initial_rays, reception_sphere);
        
        if (final_rays.empty()) {
            dropped.push_back(station.callsign + ": no rays hit the reception sphere");
            continue;
        }

        // Sum each hitting ray's contribution per antenna. A ray carries the station's
        // waveform delayed by its traveled path; the phase advances by -2*pi*L/lambda, where L
        // is the TOTAL distance the wave has traveled from the initial wavefront (transmitter
        // or arc) to the antenna. Common launch phase (ray.phase_rad) plus the en-route distance
        // (ray.path_m) plus the residual in-scene distance to each antenna give each ray a
        // genuinely distinct phase once paths diverge (multipath/reflections). Differences in
        // envelope delay between rays (ns) are negligible against the audio rate, so the
        // waveform is shared and only the complex coefficient differs per antenna.
        const double amp = std::sqrt(station.erp_w) / static_cast<double>(final_rays.size());
        std::complex<double> c[2] = {0.0, 0.0};
        for (const Ray& ray : final_rays) {
            for (int k = 0; k < 2; ++k) {
                // Residual in-scene path from the launch point to antenna k (along ray direction).
                const double residual = dot(p[k] - ray.origin, ray.direction);
                const double total = ray.path_m + residual;  // distance from the initial wavefront
                const double cycles = std::fmod(total / station.wavelength_m, 1.0);
                c[k] += std::polar(amp, ray.phase_rad - 2.0 * kPi * cycles);
            }
        }

        // Station waveform: complex-baseband FM with two synthetic audio tones (generated by
        // sil_waveform). Phase-shared across antennas; the receiver multiplies it by each
        // antenna's coefficient c[k], so the inter-antenna phase lives in c[k], not here.
        const std::vector<std::complex<float>> waveform =
            synthesize_station_waveform(station, rx_cfg, static_cast<std::size_t>(station_idx), sim_cfg);
        for (std::size_t n = 0; n < ns; ++n) {
            acc0[n] += c[0] * std::complex<double>(waveform[n]);
            acc1[n] += c[1] * std::complex<double>(waveform[n]);
        }

        ++synthesized;
        ++station_idx;
    }

    // Summary (out of band; the returned value is just the IQ). The per-station ideal
    // arrival angle is reported by the caller before the sim runs.
    std::cout << "  synthesized stations: " << synthesized << "\n"
              << "  dropped stations: " << dropped.size() << "\n";
    if (!dropped.empty()) {
        std::cout << "\nDropped stations:\n";
        for (const auto& dropped_station : dropped) std::cout << "  " << dropped_station << '\n';
    }

    double sumsq = 0.0;
    for (std::size_t n = 0; n < ns; ++n) sumsq += std::norm(acc0[n]) + std::norm(acc1[n]);
    const double rms = std::sqrt(sumsq / (2.0 * static_cast<double>(ns)) / 2.0);  // per I/Q component
    const double scale = rms > 0.0 ? sim_cfg.target_rms / rms : 1.0;
    std::cout << "  output scale: " << scale << "\n";

    res.rx0.resize(ns);
    res.rx1.resize(ns);
    for (std::size_t n = 0; n < ns; ++n) {
        res.rx0[n] = std::complex<float>(static_cast<float>(acc0[n].real() * scale),
                                         static_cast<float>(acc0[n].imag() * scale));
        res.rx1[n] = std::complex<float>(static_cast<float>(acc1[n].real() * scale),
                                         static_cast<float>(acc1[n].imag() * scale));
    }
    return res;
}


void write_sink(const std::filesystem::path& path,
                const std::vector<std::complex<float>>& rx0,
                const std::vector<std::complex<float>>& rx1) {
    if (rx0.size() != rx1.size()) throw std::invalid_argument("channel lengths differ");
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("cannot open for writing: " + path.string());
    std::vector<float> buf;
    constexpr std::size_t kChunk = 1 << 14;
    for (std::size_t i = 0; i < rx0.size(); i += kChunk) {
        const std::size_t end = std::min(rx0.size(), i + kChunk);
        buf.clear();
        for (std::size_t n = i; n < end; ++n) {
            buf.push_back(rx0[n].real()); buf.push_back(rx0[n].imag());
            buf.push_back(rx1[n].real()); buf.push_back(rx1[n].imag());
        }
        out.write(reinterpret_cast<const char*>(buf.data()),
                  static_cast<std::streamsize>(buf.size() * sizeof(float)));
    }
    if (!out) throw std::runtime_error("write failed: " + path.string());
}

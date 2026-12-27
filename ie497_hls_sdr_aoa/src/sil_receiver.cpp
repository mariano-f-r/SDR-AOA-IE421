// sil_receiver.cpp
#include "sil_receiver.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>

#include "sil_waveform.h"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kBoltzmann = 1.380649e-23;
constexpr double kReferenceTemperatureK = 290.0;

}  // namespace

namespace {
SilResult run_sil_receiver_multipath(const std::vector<SilFmStation>& stations,
                                     const SilReceiverConfig& rx_cfg,
                                     const SilSimulationConfig& sim_cfg,
                                     double reception_sphere);
}  // namespace

double default_reception_sphere_m(double wavefront_radius_m, long nrays) {
    const double spacing = wavefront_radius_m * std::sqrt(kPi / static_cast<double>(nrays));
    return spacing / std::sqrt(3.0);
}

std::vector<std::size_t> rays_hitting_sphere(const std::vector<Ray>& rays,
                                             double reception_sphere) {
    std::vector<std::size_t> hits;
    for (std::size_t i = 0; i < rays.size(); ++i) {
        const Ray& r = rays[i];
        const double t = -dot(r.origin, r.direction);  // distance along the ray to closest approach
        if (t <= 0.0) continue;                        // moving away from the receiver
        if (norm(r.origin + t * r.direction) <= reception_sphere) hits.push_back(i);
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
    if (!sim_cfg.buildings.empty()) {
        return run_sil_receiver_multipath(stations, rx_cfg, sim_cfg, reception_sphere);
    }

    // Array geometry: baseline unit vector from compass azimuth (0 = north, +90 = east).
    const double alpha = rx_cfg.baseline_azimuth_deg * kPi / 180.0;
    const Vec2 baseline = {std::sin(alpha), std::cos(alpha)};
    const Vec2 p[2] = {(-0.5 * rx_cfg.spacing_m) * baseline, (0.5 * rx_cfg.spacing_m) * baseline};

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

        const Wavefront wavefront = make_wavefront(station, rx_cfg.lat, rx_cfg.lon,
                                                   sim_cfg.receiver_height_m);
        // A transmitter inside the scene has no wavefront to place at an edge: radiate it as a
        // point source over the whole circle. A transmitter outside the scene arrives as the
        // tangent-arc wavefront at the sim boundary.
        const std::vector<Ray> rays =
            wavefront.distance_m <= radius_m
                ? rays_around_transmitter(wavefront, rx_cfg.lat, rx_cfg.lon, nrays,
                                          reception_sphere)
                : rays_on_arc(wavefront, rx_cfg.lat, rx_cfg.lon, radius_m, nrays,
                              reception_sphere);
        for (const Ray& ray : rays) {
            const double t = -dot(ray.origin, ray.direction);
            if (t <= 0.0 || norm(ray.origin + t * ray.direction) > reception_sphere ||
                !(ray.power_w > 0.0)) continue;
            SilResult::RayPath path;
            path.callsign = station.callsign;
            path.points = {ray.origin, ray.origin + t * ray.direction};
            path.power_w = ray.power_w;
            res.ray_paths.push_back(std::move(path));
        }
        const bool has_hits = std::any_of(rays.begin(), rays.end(),
                                         [](const Ray& ray) { return ray.power_w > 0.0; });
        if (!has_hits) {
            dropped.push_back(station.callsign + ": no rays hit the reception sphere");
            continue;
        }

        // Sum each hitting ray's contribution per antenna. A ray carries the station's
        // waveform delayed by its path; the carrier phase is -2*pi*L/lambda (L = distance
        // traveled from the launch plane to the antenna). Differences in envelope delay
        // between rays (ns) are negligible against the audio rate, so the waveform is shared
        // and only the complex coefficient differs per antenna. Reflections with long delays
        // will need per-ray delayed waveforms.
        std::cout << "  " << station.callsign << ": " << std::fixed << std::setprecision(1)
                  << "range=" << wavefront.distance_m / 1000.0 << " km, FSPL="
                  << wavefront.free_space_loss_db << " dB, ITM=" << wavefront.itm_loss_db
                  << " dB" << (wavefront.used_itm ? " (area mode)" : " (FSPL fallback)")
                  << ", radio horizon=" << wavefront.radio_horizon_m / 1000.0 << " km"
                  << (wavefront.beyond_radio_horizon ? " (beyond)" : " (LOS range)") << '\n';
        std::complex<double> c[2] = {0.0, 0.0};
        for (const Ray& ray : rays) {
            if (!(ray.power_w > 0.0)) continue;
            // Power and attenuation were assigned during wavefront/ray construction;
            // receiver synthesis uses only the per-ray received power and geometry.
            const double amp = std::sqrt(ray.power_w * 50.0);
            for (int k = 0; k < 2; ++k) {
                const double L = dot(p[k] - ray.origin, ray.direction);
                const double cycles = std::fmod(L / ray.wavelength_m, 1.0);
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

    // Add independent receiver thermal noise after propagation, with kTB and the
    // configured noise figure. A common output scale preserves station ratios and
    // signal-to-noise ratio while keeping IQ values in a useful numeric range.
    if (!std::isfinite(sim_cfg.noise_figure_db) || sim_cfg.noise_figure_db < 0.0)
        throw std::invalid_argument("noise figure must be finite and non-negative");
    if (!std::isfinite(sim_cfg.noise_floor_db) || sim_cfg.noise_floor_db >= 0.0)
        throw std::invalid_argument("noise floor must be finite and negative (dB)");
    if (!std::isfinite(sim_cfg.target_rms) || sim_cfg.target_rms <= 0.0)
        throw std::invalid_argument("target RMS must be finite and positive");
    const double ktb_noise_power_w = kBoltzmann * kReferenceTemperatureK * rx_cfg.fs_hz *
                                     std::pow(10.0, sim_cfg.noise_figure_db / 10.0);
    double sig_sumsq = 0.0;
    for (std::size_t n = 0; n < ns; ++n) sig_sumsq += std::norm(acc0[n]) + std::norm(acc1[n]);
    const double sig_power_w = sig_sumsq / (2.0 * static_cast<double>(ns) * 50.0);
    const double floor_noise_power_w =
        sig_power_w > 0.0 ? sig_power_w * std::pow(10.0, sim_cfg.noise_floor_db / 10.0) : 0.0;
    const double noise_power_w = std::max(ktb_noise_power_w, floor_noise_power_w);
    const double noise_component_std = std::sqrt(noise_power_w * 50.0 / 2.0);
    std::mt19937_64 rng(0x53494c53494dULL);
    std::normal_distribution<double> noise(0.0, noise_component_std);
    std::cout << "  receiver noise: " << std::scientific << noise_power_w
              << " W (floor=" << std::defaultfloat << sim_cfg.noise_floor_db
              << " dB rel signal, kTB=" << std::scientific << ktb_noise_power_w
              << " W, NF=" << std::defaultfloat << sim_cfg.noise_figure_db << " dB)\n";
    for (std::size_t n = 0; n < ns; ++n) {
        acc0[n] += std::complex<double>(noise(rng), noise(rng));
        acc1[n] += std::complex<double>(noise(rng), noise(rng));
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


#include <limits>
#include <map>
#include <queue>

#include "buildings.h"
#include "rays_extensions.h"

namespace {

constexpr double kCornerSkipEpsM = 1e-3;
constexpr int kMaxCornerDiffractionPerStation = 256;

struct WallEdge {
    Vec2 a;
    Vec2 b;
    Vec2 normal;
};

struct PreprocessedBuilding {
    double height_m = 0.0;
    bool used_default_height = false;
    double min_x = 0.0, max_x = 0.0;
    double min_y = 0.0, max_y = 0.0;
    std::vector<WallEdge> edges;
    std::vector<Vec2> corners;
};

struct BuildingScene {
    std::vector<PreprocessedBuilding> buildings;
    std::size_t osm_height_count = 0;
    std::size_t default_height_count = 0;
};

BuildingScene build_scene(const std::vector<Building>& raw_buildings,
                          double default_height_m) {
    BuildingScene scene;
    scene.buildings.reserve(raw_buildings.size());

    for (const Building& b : raw_buildings) {
        if (b.polygon.size() < 3) continue;

        PreprocessedBuilding pb;
        pb.used_default_height = !(b.height_m > 0.0);
        pb.height_m = ray_extensions::effective_building_height(b, default_height_m);
        if (pb.used_default_height) {
            ++scene.default_height_count;
        } else {
            ++scene.osm_height_count;
        }

        pb.min_x = pb.max_x = b.polygon[0].x;
        pb.min_y = pb.max_y = b.polygon[0].y;

        const std::size_t n = b.polygon.size();
        for (std::size_t i = 0; i < n; ++i) {
            const Vec2& p = b.polygon[i];
            pb.min_x = std::min(pb.min_x, p.x);
            pb.max_x = std::max(pb.max_x, p.x);
            pb.min_y = std::min(pb.min_y, p.y);
            pb.max_y = std::max(pb.max_y, p.y);

            const Vec2& q = b.polygon[(i + 1) % n];
            const Vec2 edge = q - p;
            const double len = norm(edge);
            if (len < 1e-6) continue;

            WallEdge we;
            we.a = p;
            we.b = q;
            we.normal = {edge.y / len, -edge.x / len};
            pb.edges.push_back(we);
            pb.corners.push_back(p);
        }

        if (pb.edges.size() >= 3) {
            scene.buildings.push_back(std::move(pb));
        }
    }
    return scene;
}

inline bool ray_hits_aabb(const Vec2& origin, const Vec2& inv_dir,
                          const PreprocessedBuilding& b,
                          double t_min, double t_max) {
    double tx1 = (b.min_x - origin.x) * inv_dir.x;
    double tx2 = (b.max_x - origin.x) * inv_dir.x;
    double tmin = std::max(t_min, std::min(tx1, tx2));
    double tmax = std::min(t_max, std::max(tx1, tx2));
    if (tmax < tmin) return false;

    double ty1 = (b.min_y - origin.y) * inv_dir.y;
    double ty2 = (b.max_y - origin.y) * inv_dir.y;
    tmin = std::max(tmin, std::min(ty1, ty2));
    tmax = std::min(tmax, std::max(ty1, ty2));
    return tmax >= tmin;
}

inline Vec2 safe_inv_dir(const Vec2& dir) {
    constexpr double kInf = std::numeric_limits<double>::infinity();
    return {
        std::fabs(dir.x) > 1e-12 ? 1.0 / dir.x : (dir.x >= 0.0 ? kInf : -kInf),
        std::fabs(dir.y) > 1e-12 ? 1.0 / dir.y : (dir.y >= 0.0 ? kInf : -kInf),
    };
}

inline bool ray_segment_t(const Vec2& origin, const Vec2& dir,
                          const Vec2& seg_a, const Vec2& seg_b,
                          double t_min, double t_max, double& t_out) {
    const Vec2 d2 = seg_b - seg_a;
    const double denom = dir.x * d2.y - dir.y * d2.x;
    if (std::fabs(denom) < 1e-12) return false;

    const Vec2 r = seg_a - origin;
    const double t = (r.x * d2.y - r.y * d2.x) / denom;
    if (t <= t_min || t >= t_max) return false;

    const double u = (r.x * dir.y - r.y * dir.x) / denom;
    if (u < 0.0 || u > 1.0) return false;

    t_out = t;
    return true;
}

inline double los_height_at_dist(double dist_from_rx_m, double d_tx_m,
                                 double rx_height_m, double tx_height_m) {
    if (d_tx_m <= 1e-6) return rx_height_m;
    const double frac = std::clamp(dist_from_rx_m / d_tx_m, 0.0, 1.0);
    return rx_height_m + (tx_height_m - rx_height_m) * frac;
}

bool is_segment_blocked(const BuildingScene& scene,
                        const Vec2& a, const Vec2& b,
                        double d_tx_m, double rx_height_m, double tx_height_m,
                        const PreprocessedBuilding* skip_building = nullptr,
                        const Vec2* skip_point = nullptr,
                        double max_check_dist_m = std::numeric_limits<double>::max()) {
    const Vec2 ab = b - a;
    const double seg_len = norm(ab);
    if (seg_len < 1e-6) return false;

    const Vec2 dir = (1.0 / seg_len) * ab;
    const Vec2 inv_dir = safe_inv_dir(dir);
    const double t_limit = std::min(seg_len - ray_extensions::kWallOffsetM, max_check_dist_m);
    const double t_min = ray_extensions::kWallOffsetM;
    if (t_limit <= t_min) return false;

    for (const PreprocessedBuilding& bld : scene.buildings) {
        if (!ray_hits_aabb(a, inv_dir, bld, t_min, t_limit)) continue;

        for (const WallEdge& edge : bld.edges) {
            if (&bld == skip_building && skip_point != nullptr) {
                if (norm(edge.a - *skip_point) < kCornerSkipEpsM ||
                    norm(edge.b - *skip_point) < kCornerSkipEpsM) {
                    continue;
                }
            }
            double t = 0.0;
            if (ray_segment_t(a, dir, edge.a, edge.b, t_min, t_limit, t)) {
                const Vec2 hit = a + t * dir;
                const double los_h = los_height_at_dist(norm(hit), d_tx_m, rx_height_m, tx_height_m);
                if (bld.height_m > los_h) return true;
            }
        }
    }
    return false;
}

struct MultipathStats {
    std::size_t direct_hits = 0;
    std::size_t reflected_hits = 0;
    std::size_t transmitted_hits = 0;
    std::size_t diffracted_hits = 0;
    std::size_t wall_interactions = 0;
    std::size_t rooftop_grazing_rays = 0;
    std::size_t rooftop_diffracted_rays = 0;
    std::size_t los_fallback_stations = 0;
};

struct MultipathResult {
    std::vector<ray_extensions::MultipathRay> rays;
    MultipathStats stats;
};

MultipathResult trace_rays_with_multipath(
    const std::vector<Ray>& initial_rays,
    const Wavefront& wavefront,
    const BuildingScene& scene,
    const Vec2& rx_pos,
    const Vec2& tx_pos,
    double reception_sphere_m,
    const SilSimulationConfig& sim_cfg) {
    MultipathResult result;
    if (initial_rays.empty()) return result;

    const SilFmStation& station = wavefront.station;
    const double d_tx_m = wavefront.distance_m;
    const double rx_height = sim_cfg.receiver_height_m;
    const double tx_height = station.haat_m > 0.0 ? station.haat_m : rx_height;
    const double wavelength = station.wavelength_m;

    std::size_t ref_hits = 0;
    for (const Ray& r : initial_rays) {
        const double t = -dot(r.origin, r.direction);
        if (t > 0.0 && norm(r.origin + t * r.direction) <= reception_sphere_m) ++ref_hits;
    }
    const double denom_hits = static_cast<double>(std::max<std::size_t>(1, ref_hits));
    const double initial_ray_power = wavefront.received_power_w / (denom_hits * denom_hits);
    const double noise_floor_ratio = std::pow(10.0, sim_cfg.noise_floor_db / 10.0);
    const double global_min_power = initial_ray_power * noise_floor_ratio;
    const double max_scene_dist = 2.5 * sim_cfg.radius_m;

    std::queue<ray_extensions::MultipathRay> ray_queue;
    for (const Ray& r : initial_rays) {
        ray_extensions::MultipathRay mr;
        mr.ray = r;
        mr.ray.power_w = initial_ray_power;
        mr.ray.wavelength_m = wavelength;
        mr.power_W_Hz = initial_ray_power;
        mr.path_points.push_back(r.origin);
        ray_queue.push(mr);
    }

    while (!ray_queue.empty()) {
        ray_extensions::MultipathRay current = ray_queue.front();
        ray_queue.pop();

        if (current.ray.power_w < global_min_power) continue;

        const double t_ca = -dot(current.ray.origin, current.ray.direction);
        const bool hits_sphere =
            t_ca > 0.0 && norm(current.ray.origin + t_ca * current.ray.direction) <= reception_sphere_m;

        const double t_max = hits_sphere ? t_ca : max_scene_dist;
        const double t_min = ray_extensions::kWallOffsetM;
        const Vec2 inv_dir = safe_inv_dir(current.ray.direction);

        double closest_t = t_max;
        const PreprocessedBuilding* hit_building = nullptr;
        Vec2 hit_normal;
        double worst_rooftop_v = -10.0;

        for (const PreprocessedBuilding& bld : scene.buildings) {
            if (!ray_hits_aabb(current.ray.origin, inv_dir, bld, t_min, closest_t)) continue;

            for (const WallEdge& edge : bld.edges) {
                double t = 0.0;
                if (!ray_segment_t(current.ray.origin, current.ray.direction,
                                   edge.a, edge.b, t_min, closest_t, t)) {
                    continue;
                }
                const Vec2 hit_pt = current.ray.origin + t * current.ray.direction;
                const double dist_from_rx = norm(hit_pt);
                const double los_h = los_height_at_dist(dist_from_rx, d_tx_m, rx_height, tx_height);

                if (bld.height_m > los_h) {
                    closest_t = t;
                    hit_building = &bld;
                    hit_normal = edge.normal;
                } else {
                    const double d2 = std::max(dist_from_rx, 1.0);
                    const double d1 = std::max(d_tx_m - dist_from_rx, 1.0);
                    const double h_obs = bld.height_m - los_h;
                    const double v = ray_extensions::rooftop_diffraction_v(h_obs, d1, d2, wavelength);
                    if (v > worst_rooftop_v) worst_rooftop_v = v;
                }
            }
        }

        if (hit_building != nullptr) {
            ++result.stats.wall_interactions;
            const Vec2 hit_point = current.ray.origin + closest_t * current.ray.direction;
            const auto interaction = ray_extensions::spawn_reflection_and_transmission(
                current, hit_point, closest_t, hit_normal,
                station.freq_hz, sim_cfg.penetration_loss_db,
                global_min_power, sim_cfg.polarization);
            for (const auto& child : interaction.children) {
                ray_queue.push(child);
            }
            continue;
        }

        if (hits_sphere) {
            if (worst_rooftop_v > -0.78) {
                const std::complex<double> F =
                    ray_extensions::complex_knife_edge_diffraction(worst_rooftop_v);
                current.ray.power_w *= std::norm(F);
                current.power_W_Hz = current.ray.power_w;
                current.ray.phase_rad += std::arg(F);
                ++result.stats.rooftop_grazing_rays;
                if (current.ray.power_w < global_min_power) continue;
            }

            if (current.bounce_count == 0 && current.transmission_count == 0) {
                ++result.stats.direct_hits;
            } else if (current.bounce_count > 0) {
                ++result.stats.reflected_hits;
            } else {
                ++result.stats.transmitted_hits;
            }
            result.rays.push_back(current);
        }
    }

    std::vector<ray_extensions::MultipathRay> candidate_corners;
    for (const PreprocessedBuilding& bld : scene.buildings) {
        for (const Vec2& corner : bld.corners) {
            const double d_corner_rx = norm(corner - rx_pos);
            if (d_corner_rx < reception_sphere_m * 0.1 || d_corner_rx > sim_cfg.radius_m) {
                continue;
            }
            const double los_h = los_height_at_dist(d_corner_rx, d_tx_m, rx_height, tx_height);
            if (bld.height_m <= los_h) continue;

            const double d1 = norm(corner - tx_pos);
            const double delta_d = std::max(0.0, d1 + d_corner_rx - d_tx_m);
            const double v = std::sqrt(2.0 * delta_d / wavelength);
            const double est_power_frac = std::norm(ray_extensions::complex_knife_edge_diffraction(v));
            if (est_power_frac < noise_floor_ratio) continue;

            if (is_segment_blocked(scene, corner, rx_pos, d_tx_m, rx_height, tx_height, &bld, &corner)) {
                continue;
            }
            if (is_segment_blocked(scene, corner, tx_pos, d_tx_m, rx_height, tx_height,
                                   &bld, &corner, max_scene_dist)) {
                continue;
            }

            const auto spawned = ray_extensions::spawn_corner_diffraction(
                corner, rx_pos, tx_pos, sim_cfg.radius_m, station,
                wavefront.received_power_w, noise_floor_ratio);
            for (const auto& dr : spawned) {
                candidate_corners.push_back(dr);
            }
        }
    }

    if (candidate_corners.size() > static_cast<std::size_t>(kMaxCornerDiffractionPerStation)) {
        std::sort(candidate_corners.begin(), candidate_corners.end(),
                  [](const auto& a, const auto& b) { return a.ray.power_w > b.ray.power_w; });
        candidate_corners.resize(static_cast<std::size_t>(kMaxCornerDiffractionPerStation));
    }

    result.stats.diffracted_hits = candidate_corners.size();
    result.rays.insert(result.rays.end(), candidate_corners.begin(), candidate_corners.end());

    // Over-the-rooftop knife-edge diffraction for direct rays blocked by taller buildings:
    // keeps stations receivable over rooftops (vertical plane) even when 2D horizontal wall
    // chains (e.g. 13-88 walls of 40 m untagged OSM buildings) kill transmitted rays.
    if (result.stats.direct_hits == 0) {
        for (const Ray& r : initial_rays) {
            const double t_ca = -dot(r.origin, r.direction);
            if (t_ca <= 0.0 || norm(r.origin + t_ca * r.direction) > reception_sphere_m) {
                continue;
            }
            const Vec2 inv_dir = safe_inv_dir(r.direction);
            double worst_v = -10.0;
            bool was_blocked = false;
            for (const PreprocessedBuilding& bld : scene.buildings) {
                if (!ray_hits_aabb(r.origin, inv_dir, bld, ray_extensions::kWallOffsetM, t_ca)) {
                    continue;
                }
                for (const WallEdge& edge : bld.edges) {
                    double t = 0.0;
                    if (!ray_segment_t(r.origin, r.direction, edge.a, edge.b,
                                       ray_extensions::kWallOffsetM, t_ca, t)) {
                        continue;
                    }
                    const Vec2 hit_pt = r.origin + t * r.direction;
                    const double dist_from_rx = norm(hit_pt);
                    const double los_h = los_height_at_dist(dist_from_rx, d_tx_m, rx_height, tx_height);
                    const double d2 = std::max(dist_from_rx, 1.0);
                    const double d1 = std::max(d_tx_m - dist_from_rx, 1.0);
                    const double h_obs = bld.height_m - los_h;
                    const double v = ray_extensions::rooftop_diffraction_v(h_obs, d1, d2, wavelength);
                    if (v > worst_v) worst_v = v;
                    if (bld.height_m > los_h) was_blocked = true;
                }
            }
            if (was_blocked && worst_v > -0.78) {
                const std::complex<double> F =
                    ray_extensions::complex_knife_edge_diffraction(worst_v);
                ray_extensions::MultipathRay dr;
                dr.ray = r;
                dr.ray.power_w = initial_ray_power * std::norm(F);
                dr.ray.wavelength_m = wavelength;
                dr.ray.phase_rad += std::arg(F);
                dr.power_W_Hz = dr.ray.power_w;
                dr.bounce_count = 0;
                dr.transmission_count = 0;
                dr.is_diffracted = false;
                dr.path_points = {r.origin, r.origin + t_ca * r.direction};
                if (dr.ray.power_w > 0.0) {
                    result.rays.push_back(dr);
                    ++result.stats.rooftop_diffracted_rays;
                }
            }
        }
    }

    return result;
}

SilResult run_sil_receiver_multipath(const std::vector<SilFmStation>& stations,
                                     const SilReceiverConfig& rx_cfg,
                                     const SilSimulationConfig& sim_cfg,
                                     double reception_sphere) {
    const double radius_m = sim_cfg.radius_m;
    const long nrays = sim_cfg.nrays;
    const std::size_t ns = static_cast<std::size_t>(std::llround(rx_cfg.duration_s * rx_cfg.fs_hz));
    SilResult res;

    const BuildingScene scene = build_scene(sim_cfg.buildings, sim_cfg.default_building_height_m);
    std::cout << "  multipath scene : " << scene.buildings.size() << " buildings ("
              << scene.osm_height_count << " OSM heights, "
              << scene.default_height_count << " defaulted to "
              << sim_cfg.default_building_height_m << " m)\n";
    std::cout << "  multipath params: rx_h=" << sim_cfg.receiver_height_m
              << " m, pen_loss=" << sim_cfg.penetration_loss_db
              << " dB, noise_floor=" << sim_cfg.noise_floor_db
              << " dB (no bounce/transmission limit), pol="
              << (sim_cfg.polarization == 0 ? "TE/s" : "TM/p") << "\n";

    const double alpha = rx_cfg.baseline_azimuth_deg * kPi / 180.0;
    const Vec2 baseline = {std::sin(alpha), std::cos(alpha)};
    const Vec2 p[2] = {(-0.5 * rx_cfg.spacing_m) * baseline, (0.5 * rx_cfg.spacing_m) * baseline};
    const Vec2 rx_pos = {0.0, 0.0};

    std::vector<std::complex<double>> acc0(ns), acc1(ns);
    int station_idx = 0;
    std::vector<std::string> dropped;
    std::size_t synthesized = 0;
    MultipathStats total_stats;

    for (const SilFmStation& station : stations) {
        const double df = station.freq_hz - rx_cfg.center_hz;
        if (std::fabs(df) + sim_cfg.band_margin_hz > 0.5 * rx_cfg.fs_hz) {
            dropped.push_back(station.callsign + ": outside the capture band (would alias)");
            continue;
        }

        const Wavefront wavefront = make_wavefront(station, rx_cfg.lat, rx_cfg.lon,
                                                   sim_cfg.receiver_height_m);
        const std::vector<Ray> rays =
            wavefront.distance_m <= radius_m
                ? rays_around_transmitter(wavefront, rx_cfg.lat, rx_cfg.lon, nrays,
                                          reception_sphere)
                : rays_on_arc(wavefront, rx_cfg.lat, rx_cfg.lon, radius_m, nrays,
                              reception_sphere);

        const double beta =
            initial_bearing_deg(rx_cfg.lat, rx_cfg.lon, station.tx_lat, station.tx_lon) * kPi / 180.0;
        const Vec2 tx_pos = wavefront.distance_m * Vec2{std::sin(beta), std::cos(beta)};
        MultipathResult mp = trace_rays_with_multipath(
            rays, wavefront, scene, rx_pos, tx_pos, reception_sphere, sim_cfg);
        total_stats.direct_hits += mp.stats.direct_hits;
        total_stats.reflected_hits += mp.stats.reflected_hits;
        total_stats.transmitted_hits += mp.stats.transmitted_hits;
        total_stats.diffracted_hits += mp.stats.diffracted_hits;
        total_stats.wall_interactions += mp.stats.wall_interactions;
        total_stats.rooftop_grazing_rays += mp.stats.rooftop_grazing_rays;
        total_stats.rooftop_diffracted_rays += mp.stats.rooftop_diffracted_rays;

        bool used_los_fallback = false;
        if (mp.rays.empty()) {
            // Keep every in-band station visible even when all multipath rays are cut off.
            for (const Ray& r : rays) {
                if (r.power_w > 0.0) {
                    ray_extensions::MultipathRay mr;
                    mr.ray = r;
                    mr.power_W_Hz = r.power_w;
                    const double t = -dot(r.origin, r.direction);
                    if (t > 0.0 && norm(r.origin + t * r.direction) <= reception_sphere) {
                        mr.path_points = {r.origin, r.origin + t * r.direction};
                    }
                    mp.rays.push_back(mr);
                }
            }
            if (!mp.rays.empty()) {
                used_los_fallback = true;
                ++total_stats.los_fallback_stations;
            }
        }

        if (mp.rays.empty()) {
            dropped.push_back(station.callsign + ": no rays hit the reception sphere");
            continue;
        }

        for (const auto& mr : mp.rays) {
            const Ray& ray = mr.ray;
            const double t = -dot(ray.origin, ray.direction);
            if (t <= 0.0 || norm(ray.origin + t * ray.direction) > reception_sphere ||
                !(ray.power_w > 0.0)) continue;
            SilResult::RayPath path;
            path.callsign = station.callsign;
            path.points = mr.path_points;
            if (path.points.empty()) path.points.push_back(ray.origin);
            const Vec2 end = ray.origin + t * ray.direction;
            if (norm(path.points.back() - end) > 0.01) path.points.push_back(end);
            path.reflections = mr.bounce_count;
            path.transmissions = mr.transmission_count;
            path.diffracted = mr.is_diffracted;
            path.power_w = ray.power_w;
            res.ray_paths.push_back(std::move(path));
        }

        // Exact per-ray excess time delay via sparse baseband tapped-delay line (TDL):
        //   r_bb_k(t) = exp(j*2*pi*df*t) * sum_i a_i * exp(-j*2*pi*L_{i,k}/lambda) * env(t - dtau_i)
        // Delaying the unshifted 0 Hz FM envelope avoids linear-interpolation attenuation at
        // large IF offsets while preserving exact frequency-selective comb fading across the channel.
        double L_min = std::numeric_limits<double>::max();
        for (const auto& mr : mp.rays) {
            const Ray& ray = mr.ray;
            if (!(ray.power_w > 0.0)) continue;
            const double L_center = ray.path_m + dot(-1.0 * ray.origin, ray.direction);
            if (L_center < L_min) L_min = L_center;
        }

        const std::size_t max_tap = std::min<std::size_t>(ns > 1 ? ns - 1 : 0, 2000);
        std::map<std::size_t, std::pair<std::complex<double>, std::complex<double>>> taps;
        double sum_p = 0.0, sum_p_tau = 0.0, sum_p_tau2 = 0.0;

        for (const auto& mr : mp.rays) {
            const Ray& ray = mr.ray;
            if (!(ray.power_w > 0.0)) continue;
            const double amp = std::sqrt(ray.power_w * 50.0);
            const double L_center = ray.path_m + dot(-1.0 * ray.origin, ray.direction);
            const double excess_m = std::max(0.0, L_center - L_min);
            const double dtau_s = excess_m / kSpeedOfLight;
            const double d_samp = dtau_s * rx_cfg.fs_hz;

            sum_p += ray.power_w;
            sum_p_tau += ray.power_w * dtau_s;
            sum_p_tau2 += ray.power_w * dtau_s * dtau_s;

            std::size_t idx0 = static_cast<std::size_t>(std::floor(d_samp));
            double frac = d_samp - static_cast<double>(idx0);
            if (idx0 >= max_tap) {
                idx0 = max_tap;
                frac = 0.0;
            }

            std::complex<double> c_ray[2];
            for (int k = 0; k < 2; ++k) {
                const double L = ray.path_m + dot(p[k] - ray.origin, ray.direction);
                const double cycles = std::fmod(L / ray.wavelength_m, 1.0);
                c_ray[k] = std::polar(amp, ray.phase_rad - 2.0 * kPi * cycles);
            }

            const double w0 = 1.0 - frac;
            auto& tap0 = taps[idx0];
            tap0.first += w0 * c_ray[0];
            tap0.second += w0 * c_ray[1];
            if (frac > 1e-12 && idx0 + 1 <= max_tap) {
                auto& tap1 = taps[idx0 + 1];
                tap1.first += frac * c_ray[0];
                tap1.second += frac * c_ray[1];
            }
        }

        const double mean_tau = sum_p > 0.0 ? sum_p_tau / sum_p : 0.0;
        const double rms_spread_s =
            sum_p > 0.0 ? std::sqrt(std::max(0.0, sum_p_tau2 / sum_p - mean_tau * mean_tau)) : 0.0;

        std::cout << "  " << station.callsign << ": d=" << std::fixed << std::setprecision(1)
                  << wavefront.distance_m / 1000.0 << " km, FSPL=" << wavefront.free_space_loss_db
                  << " dB, ITM=" << wavefront.itm_loss_db << " dB ("
                  << (wavefront.used_itm ? "ITM" : "FSPL fallback")
                  << "), horizon=" << wavefront.radio_horizon_m / 1000.0 << " km"
                  << (wavefront.beyond_radio_horizon ? " (beyond)" : " (LOS range)")
                  << ", delay_spread=" << rms_spread_s * 1e9 << " ns"
                  << " (" << taps.size() << " taps)"
                  << (used_los_fallback ? " [LOS fallback]" : "") << '\n';

        const std::vector<std::complex<float>> env =
            synthesize_station_envelope(station, rx_cfg, static_cast<std::size_t>(station_idx), sim_cfg);
        const std::complex<double> lo_step = std::polar(1.0, 2.0 * kPi * df / rx_cfg.fs_hz);
        std::complex<double> lo(1.0, 0.0);
        for (std::size_t n = 0; n < ns; ++n) {
            std::complex<double> s0(0.0, 0.0), s1(0.0, 0.0);
            for (const auto& kv : taps) {
                const std::size_t d = kv.first;
                if (n < d) continue;
                const std::complex<double> e(env[n - d]);
                s0 += kv.second.first * e;
                s1 += kv.second.second * e;
            }
            acc0[n] += s0 * lo;
            acc1[n] += s1 * lo;
            lo *= lo_step;
            if ((n & 4095u) == 4095u) {
                const double mag = std::abs(lo);
                if (mag > 0.0) lo /= mag;  // prevent long-run drift
            }
        }

        ++synthesized;
        ++station_idx;
    }

    std::cout << "  synthesized stations: " << synthesized << "\n"
              << "  dropped stations: " << dropped.size() << "\n"
              << "  multipath rays  : direct=" << total_stats.direct_hits
              << ", reflected=" << total_stats.reflected_hits
              << ", transmitted=" << total_stats.transmitted_hits
              << ", diffracted=" << total_stats.diffracted_hits
              << " (wall_hits=" << total_stats.wall_interactions
              << ", rooftop_grazing=" << total_stats.rooftop_grazing_rays
              << ", rooftop_diffracted=" << total_stats.rooftop_diffracted_rays
              << ", los_fallback_stations=" << total_stats.los_fallback_stations << ")\n";
    if (!dropped.empty()) {
        std::cout << "\nDropped stations:\n";
        for (const auto& dropped_station : dropped) std::cout << "  " << dropped_station << '\n';
    }

    if (!std::isfinite(sim_cfg.noise_figure_db) || sim_cfg.noise_figure_db < 0.0)
        throw std::invalid_argument("noise figure must be finite and non-negative");
    if (!std::isfinite(sim_cfg.noise_floor_db) || sim_cfg.noise_floor_db >= 0.0)
        throw std::invalid_argument("noise floor must be finite and negative (dB)");
    if (!std::isfinite(sim_cfg.target_rms) || sim_cfg.target_rms <= 0.0)
        throw std::invalid_argument("target RMS must be finite and positive");
    const double ktb_noise_power_w = kBoltzmann * kReferenceTemperatureK * rx_cfg.fs_hz *
                                     std::pow(10.0, sim_cfg.noise_figure_db / 10.0);
    double sig_sumsq = 0.0;
    for (std::size_t n = 0; n < ns; ++n) sig_sumsq += std::norm(acc0[n]) + std::norm(acc1[n]);
    const double sig_power_w = sig_sumsq / (2.0 * static_cast<double>(ns) * 50.0);
    const double floor_noise_power_w =
        sig_power_w > 0.0 ? sig_power_w * std::pow(10.0, sim_cfg.noise_floor_db / 10.0) : 0.0;
    const double noise_power_w = std::max(ktb_noise_power_w, floor_noise_power_w);
    const double noise_component_std = std::sqrt(noise_power_w * 50.0 / 2.0);
    std::mt19937_64 rng(0x53494c53494dULL);
    std::normal_distribution<double> noise(0.0, noise_component_std);
    std::cout << "  receiver noise: " << std::scientific << noise_power_w
              << " W (floor=" << std::defaultfloat << sim_cfg.noise_floor_db
              << " dB rel signal, kTB=" << std::scientific << ktb_noise_power_w
              << " W, NF=" << std::defaultfloat << sim_cfg.noise_figure_db << " dB)\n";
    for (std::size_t n = 0; n < ns; ++n) {
        acc0[n] += std::complex<double>(noise(rng), noise(rng));
        acc1[n] += std::complex<double>(noise(rng), noise(rng));
    }

    double sumsq = 0.0;
    for (std::size_t n = 0; n < ns; ++n) sumsq += std::norm(acc0[n]) + std::norm(acc1[n]);
    const double rms = std::sqrt(sumsq / (2.0 * static_cast<double>(ns)) / 2.0);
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

}  // namespace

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

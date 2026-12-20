// sil_receiver.cpp
#include "sil_receiver.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <queue>
#include <stdexcept>

#include "buildings.h"
#include "rays_extensions.h"
#include "sil_waveform.h"

namespace {

constexpr double kPi = 3.14159265358979323846;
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
            if (len < 1e-6) continue;  // skip closing duplicate vertex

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

// Fast slab-method ray vs 2D AABB overlap test for t in [t_min, t_max].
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

// 2D ray-segment intersection returning parametric t along unit vector `dir`.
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

// Check if any blocking building strictly intersects the segment a -> b.
// Optional `skip_building` + `skip_point` skips only edges touching the corner itself,
// so a building can still self-shadow its own back corners.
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
};

struct MultipathResult {
    std::vector<Ray> rays;
    MultipathStats stats;
};

// Trace rays with ITU-R P.2040 Fresnel reflections, wall transmission (with strict
// child <= parent power conservation), height-aware blocking, rooftop knife-edge loss,
// and single-corner complex knife-edge diffraction.
MultipathResult trace_rays_with_multipath(
    const std::vector<Ray>& initial_rays,
    const BuildingScene& scene,
    const Vec2& rx_pos,
    const Vec2& tx_pos,
    double d_tx_m,
    double reception_sphere_m,
    const SilFmStation& station,
    const SilSimulationConfig& sim_cfg) {
    MultipathResult result;
    if (initial_rays.empty()) return result;

    const double rx_height = sim_cfg.receiver_height_m;
    const double tx_height = station.haat_m > 0.0 ? station.haat_m : rx_height;
    const double wavelength = station.wavelength_m;
    const double initial_ray_power = station.erp_w / static_cast<double>(sim_cfg.nrays);
    const double global_min_power = initial_ray_power * sim_cfg.min_power_ratio;
    const double max_scene_dist = 2.5 * sim_cfg.radius_m;

    std::queue<Ray> ray_queue;
    for (Ray ray : initial_rays) {
        ray.power_W_Hz = ray.power_w;
        ray.bounce_count = 0;
        ray.transmission_count = 0;
        ray.is_diffracted = false;
        ray_queue.push(ray);
    }

    while (!ray_queue.empty()) {
        Ray current = ray_queue.front();
        ray_queue.pop();

        if (current.power_w < global_min_power) continue;

        // Distance along ray to closest approach to the reception sphere centered at origin.
        const double t_ca = -dot(current.origin, current.direction);
        const bool hits_sphere =
            t_ca > 0.0 && norm(current.origin + t_ca * current.direction) <= reception_sphere_m;

        // Limit wall search to before the reception sphere if the ray reaches it.
        const double t_max = hits_sphere ? t_ca : max_scene_dist;
        const double t_min = ray_extensions::kWallOffsetM;
        const Vec2 inv_dir = safe_inv_dir(current.direction);

        double closest_t = t_max;
        const PreprocessedBuilding* hit_building = nullptr;
        Vec2 hit_normal;
        double worst_rooftop_v = -10.0;

        for (const PreprocessedBuilding& bld : scene.buildings) {
            if (!ray_hits_aabb(current.origin, inv_dir, bld, t_min, closest_t)) continue;

            for (const WallEdge& edge : bld.edges) {
                double t = 0.0;
                if (!ray_segment_t(current.origin, current.direction,
                                   edge.a, edge.b, t_min, closest_t, t)) {
                    continue;
                }
                const Vec2 hit_pt = current.origin + t * current.direction;
                const double dist_from_rx = norm(hit_pt);
                const double los_h = los_height_at_dist(dist_from_rx, d_tx_m, rx_height, tx_height);

                if (bld.height_m > los_h) {
                    // Blocking wall hit strictly closer than previous hits.
                    closest_t = t;
                    hit_building = &bld;
                    hit_normal = edge.normal;
                } else {
                    // Ray clears the rooftop: track grazing knife-edge parameter v.
                    const double d2 = std::max(dist_from_rx, 1.0);
                    const double d1 = std::max(d_tx_m - dist_from_rx, 1.0);
                    const double h_obs = bld.height_m - los_h;  // <= 0 (clear)
                    const double v = ray_extensions::rooftop_diffraction_v(h_obs, d1, d2, wavelength);
                    if (v > worst_rooftop_v) worst_rooftop_v = v;
                }
            }
        }

        if (hit_building != nullptr) {
            // Spawn reflected + transmitted children with strict parent power conservation.
            ++result.stats.wall_interactions;
            const Vec2 hit_point = current.origin + closest_t * current.direction;
            const auto interaction = ray_extensions::spawn_reflection_and_transmission(
                current, hit_point, closest_t, hit_normal,
                station.freq_hz, sim_cfg.penetration_loss_db,
                sim_cfg.min_power_ratio, global_min_power,
                sim_cfg.max_bounces, sim_cfg.max_transmissions,
                sim_cfg.polarization);
            for (const Ray& child : interaction.children) {
                ray_queue.push(child);
            }
            continue;
        }

        if (hits_sphere) {
            // Apply worst rooftop grazing knife-edge loss if the ray passed close over a roof.
            if (worst_rooftop_v > -0.78) {
                const std::complex<double> F =
                    ray_extensions::complex_knife_edge_diffraction(worst_rooftop_v);
                current.power_w *= std::norm(F);
                current.power_W_Hz = current.power_w;
                current.phase_rad += std::arg(F);
                ++result.stats.rooftop_grazing_rays;
                if (current.power_w < global_min_power) continue;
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

    // Single-corner diffraction: evaluate each unique building corner once per station.
    // Spawn a diffracted ray only if the corner is lit by the station AND visible from rx.
    std::vector<Ray> candidate_corners;
    for (const PreprocessedBuilding& bld : scene.buildings) {
        for (const Vec2& corner : bld.corners) {
            const double d_corner_rx = norm(corner - rx_pos);
            if (d_corner_rx < reception_sphere_m * 0.1 || d_corner_rx > sim_cfg.radius_m) {
                continue;
            }
            const double los_h = los_height_at_dist(d_corner_rx, d_tx_m, rx_height, tx_height);
            if (bld.height_m <= los_h) continue;  // ray clears roof; not a vertical side edge

            // Quick knife-edge power filter before running occlusion checks.
            const double d1 = norm(corner - tx_pos);
            const double delta_d = std::max(0.0, d1 + d_corner_rx - d_tx_m);
            const double v = std::sqrt(2.0 * delta_d / wavelength);
            const double est_power_frac = std::norm(ray_extensions::complex_knife_edge_diffraction(v));
            if (est_power_frac < sim_cfg.min_power_ratio) continue;

            // Corner must be visible from receiver AND lit by the station.
            if (is_segment_blocked(scene, corner, rx_pos, d_tx_m, rx_height, tx_height, &bld, &corner)) {
                continue;
            }
            if (is_segment_blocked(scene, corner, tx_pos, d_tx_m, rx_height, tx_height,
                                   &bld, &corner, max_scene_dist)) {
                continue;
            }

            std::vector<Ray> spawned = ray_extensions::spawn_corner_diffraction(
                corner, rx_pos, tx_pos, sim_cfg.radius_m, station, sim_cfg.min_power_ratio);
            for (const Ray& dr : spawned) {
                candidate_corners.push_back(dr);
            }
        }
    }

    // Keep strongest corners if a very dense urban scene produces more than the cap.
    if (candidate_corners.size() > static_cast<std::size_t>(kMaxCornerDiffractionPerStation)) {
        std::sort(candidate_corners.begin(), candidate_corners.end(),
                  [](const Ray& a, const Ray& b) { return a.power_w > b.power_w; });
        candidate_corners.resize(static_cast<std::size_t>(kMaxCornerDiffractionPerStation));
    }

    result.stats.diffracted_hits = candidate_corners.size();
    result.rays.insert(result.rays.end(), candidate_corners.begin(), candidate_corners.end());
    return result;
}

}  // namespace

double default_reception_sphere_m(double wavefront_radius_m, long nrays) {
    const double spacing = wavefront_radius_m * std::sqrt(kPi / static_cast<double>(nrays));
    return spacing / std::sqrt(3.0);
}

std::vector<std::size_t> rays_hitting_sphere(const std::vector<Ray>& rays,
                                             double reception_sphere) {
    std::vector<std::size_t> hits;
    hits.reserve(rays.size());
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
        res.rx0.assign(ns, {});
        res.rx1.assign(ns, {});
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

    // Preprocess buildings once for all stations.
    const bool use_multipath = !sim_cfg.buildings.empty();
    BuildingScene scene;
    if (use_multipath) {
        scene = build_scene(sim_cfg.buildings, sim_cfg.default_building_height_m);
        std::cout << "  multipath scene : " << scene.buildings.size() << " buildings ("
                  << scene.osm_height_count << " OSM heights, "
                  << scene.default_height_count << " defaulted to "
                  << sim_cfg.default_building_height_m << " m)\n";
        std::cout << "  multipath params: rx_h=" << sim_cfg.receiver_height_m
                  << " m, pen_loss=" << sim_cfg.penetration_loss_db
                  << " dB, max_bounces=" << sim_cfg.max_bounces
                  << ", min_power_ratio=" << sim_cfg.min_power_ratio
                  << ", pol=" << (sim_cfg.polarization == 0 ? "TE/s" : "TM/p") << "\n";
    }

    // Array geometry: baseline unit vector from compass azimuth (0 = north, +90 = east).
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
        const double df = station.freq_hz - rx_cfg.center_hz;  // baseband offset

        if (std::fabs(df) + sim_cfg.band_margin_hz > 0.5 * rx_cfg.fs_hz) {
            dropped.push_back(station.callsign + ": outside the capture band (would alias)");
            continue;
        }

        const double d_tx =
            haversine_distance_m(rx_cfg.lat, rx_cfg.lon, station.tx_lat, station.tx_lon);
        const double beta =
            initial_bearing_deg(rx_cfg.lat, rx_cfg.lon, station.tx_lat, station.tx_lon) * kPi / 180.0;
        const Vec2 tx_pos = d_tx * Vec2{std::sin(beta), std::cos(beta)};

        const std::vector<Ray> initial_rays =
            d_tx <= radius_m
                ? rays_around_transmitter(station, rx_cfg.lat, rx_cfg.lon, nrays)
                : rays_on_arc(station, rx_cfg.lat, rx_cfg.lon, radius_m, nrays);

        // Reference count of unblocked direct rays hitting the reception sphere (normalizes
        // ray-bundle amplitudes cleanly so free space matches sqrt(erp_w) regardless of nrays).
        const std::vector<std::size_t> free_space_hits =
            rays_hitting_sphere(initial_rays, reception_sphere);

        std::vector<Ray> final_rays;
        if (use_multipath) {
            MultipathResult mp = trace_rays_with_multipath(
                initial_rays, scene, rx_pos, tx_pos, d_tx,
                reception_sphere, station, sim_cfg);
            final_rays = std::move(mp.rays);
            total_stats.direct_hits += mp.stats.direct_hits;
            total_stats.reflected_hits += mp.stats.reflected_hits;
            total_stats.transmitted_hits += mp.stats.transmitted_hits;
            total_stats.diffracted_hits += mp.stats.diffracted_hits;
            total_stats.wall_interactions += mp.stats.wall_interactions;
            total_stats.rooftop_grazing_rays += mp.stats.rooftop_grazing_rays;
        } else {
            final_rays.reserve(free_space_hits.size());
            for (std::size_t idx : free_space_hits) {
                final_rays.push_back(initial_rays[idx]);
            }
        }

        if (final_rays.empty()) {
            dropped.push_back(station.callsign + ": no rays hit the reception sphere");
            continue;
        }

        const double ref_hits = static_cast<double>(std::max<std::size_t>(1, free_space_hits.size()));
        const double bundle_scale = std::sqrt(static_cast<double>(nrays)) / ref_hits;

        std::complex<double> c[2] = {0.0, 0.0};
        for (const Ray& ray : final_rays) {
            // Ray-traced rays represent 1/ref_hits of the coherent direct bundle;
            // single-corner diffracted rays already carry the full F(v) * sqrt(erp_w) amplitude.
            const double amp = ray.is_diffracted
                                   ? std::sqrt(std::max(0.0, ray.power_w))
                                   : std::sqrt(std::max(0.0, ray.power_w)) * bundle_scale;
            for (int k = 0; k < 2; ++k) {
                const double residual = dot(p[k] - ray.origin, ray.direction);
                const double total = ray.path_m + residual;
                const double cycles = std::fmod(total / station.wavelength_m, 1.0);
                c[k] += std::polar(amp, ray.phase_rad - 2.0 * kPi * cycles);
            }
        }

        const std::vector<std::complex<float>> waveform =
            synthesize_station_waveform(station, rx_cfg, static_cast<std::size_t>(station_idx), sim_cfg);
        for (std::size_t n = 0; n < ns; ++n) {
            acc0[n] += c[0] * std::complex<double>(waveform[n]);
            acc1[n] += c[1] * std::complex<double>(waveform[n]);
        }

        ++synthesized;
        ++station_idx;
    }

    std::cout << "  synthesized stations: " << synthesized << "\n"
              << "  dropped stations: " << dropped.size() << "\n";
    if (use_multipath) {
        std::cout << "  multipath rays  : direct=" << total_stats.direct_hits
                  << ", reflected=" << total_stats.reflected_hits
                  << ", transmitted=" << total_stats.transmitted_hits
                  << ", diffracted=" << total_stats.diffracted_hits
                  << " (wall_hits=" << total_stats.wall_interactions
                  << ", rooftop_grazing=" << total_stats.rooftop_grazing_rays << ")\n";
    }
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

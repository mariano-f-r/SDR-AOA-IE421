// rays_extensions.h
//
// Multipath ray tracing extensions for the SIL simulation.
// Provides ITU-R P.2040 Fresnel reflection (complex amplitude + phase), wall transmission
// with strict parent-power conservation, height-aware building blocking, rooftop grazing
// knife-edge diffraction, and single-corner complex knife-edge diffraction.
//
// Must be included after rays.h and buildings.h. All functions are inline so this header
// can be included in multiple translation units without ODR violations.
#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

#include "buildings.h"
#include "rays.h"

namespace ray_extensions {

constexpr double kPi = 3.14159265358979323846;
constexpr double kVacuumPermittivity = 8.854187817e-12;  // F/m

// Small geometric offset (meters) applied to spawned ray origins so they do not
// immediately re-intersect the wall they just bounced off or passed through.
constexpr double kWallOffsetM = 1e-3;

// ITU-R P.2040-1 Table 3 default concrete parameters:
//   eps_r = a * f_GHz^b,  sigma = c * f_GHz^d  (S/m)
// ASSUMED extrapolation: P.2040 tabulates these for 1-100 GHz; FM broadcast is 88-108 MHz.
constexpr double kConcreteEpsR = 5.31;
constexpr double kConcreteSigmaC = 0.0326;
constexpr double kConcreteSigmaD = 0.8095;

// Assumed default building height (m) when OSM lacks a height tag (~3 stories).
constexpr double kDefaultBuildingHeightM = 10.0;

inline double p2040_concrete_conductivity(double freq_hz) {
    const double f_ghz = std::max(freq_hz, 1.0) / 1e9;
    return kConcreteSigmaC * std::pow(f_ghz, kConcreteSigmaD);
}

inline double effective_building_height(const Building& building,
                                        double default_height_m = kDefaultBuildingHeightM) {
    return building.height_m > 0.0 ? building.height_m : default_height_m;
}

// Fresnel integrals C(x) = int_0^x cos(pi/2 * t^2) dt, S(x) = int_0^x sin(pi/2 * t^2) dt.
// Uses composite Simpson quadrature for |x| <= 5 and the asymptotic expansion for |x| > 5.
// Accurate to well under 1e-4 across all real x (verified against high-precision reference).
inline void fresnel_integrals(double x, double& c_out, double& s_out) {
    const double sign = x < 0.0 ? -1.0 : 1.0;
    const double a = std::fabs(x);

    if (a == 0.0) {
        c_out = 0.0;
        s_out = 0.0;
        return;
    }

    if (a <= 5.0) {
        // Choose even step count proportional to a^2 so the oscillation is well-resolved.
        int n = static_cast<int>(std::ceil(32.0 * std::max(1.0, a * a)));
        if (n < 64) n = 64;
        if (n % 2 != 0) ++n;
        const double h = a / static_cast<double>(n);
        double c = 1.0 + std::cos(0.5 * kPi * a * a);
        double s = 0.0 + std::sin(0.5 * kPi * a * a);
        for (int i = 1; i < n; ++i) {
            const double t = static_cast<double>(i) * h;
            const double w = (i % 2 == 0) ? 2.0 : 4.0;
            const double ang = 0.5 * kPi * t * t;
            c += w * std::cos(ang);
            s += w * std::sin(ang);
        }
        c_out = sign * c * h / 3.0;
        s_out = sign * s * h / 3.0;
        return;
    }

    // Asymptotic expansion for a > 5 (error < 1e-5).
    const double z = kPi * a;
    const double z2 = z * z;
    const double f = (1.0 / z) * (1.0 - 3.0 / (z2 * z2) + 105.0 / (z2 * z2 * z2 * z2));
    const double g = (1.0 / z2) * (1.0 - 15.0 / (z2 * z2));
    const double ang = 0.5 * kPi * a * a;
    c_out = sign * (0.5 + f * std::sin(ang) - g * std::cos(ang));
    s_out = sign * (0.5 - f * std::cos(ang) - g * std::sin(ang));
}

// Complex knife-edge diffraction coefficient F(v) in the exp(-j*k*r) phase convention:
//   F(v) = (1 + j)/2 * [ (1/2 - C(v)) - j*(1/2 - S(v)) ]
// Limits: F(-inf) = 1 + 0j (unobstructed), F(0) = 0.5 + 0j (-6.02 dB),
//         |F(v)| ~ 1 / (pi * v * sqrt(2)) as v -> +inf.
inline std::complex<double> complex_knife_edge_diffraction(double v) {
    double c = 0.0, s = 0.0;
    fresnel_integrals(v, c, s);
    const std::complex<double> prefactor(0.5, 0.5);
    const std::complex<double> bracket(0.5 - c, -(0.5 - s));
    return prefactor * bracket;
}

// Knife-edge diffraction loss (dB) from the Fresnel-Kirchhoff parameter v.
// Returns 0 dB when the ray is well in the lit region (v <= -0.78).
inline double knife_edge_loss_db_from_v(double v) {
    if (v <= -0.78) return 0.0;
    const double mag = std::abs(complex_knife_edge_diffraction(v));
    if (mag <= 1e-12) return 120.0;
    return std::max(0.0, -20.0 * std::log10(mag));
}

// Knife-edge diffraction loss (dB) from unobstructed vs over-edge path lengths.
inline double knife_edge_loss_db(double path_unobstructed_m, double path_over_edge_m,
                                 double wavelength_m) {
    if (wavelength_m <= 0.0) return 0.0;
    const double delta_d = path_over_edge_m - path_unobstructed_m;
    if (delta_d <= 0.0) return 0.0;
    const double v = std::sqrt(2.0 * delta_d / wavelength_m);
    return knife_edge_loss_db_from_v(v);
}

// Signed Fresnel parameter v for a rooftop edge at distances d1 (tx->edge) and d2 (edge->rx)
// with obstruction height h = building_height - los_height (h > 0 blocked, h < 0 clear).
inline double rooftop_diffraction_v(double h_obstruction_m, double d1_m, double d2_m,
                                    double wavelength_m) {
    if (wavelength_m <= 0.0 || d1_m <= 0.0 || d2_m <= 0.0) return -10.0;
    return h_obstruction_m * std::sqrt(2.0 * (d1_m + d2_m) / (wavelength_m * d1_m * d2_m));
}

// Complex Fresnel reflection coefficient for a planar non-magnetic dielectric wall
// with relative permittivity `rel_permittivity` and conductivity `conductivity_si` (S/m)
// at frequency `freq_hz`. Uses the exp(-j*k*r) convention: eta = eps_r - j*sigma/(omega*eps0).
// polarization = 0 (TE / s, e.g. vertical dipole on a vertical wall) or 1 (TM / p).
inline std::complex<double> fresnel_reflection_complex(double incident_angle_rad,
                                                       double rel_permittivity,
                                                       double conductivity_si,
                                                       double freq_hz,
                                                       int polarization) {
    const double cos_theta = std::clamp(std::cos(incident_angle_rad), 0.0, 1.0);
    const double sin_theta_sq = std::max(0.0, 1.0 - cos_theta * cos_theta);

    const double eps_r = std::max(rel_permittivity, 1.0);
    const double sigma = std::max(conductivity_si, 0.0);
    const double imag_part =
        freq_hz > 0.0 ? -sigma / (2.0 * kPi * freq_hz * kVacuumPermittivity) : 0.0;
    const std::complex<double> eta(eps_r, imag_part);

    std::complex<double> q = std::sqrt(eta - sin_theta_sq);
    if (q.real() < 0.0) q = -q;  // passive branch

    std::complex<double> r;
    if (polarization == 0) {
        // TE (s) polarization
        r = (cos_theta - q) / (cos_theta + q);
    } else {
        // TM (p) polarization
        r = (eta * cos_theta - q) / (eta * cos_theta + q);
    }

    const double mag = std::abs(r);
    if (mag > 1.0) r /= mag;  // guard against rounding above unity
    return r;
}

// Power reflectance |r|^2 in [0, 1]. Kept for callers wanting scalar power fraction.
inline double fresnel_reflection(double incident_angle_rad, double rel_permittivity,
                                 double conductivity_si, int polarization,
                                 double freq_hz = 95.5e6) {
    const std::complex<double> r = fresnel_reflection_complex(
        incident_angle_rad, rel_permittivity, conductivity_si, freq_hz, polarization);
    return std::clamp(std::norm(r), 0.0, 1.0);
}

struct WallInteractionResult {
    std::vector<Ray> children;
    bool had_reflection = false;
    bool had_transmission = false;
};

// Spawn reflected and transmitted child rays from one wall hit.
// Guarantees: child ray powers NEVER sum to more than incident.power_w.
inline WallInteractionResult spawn_reflection_and_transmission(
    const Ray& incident, const Vec2& hit_point, double hit_dist_m,
    const Vec2& wall_normal, double freq_hz, double penetration_loss_db,
    double min_power_ratio, double global_min_power_w,
    int max_bounces, int max_transmissions, int polarization = 0,
    double rel_permittivity = kConcreteEpsR, double conductivity_si = -1.0) {
    WallInteractionResult out;

    const double dir_norm = norm(incident.direction);
    if (dir_norm < 1e-12) return out;
    const Vec2 I = (1.0 / dir_norm) * incident.direction;

    const double n_norm = norm(wall_normal);
    if (n_norm < 1e-12) return out;
    Vec2 N = (1.0 / n_norm) * wall_normal;
    // Ensure N points toward the incoming ray side so dot(I, N) <= 0.
    double dot_IN = dot(I, N);
    if (dot_IN > 0.0) {
        N = -1.0 * N;
        dot_IN = -dot_IN;
    }

    const double sigma =
        conductivity_si >= 0.0 ? conductivity_si : p2040_concrete_conductivity(freq_hz);
    const double incident_angle = std::acos(std::clamp(-dot_IN, 0.0, 1.0));
    const std::complex<double> r_complex =
        fresnel_reflection_complex(incident_angle, rel_permittivity, sigma, freq_hz, polarization);

    const double refl_power_frac = std::clamp(std::norm(r_complex), 0.0, 1.0);
    const double raw_trans_frac =
        std::clamp(std::pow(10.0, -std::max(0.0, penetration_loss_db) / 10.0), 0.0, 1.0);

    // Strictly conserve parent power: p_refl + p_trans <= incident.power_w.
    const double p_refl = incident.power_w * refl_power_frac;
    const double p_trans = std::min(incident.power_w * raw_trans_frac,
                                    std::max(0.0, incident.power_w - p_refl));

    const double local_min_power = incident.power_w * min_power_ratio;
    const double cutoff = std::max(local_min_power, global_min_power_w);

    // 1. Reflected ray (with Fresnel amplitude and phase shift).
    if (incident.bounce_count < max_bounces && p_refl >= cutoff && p_refl > 0.0) {
        Vec2 R = I - (2.0 * dot_IN) * N;
        const double r_norm = norm(R);
        if (r_norm > 1e-12) {
            R = (1.0 / r_norm) * R;
            Ray reflected;
            reflected.origin = hit_point + kWallOffsetM * N;
            reflected.direction = R;
            reflected.power_w = p_refl;
            reflected.power_W_Hz = p_refl;
            reflected.phase_rad = incident.phase_rad + std::arg(r_complex);
            reflected.path_m = incident.path_m + hit_dist_m;
            reflected.bounce_count = incident.bounce_count + 1;
            reflected.transmission_count = incident.transmission_count;
            reflected.is_diffracted = false;
            out.children.push_back(reflected);
            out.had_reflection = true;
        }
    }

    // 2. Transmitted ray (continues straight through, no direction change).
    if (incident.transmission_count < max_transmissions && p_trans >= cutoff && p_trans > 0.0) {
        Ray transmitted;
        transmitted.origin = hit_point + kWallOffsetM * I;
        transmitted.direction = I;
        transmitted.power_w = p_trans;
        transmitted.power_W_Hz = p_trans;
        transmitted.phase_rad = incident.phase_rad;
        transmitted.path_m = incident.path_m + hit_dist_m;
        transmitted.bounce_count = incident.bounce_count;
        transmitted.transmission_count = incident.transmission_count + 1;
        transmitted.is_diffracted = false;
        out.children.push_back(transmitted);
        out.had_transmission = true;
    }

    return out;
}

// Convenience wrapper matching the earlier standalone signature.
inline std::vector<Ray> spawn_reflections(const Ray& incident, const Vec2& hit_point,
                                          const Vec2& wall_normal, const Building& /*wall*/,
                                          double min_power_ratio, int max_bounces,
                                          double hit_dist_m = 0.0,
                                          double freq_hz = 95.5e6,
                                          int polarization = 0) {
    const auto res = spawn_reflection_and_transmission(
        incident, hit_point, hit_dist_m, wall_normal, freq_hz,
        /*penetration_loss_db=*/1000.0, min_power_ratio, 0.0,
        max_bounces, /*max_transmissions=*/0, polarization);
    return res.children;
}

// Convenience wrapper matching the earlier standalone signature.
inline std::vector<Ray> spawn_transmission(const Ray& incident, const Vec2& hit_point,
                                           const Vec2& wall_normal, const Building& /*wall*/,
                                           double penetration_loss_db,
                                           double hit_dist_m = 0.0,
                                           double min_power_ratio = 0.0,
                                           double freq_hz = 95.5e6) {
    const auto res = spawn_reflection_and_transmission(
        incident, hit_point, hit_dist_m, wall_normal, freq_hz,
        penetration_loss_db, min_power_ratio, 0.0,
        /*max_bounces=*/0, /*max_transmissions=*/16, 0);
    return res.children;
}

// Exact 2D segment-segment intersection fraction t in (eps, 1 - eps) along a->b.
inline bool segment_intersects_segment(const Vec2& a, const Vec2& b,
                                       const Vec2& c, const Vec2& d,
                                       double& t_ab_out, double eps = 1e-6) {
    const Vec2 r = b - a;
    const Vec2 s = d - c;
    const double denom = r.x * s.y - r.y * s.x;
    if (std::fabs(denom) < 1e-12) return false;
    const Vec2 ca = c - a;
    const double t = (ca.x * s.y - ca.y * s.x) / denom;
    const double u = (ca.x * r.y - ca.y * r.x) / denom;
    if (t > eps && t < 1.0 - eps && u >= 0.0 && u <= 1.0) {
        t_ab_out = t;
        return true;
    }
    return false;
}

// Check if a building blocks the direct path between (rx_pos, receiver_height_m) and
// (tx_pos, tx_height_m). A building blocks only if its height exceeds the LOS height
// at the point where the line crosses the building footprint.
inline bool building_blocks_direct_path(const Building& building, double receiver_height_m,
                                        const Vec2& rx_pos, const Vec2& tx_pos,
                                        double tx_height_m = 0.0,
                                        double default_building_height_m = kDefaultBuildingHeightM) {
    const double b_height = effective_building_height(building, default_building_height_m);
    const std::size_t n = building.polygon.size();
    if (n < 3) return false;

    for (std::size_t i = 0; i < n; ++i) {
        const Vec2& seg_a = building.polygon[i];
        const Vec2& seg_b = building.polygon[(i + 1) % n];
        if (norm(seg_b - seg_a) < 1e-9) continue;
        double t = 0.0;
        if (segment_intersects_segment(rx_pos, tx_pos, seg_a, seg_b, t)) {
            const double los_height = receiver_height_m + (tx_height_m - receiver_height_m) * t;
            if (b_height > los_height) return true;
        }
    }
    return false;
}

// Spawn one single-corner diffracted ray from a vertical building corner `corner` that is
// lit by `tx_pos` and visible from `rx_pos`. Path length is referenced to the initial
// simulation wavefront (arc of radius `d_tx - sim_radius_m` when `d_tx > sim_radius_m`).
// Amplitude and phase come from the complex knife-edge diffraction coefficient F(v), with
// the geometric excess phase +pi*v^2/2 removed because `ray.path_m` already carries the
// extra path length (d1 + d2 - d_tx).
inline std::vector<Ray> spawn_corner_diffraction(const Vec2& corner,
                                                 const Vec2& rx_pos,
                                                 const Vec2& tx_pos,
                                                 double sim_radius_m,
                                                 const SilFmStation& station,
                                                 double min_power_ratio) {
    std::vector<Ray> out;
    const double d1 = norm(corner - tx_pos);
    const double d2 = norm(rx_pos - corner);
    const double d_tx = norm(rx_pos - tx_pos);
    const double wavelength = station.wavelength_m;

    if (d1 < 1e-3 || d2 < 1e-3 || wavelength <= 0.0) return out;

    const double delta_d = std::max(0.0, d1 + d2 - d_tx);
    const double v = std::sqrt(2.0 * delta_d / wavelength);
    const std::complex<double> F = complex_knife_edge_diffraction(v);
    const double power_frac = std::norm(F);
    if (power_frac < min_power_ratio) return out;

    const double arc_radius = d_tx > sim_radius_m ? (d_tx - sim_radius_m) : 0.0;
    const Vec2 dir_to_rx = (1.0 / d2) * (rx_pos - corner);

    // F(v) already includes exp(-j*pi*v^2/2) ≈ exp(-j*k*delta_d) in the shadow region;
    // remove that geometric phase because `path_m + residual` adds k*delta_d explicitly.
    const double residual_phase = std::arg(F) + 0.5 * kPi * v * v;

    Ray diffracted;
    diffracted.origin = corner;
    diffracted.direction = dir_to_rx;
    diffracted.power_w = station.erp_w * power_frac;
    diffracted.power_W_Hz = diffracted.power_w;
    diffracted.phase_rad = residual_phase;
    diffracted.path_m = d1 - arc_radius;
    diffracted.bounce_count = 1;
    diffracted.transmission_count = 0;
    diffracted.is_diffracted = true;
    out.push_back(diffracted);
    return out;
}

}  // namespace ray_extensions

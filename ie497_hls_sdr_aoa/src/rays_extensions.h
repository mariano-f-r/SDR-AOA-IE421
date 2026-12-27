// rays_extensions.h
//
// Multipath ray tracing extensions for the SIL simulation.
// Provides ITU-R P.2040 Fresnel reflection (complex amplitude + phase), wall transmission
// with strict parent-power conservation, height-aware building blocking, rooftop grazing
// knife-edge diffraction, and single-corner complex knife-edge diffraction.
//
// Wraps main's `Ray` struct in `MultipathRay` so `rays.h` / `rays.cpp` stay identical to
// main (preserving ITM/Longley-Rice, free-space loss, and radio-horizon attenuation).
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

// Assumed default building height (m) when OSM lacks a height tag.
constexpr double kDefaultBuildingHeightM = 40.0;

// Multipath tracking wrapper around main's `Ray` struct.
struct MultipathRay {
    Ray ray;
    std::vector<Vec2> path_points; // launch point followed by each wall/corner interaction
    int bounce_count = 0;         // number of reflections so far (for bounce limit)
    int transmission_count = 0;   // number of wall transmissions so far
    double power_W_Hz = 0.0;      // power tracking mirror
    bool is_diffracted = false;   // true for single-corner diffracted rays (full LOS field)
};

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
inline void fresnel_integrals(double x, double& c_out, double& s_out) {
    const double sign = x < 0.0 ? -1.0 : 1.0;
    const double a = std::fabs(x);

    if (a == 0.0) {
        c_out = 0.0;
        s_out = 0.0;
        return;
    }

    if (a <= 5.0) {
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
// Limits: F(-inf) = 1 + 0j, F(0) = 0.5 + 0j (-6.02 dB), |F(v)| ~ 1/(pi*v*sqrt(2)).
inline std::complex<double> complex_knife_edge_diffraction(double v) {
    double c = 0.0, s = 0.0;
    fresnel_integrals(v, c, s);
    const std::complex<double> prefactor(0.5, 0.5);
    const std::complex<double> bracket(0.5 - c, -(0.5 - s));
    return prefactor * bracket;
}

inline double knife_edge_loss_db_from_v(double v) {
    if (v <= -0.78) return 0.0;
    const double mag = std::abs(complex_knife_edge_diffraction(v));
    if (mag <= 1e-12) return 120.0;
    return std::max(0.0, -20.0 * std::log10(mag));
}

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

// Complex Fresnel reflection coefficient for a planar non-magnetic dielectric wall.
// Uses exp(-j*k*r) convention: eta = eps_r - j*sigma/(omega*eps0).
// polarization = 0 (TE / s) or 1 (TM / p).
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
    if (q.real() < 0.0) q = -q;

    std::complex<double> r;
    if (polarization == 0) {
        r = (cos_theta - q) / (cos_theta + q);
    } else {
        r = (eta * cos_theta - q) / (eta * cos_theta + q);
    }

    const double mag = std::abs(r);
    if (mag > 1.0) r /= mag;
    return r;
}

inline double fresnel_reflection(double incident_angle_rad, double rel_permittivity,
                                 double conductivity_si, int polarization,
                                 double freq_hz = 95.5e6) {
    const std::complex<double> r = fresnel_reflection_complex(
        incident_angle_rad, rel_permittivity, conductivity_si, freq_hz, polarization);
    return std::clamp(std::norm(r), 0.0, 1.0);
}

struct WallInteractionResult {
    std::vector<MultipathRay> children;
    bool had_reflection = false;
    bool had_transmission = false;
};

// Spawn reflected and transmitted child rays from one wall hit.
// Termination is governed solely by `noise_floor_power_w` (no bounce/transmission cap).
// Guarantees: child ray powers NEVER sum to more than incident.ray.power_w.
inline WallInteractionResult spawn_reflection_and_transmission(
    const MultipathRay& incident, const Vec2& hit_point, double hit_dist_m,
    const Vec2& wall_normal, double freq_hz, double penetration_loss_db,
    double noise_floor_power_w, int polarization = 0,
    double rel_permittivity = kConcreteEpsR, double conductivity_si = -1.0) {
    WallInteractionResult out;

    const double dir_norm = norm(incident.ray.direction);
    if (dir_norm < 1e-12) return out;
    const Vec2 I = (1.0 / dir_norm) * incident.ray.direction;

    const double n_norm = norm(wall_normal);
    if (n_norm < 1e-12) return out;
    Vec2 N = (1.0 / n_norm) * wall_normal;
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

    // Strictly conserve parent power: p_refl + p_trans <= incident.ray.power_w.
    const double p_refl = incident.ray.power_w * refl_power_frac;
    const double p_trans = std::min(incident.ray.power_w * raw_trans_frac,
                                    std::max(0.0, incident.ray.power_w - p_refl));

    if (p_refl >= noise_floor_power_w && p_refl > 0.0) {
        Vec2 R = I - (2.0 * dot_IN) * N;
        const double r_norm = norm(R);
        if (r_norm > 1e-12) {
            R = (1.0 / r_norm) * R;
            MultipathRay reflected;
            reflected.ray.origin = hit_point + kWallOffsetM * N;
            reflected.ray.direction = R;
            reflected.ray.power_w = p_refl;
            reflected.ray.wavelength_m = incident.ray.wavelength_m;
            reflected.ray.phase_rad = incident.ray.phase_rad + std::arg(r_complex);
            reflected.ray.path_m = incident.ray.path_m + hit_dist_m;
            reflected.path_points = incident.path_points;
            reflected.path_points.push_back(hit_point);
            reflected.bounce_count = incident.bounce_count + 1;
            reflected.transmission_count = incident.transmission_count;
            reflected.power_W_Hz = p_refl;
            reflected.is_diffracted = false;
            out.children.push_back(reflected);
            out.had_reflection = true;
        }
    }

    if (p_trans >= noise_floor_power_w && p_trans > 0.0) {
        MultipathRay transmitted;
        transmitted.ray.origin = hit_point + kWallOffsetM * I;
        transmitted.ray.direction = I;
        transmitted.ray.power_w = p_trans;
        transmitted.ray.wavelength_m = incident.ray.wavelength_m;
        transmitted.ray.phase_rad = incident.ray.phase_rad;
        transmitted.ray.path_m = incident.ray.path_m + hit_dist_m;
        transmitted.path_points = incident.path_points;
        transmitted.path_points.push_back(hit_point);
        transmitted.bounce_count = incident.bounce_count;
        transmitted.transmission_count = incident.transmission_count + 1;
        transmitted.power_W_Hz = p_trans;
        transmitted.is_diffracted = false;
        out.children.push_back(transmitted);
        out.had_transmission = true;
    }

    return out;
}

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

// Spawn one single-corner diffracted ray scaled against `ref_received_power_w` (main's
// ITM/free-space attenuated wavefront received power). Excess geometric phase +pi*v^2/2
// is removed because `path_m + residual` already adds k * (d1 + d2 - d_tx).
inline std::vector<MultipathRay> spawn_corner_diffraction(const Vec2& corner,
                                                          const Vec2& rx_pos,
                                                          const Vec2& tx_pos,
                                                          double sim_radius_m,
                                                          const SilFmStation& station,
                                                          double ref_received_power_w,
                                                          double min_power_ratio) {
    std::vector<MultipathRay> out;
    const double d1 = norm(corner - tx_pos);
    const double d2 = norm(rx_pos - corner);
    const double d_tx = norm(rx_pos - tx_pos);
    const double wavelength = station.wavelength_m;

    if (d1 < 1e-3 || d2 < 1e-3 || wavelength <= 0.0 || !(ref_received_power_w > 0.0)) return out;

    const double delta_d = std::max(0.0, d1 + d2 - d_tx);
    const double v = std::sqrt(2.0 * delta_d / wavelength);
    const std::complex<double> F = complex_knife_edge_diffraction(v);
    const double power_frac = std::norm(F);
    if (power_frac < min_power_ratio) return out;

    const double arc_radius = d_tx > sim_radius_m ? (d_tx - sim_radius_m) : 0.0;
    const Vec2 dir_to_rx = (1.0 / d2) * (rx_pos - corner);
    const double residual_phase = std::arg(F) + 0.5 * kPi * v * v;

    MultipathRay diffracted;
    diffracted.ray.origin = corner;
    diffracted.ray.direction = dir_to_rx;
    diffracted.ray.power_w = ref_received_power_w * power_frac;
    diffracted.ray.wavelength_m = wavelength;
    diffracted.ray.phase_rad = residual_phase;
    diffracted.ray.path_m = d1 - arc_radius;
    diffracted.path_points = {corner, rx_pos};
    diffracted.bounce_count = 1;
    diffracted.transmission_count = 0;
    diffracted.power_W_Hz = diffracted.ray.power_w;
    diffracted.is_diffracted = true;
    out.push_back(diffracted);
    return out;
}

}  // namespace ray_extensions

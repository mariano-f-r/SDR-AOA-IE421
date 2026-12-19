// sil_receiver.cpp
#include "sil_receiver.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <random>
#include <iostream>
#include <stdexcept>

namespace {

constexpr double kPi = 3.14159265358979323846;

double wrap_pi(double x) {  // -> [-pi, pi)
    x = std::fmod(x + kPi, 2.0 * kPi);
    if (x < 0.0) x += 2.0 * kPi;
    return x - kPi;
}

std::string fmt1(double v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.1f", v);
    return buf;
}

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
                           double radius_m,
                           long nrays, const SilReceiverConfig& cfg) {
    if (!(cfg.fs_hz > 0.0) || !(cfg.duration_s > 0.0) || !(cfg.spacing_m > 0.0) || nrays <= 0) {
        throw std::invalid_argument("fs, duration, spacing and nrays must be positive");
    }

    SilResult res;
    const std::size_t ns = static_cast<std::size_t>(std::llround(cfg.duration_s * cfg.fs_hz));
    if (ns == 0) throw std::invalid_argument("capture has zero samples");

    const PropagationConfig& prop = cfg.propagation;
    const bool atten = prop.enabled;
    const double kNaN = std::nan("");
    const double noise_w = atten ? thermal_noise_power_w(cfg.fs_hz, prop) : 0.0;
    res.noise_power_dbm = atten ? 10.0 * std::log10(noise_w * 1000.0) : kNaN;

    if (!planes.empty()) {
        const double R = planes.front().radius_m;
        res.sphere_radius_m = cfg.sphere_radius_m > 0.0 ? cfg.sphere_radius_m
                                                        : default_sphere_radius_m(R, nrays);
        if (res.sphere_radius_m < cfg.spacing_m) {
            res.warnings.push_back("reception sphere radius is smaller than the antenna spacing");
        }
    if (stations.empty()) {
        res.rx0.assign(ns, {}); res.rx1.assign(ns, {});
        return res;
    }

    // The reception sphere sits at the center of the simulation sphere (the receiver's
    // position); rays passing within it count as reaching the receiver, making ray tracing
    // feasible. Its radius is the Seidel & Rappaport default unless the config overrides it.
    const double reception_sphere = cfg.reception_sphere > 0.0
                                        ? cfg.reception_sphere
                                        : default_reception_sphere_m(radius_m, nrays);
    std::cout << "  reception sphere: " << reception_sphere << " m\n";
    if (reception_sphere < cfg.spacing_m) {
        std::cerr << "warning: reception sphere radius is smaller than the antenna spacing\n";
    }

    // Array geometry: baseline unit vector from compass azimuth (0 = north, +90 = east).
    const double alpha = cfg.baseline_azimuth_deg * kPi / 180.0;
    const Vec2 baseline = {std::sin(alpha), std::cos(alpha)};
    const Vec2 p[2] = {(-0.5 * cfg.spacing_m) * baseline, (0.5 * cfg.spacing_m) * baseline};

    std::vector<std::complex<double>> acc0(ns), acc1(ns);
    int station_idx = 0;
    long n_assumed_height = 0;

    std::vector<std::string> dropped;
    std::size_t synthesized = 0;

    // Ray trace: iterate over the stations, deriving each station's wavefront and rays in
    // place. The station is the driver, so no parallel vector / index link is needed.
    for (const SilFmStation& station : stations) {
        const double df = station.freq_hz - cfg.center_hz;  // baseband offset

        if (std::fabs(df) + cfg.band_margin_hz > 0.5 * cfg.fs_hz) {
            dropped.push_back(station.callsign + ": outside the capture band (would alias)");
            continue;
        }

        // Part 5: link budget and radio horizon.
        LinkBudget budget;
        if (atten) {
            budget = compute_link_budget(w, prop);
            if (budget.tx_height_assumed) ++n_assumed_height;
            if (prop.apply_horizon && budget.beyond_horizon) {
                res.dropped.push_back(w.callsign + ": beyond the radio horizon (" + fmt1(w.distance_m / 1000.0) +
                                      " km > " + fmt1(budget.horizon_m / 1000.0) + " km)");
                continue;
            }
        }

        // Trace: which rays reach the reception sphere?
        const std::vector<Ray> rays = generate_rays(plane, w, nrays);
        const std::vector<std::size_t> hits = rays_hitting_sphere(rays, res.sphere_radius_m);
        const double d_tx =
            haversine_distance_m(cfg.lat, cfg.lon, station.tx_lat, station.tx_lon);
        // A transmitter inside the scene has no wavefront to place at an edge: radiate it as a
        // point source over the whole circle. A transmitter outside the scene arrives as the
        // tangent-arc wavefront at the sim boundary.
        const std::vector<Ray> rays =
            d_tx <= radius_m
                ? rays_around_transmitter(station, cfg.lat, cfg.lon, nrays)
                : rays_on_arc(station, cfg.lat, cfg.lon, radius_m, nrays);
        const std::vector<std::size_t> hits = rays_hitting_sphere(rays, reception_sphere);
        if (hits.empty()) {
            dropped.push_back(station.callsign + ": no rays hit the reception sphere");
            continue;
        }

        // Sum each hitting ray's contribution per antenna. A ray carries the station's
        // waveform delayed by its path; the carrier phase is -2*pi*L/lambda (L = distance
        // traveled from the launch plane to the antenna). Differences in envelope delay
        // between rays (ns) are negligible against the audio rate, so the waveform is shared
        // and only the complex coefficient differs per antenna. Reflections with long delays
        // will need per-ray delayed waveforms.
        const double station_power_w = atten ? budget.rx_power_w : w.erp_w;  // part 3 fallback: amplitude = sqrt(ERP)
        const double amp = std::sqrt(station_power_w) / static_cast<double>(hits.size());
        const double amp = std::sqrt(station.erp_w) / static_cast<double>(hits.size());  // placeholder until part 5
        std::complex<double> c[2] = {0.0, 0.0};
        for (std::size_t h : hits) {
            const Ray& ray = rays[h];
            for (int k = 0; k < 2; ++k) {
                const double L = dot(p[k] - ray.origin, ray.direction);
                const double cycles = std::fmod(L / station.wavelength_m, 1.0);
                c[k] += std::polar(amp, ray.phase_rad - 2.0 * kPi * cycles);
            }
        }

        // Station waveform: complex-baseband FM with two synthetic audio tones (not
        // essential for AoA: the inter-antenna phase doesn't depend on modulation).
        const double fa = 400.0 + 37.0 * station_idx, fb = 1100.0 + 91.0 * station_idx;
        const double Aa = 0.35, Ab = 0.15;
        for (std::size_t n = 0; n < ns; ++n) {
            const double t = static_cast<double>(n) / cfg.fs_hz;
            const double carrier = 2.0 * kPi * std::fmod(df * static_cast<double>(n) / cfg.fs_hz, 1.0);
            const double fm = cfg.fm_deviation_hz *
                              (Aa * std::sin(2.0 * kPi * fa * t) / fa + Ab * std::sin(2.0 * kPi * fb * t) / fb);
            const std::complex<double> s = std::polar(1.0, carrier + fm);
            acc0[n] += c[0] * s;
            acc1[n] += c[1] * s;
        }

        SilStationReport rep;
        rep.wave_index = plane.wave_index;
        rep.callsign = w.callsign;
        rep.freq_mhz = w.freq_hz / 1e6;
        rep.bearing_deg = w.bearing_deg;
        rep.n_hit = static_cast<long>(hits.size());
        const double proj = std::max(-1.0, std::min(1.0, dot(baseline, plane.to_source)));
        rep.expected_dphi_rad = wrap_pi(2.0 * kPi * cfg.spacing_m * proj / w.wavelength_m);
        rep.expected_theta_deg = std::asin(proj) * 180.0 / kPi;
        rep.rx_power_dbm = atten ? budget.rx_power_dbm : kNaN;
        rep.fspl_db = atten ? budget.fspl_db : kNaN;
        rep.snr_db = atten ? 10.0 * std::log10(budget.rx_power_w / noise_w) : kNaN;
        rep.beyond_horizon = atten && budget.beyond_horizon;
        res.stations.push_back(rep);
        ++station_idx;
    }

    if (n_assumed_height > 0) {
        res.warnings.push_back(std::to_string(n_assumed_height) + " station(s) had no HAAT; assumed " +
                               fmt1(prop.default_tx_height_m) + " m for the radio horizon");
    }

    // Receiver noise: independent complex Gaussian per antenna, variance = noise power in fs.
    if (atten && prop.add_noise && noise_w > 0.0) {
        std::mt19937_64 rng(prop.seed);
        std::normal_distribution<double> nd(0.0, std::sqrt(noise_w / 2.0));
        for (std::size_t n = 0; n < ns; ++n) {
            const double a = nd(rng), b = nd(rng), c2 = nd(rng), d = nd(rng);
            acc0[n] += std::complex<double>(a, b);
            acc1[n] += std::complex<double>(c2, d);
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
    const double scale = rms > 0.0 ? cfg.target_rms / rms : 1.0;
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
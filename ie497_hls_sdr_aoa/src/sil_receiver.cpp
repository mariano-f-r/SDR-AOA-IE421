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

        const Wavefront wavefront = make_wavefront(station, rx_cfg.lat, rx_cfg.lon);
        // A transmitter inside the scene has no wavefront to place at an edge: radiate it as a
        // point source over the whole circle. A transmitter outside the scene arrives as the
        // tangent-arc wavefront at the sim boundary.
        const std::vector<Ray> rays =
            wavefront.distance_m <= radius_m
                ? rays_around_transmitter(wavefront, rx_cfg.lat, rx_cfg.lon, nrays,
                                          reception_sphere)
                : rays_on_arc(wavefront, rx_cfg.lat, rx_cfg.lon, radius_m, nrays,
                              reception_sphere);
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
    if (!std::isfinite(sim_cfg.target_rms) || sim_cfg.target_rms <= 0.0)
        throw std::invalid_argument("target RMS must be finite and positive");
    const double noise_power_w = kBoltzmann * kReferenceTemperatureK * rx_cfg.fs_hz *
                                 std::pow(10.0, sim_cfg.noise_figure_db / 10.0);
    const double noise_component_std = std::sqrt(noise_power_w * 50.0 / 2.0);
    std::mt19937_64 rng(0x53494c53494dULL);
    std::normal_distribution<double> noise(0.0, noise_component_std);
    std::cout << "  receiver noise: " << std::scientific << noise_power_w << " W (kTB, NF="
              << sim_cfg.noise_figure_db << " dB)\n" << std::defaultfloat;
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

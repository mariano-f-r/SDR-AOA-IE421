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
#include "itm.h"

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kBoltzmann = 1.380649e-23;
constexpr double kReferenceTemperatureK = 290.0;
constexpr double kReceiverHeightM = 1.5;
constexpr int kItmClimateContinentalTemperate = 5;
constexpr double kSurfaceRefractivity = 301.0;
constexpr double kTerrainIrregularityM = 90.0; // ITM area-mode assumption; no terrain profile available.

struct PropagationLoss {
    double free_space_db;
    double itm_total_db;
    double total_db;
    double horizon_m;
    bool beyond_horizon;
    bool used_itm;
};

PropagationLoss propagation_loss(const SilFmStation& station, double distance_m) {
    const double frequency_mhz = station.freq_hz / 1e6;
    const double distance_km = std::max(distance_m, 1.0) / 1000.0;
    const double fspl_db = 32.447783 + 20.0 * std::log10(frequency_mhz) +
                           20.0 * std::log10(distance_km);
    // Standard 4/3-earth radio horizon; HAAT and receiver antenna height are in metres.
    const double horizon_m = 4120.0 * (std::sqrt(std::max(0.0, station.haat_m)) +
                                       std::sqrt(kReceiverHeightM));
    double itm_db = fspl_db;
    bool used_itm = false;
    // ITM's area mode accepts statistical terrain, not a path profile. Its supported
    // distance range starts at 1 km; below that, free-space loss is the defined fallback.
    if (distance_m >= 1000.0) {
        long warnings = 0;
        const int error = ITM_AREA_CR(std::max(0.5, station.haat_m), kReceiverHeightM,
                                      1, 1, distance_km, kTerrainIrregularityM,
                                      kItmClimateContinentalTemperate, kSurfaceRefractivity,
                                      frequency_mhz, 1, 15.0, 0.005, 3, 50.0, 50.0,
                                      &itm_db, &warnings);
        used_itm = error == 0 && std::isfinite(itm_db) && itm_db >= 0.0;
    }
    if (!used_itm) itm_db = fspl_db;
    // ITM includes free-space loss. Never count it twice; retain its excess loss only.
    const double total_db = fspl_db + std::max(0.0, itm_db - fspl_db);
    return {fspl_db, itm_db, total_db, horizon_m, distance_m > horizon_m, used_itm};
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
        const PropagationLoss loss = propagation_loss(station, d_tx);
        // Convert FCC ERP (referenced to a half-wave dipole) to equivalent isotropic
        // radiated power before applying the Friis/ITM path loss.
        constexpr double kErpToEirp = 1.64;
        const double received_power_w = station.erp_w * kErpToEirp *
                                        std::pow(10.0, -loss.total_db / 10.0);
        // IQ samples are treated as a 50-ohm voltage representation (V = sqrt(P R)).
        const double amp = std::sqrt(received_power_w * 50.0) /
                           static_cast<double>(hits.size());
        std::cout << "  " << station.callsign << ": " << std::fixed << std::setprecision(1)
                  << "range=" << d_tx / 1000.0 << " km, FSPL=" << loss.free_space_db
                  << " dB, ITM=" << loss.total_db << " dB"
                  << (loss.used_itm ? " (area mode)" : " (FSPL fallback)")
                  << ", radio horizon=" << loss.horizon_m / 1000.0 << " km"
                  << (loss.beyond_horizon ? " (beyond)" : " (LOS range)") << '\n';
        std::complex<double> c[2] = {0.0, 0.0};
        for (std::size_t h : hits) {
            const Ray& ray = rays[h];
            for (int k = 0; k < 2; ++k) {
                const double L = dot(p[k] - ray.origin, ray.direction);
                const double cycles = std::fmod(L / station.wavelength_m, 1.0);
                c[k] += std::polar(amp, ray.phase_rad - 2.0 * kPi * cycles);
            }
        }

        // Station waveform: complex-baseband FM with two synthetic audio tones (generated by
        // sil_waveform). Phase-shared across antennas; the receiver multiplies it by each
        // antenna's coefficient c[k], so the inter-antenna phase lives in c[k], not here.
        const std::vector<std::complex<float>> waveform =
            synthesize_station_waveform(station, cfg, static_cast<std::size_t>(station_idx));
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
    // configured noise figure. Keep physical amplitude; global RMS normalization would
    // erase the propagation loss and make the noise floor meaningless.
    if (!std::isfinite(cfg.noise_figure_db) || cfg.noise_figure_db < 0.0)
        throw std::invalid_argument("noise figure must be finite and non-negative");
    const double noise_power_w = kBoltzmann * kReferenceTemperatureK * cfg.fs_hz *
                                 std::pow(10.0, cfg.noise_figure_db / 10.0);
    const double noise_component_std = std::sqrt(noise_power_w * 50.0 / 2.0);
    std::mt19937_64 rng(0x53494c53494dULL);
    std::normal_distribution<double> noise(0.0, noise_component_std);
    std::cout << "  receiver noise: " << std::scientific << noise_power_w << " W (kTB, NF="
              << cfg.noise_figure_db << " dB)\n" << std::defaultfloat;

    res.rx0.resize(ns);
    res.rx1.resize(ns);
    for (std::size_t n = 0; n < ns; ++n) {
        res.rx0[n] = std::complex<float>(static_cast<float>(acc0[n].real() + noise(rng)),
                                         static_cast<float>(acc0[n].imag() + noise(rng)));
        res.rx1[n] = std::complex<float>(static_cast<float>(acc1[n].real() + noise(rng)),
                                         static_cast<float>(acc1[n].imag() + noise(rng)));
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

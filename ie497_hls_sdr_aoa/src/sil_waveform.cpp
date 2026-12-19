// sil_waveform.cpp
#include "sil_waveform.h"

#include <cmath>
#include <stdexcept>

namespace {
constexpr double kPi = 3.14159265358979323846;
}  // namespace

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& cfg, std::size_t station_index) {
    if (!(cfg.fs_hz > 0.0) || !(cfg.duration_s > 0.0)) {
        throw std::invalid_argument("fs and duration must be positive for waveform synthesis");
    }

    const std::size_t ns = static_cast<std::size_t>(std::llround(cfg.duration_s * cfg.fs_hz));
    const double df = station.freq_hz - cfg.center_hz;  // baseband offset

    // Placeholder: complex-baseband FM with two synthetic audio tones. Not essential for AoA
    // (the inter-antenna phase doesn't depend on modulation); varies per station_index so
    // stations aren't identical. Replace with real FM/audio waveform generation.
    const double fa = 400.0 + 37.0 * static_cast<double>(station_index);
    const double fb = 1100.0 + 91.0 * static_cast<double>(station_index);
    const double Aa = 0.35, Ab = 0.15;

    std::vector<std::complex<float>> s(ns);
    for (std::size_t n = 0; n < ns; ++n) {
        const double t = static_cast<double>(n) / cfg.fs_hz;
        const double carrier = 2.0 * kPi * std::fmod(df * static_cast<double>(n) / cfg.fs_hz, 1.0);
        const double fm = cfg.fm_deviation_hz *
                          (Aa * std::sin(2.0 * kPi * fa * t) / fa + Ab * std::sin(2.0 * kPi * fb * t) / fb);
        s[n] = std::polar(1.0f, static_cast<float>(carrier + fm));
    }
    return s;
}
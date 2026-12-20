// tests/test_sil_waveform.cpp
//
// Test the station waveform generation.
#include "sil_waveform.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <vector>

static int g_fail = 0;
#define CHECK(c, ...)                                                      \
    do {                                                                   \
        if (!(c)) {                                                        \
            ++g_fail;                                                      \
            if (g_fail <= 15) { std::printf("FAIL line %d: %s  ", __LINE__, #c); std::printf(__VA_ARGS__); std::printf("\n"); } \
        }                                                                  \
    } while (0)

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(int argc, char** argv) {
    // Test parameters
    const double fs_hz = 1e6;  // 1 MHz sample rate
    const double duration_s = 0.001;  // 1 ms
    const double center_hz = 98.5e6;  // 98.5 MHz
    const double fm_deviation_hz = 75e3;  // 75 kHz FM deviation
    const double freq_hz = 98.7e6;  // 98.7 MHz station

    // Create a station from metadata
    FmStationMetadata meta;
    meta.freq_mhz = freq_hz / 1e6;
    meta.callsign = "TEST";
    meta.erp_kw = 6.0;  // 6 kW
    meta.haat_m = 280.0;
    meta.lat = 41.8746;
    meta.lon = -87.6301;
    
    SilFmStation station(meta);

    // Create config
    SilReceiverConfig cfg;
    cfg.fs_hz = fs_hz;
    cfg.duration_s = duration_s;
    cfg.center_hz = center_hz;
    SilSimulationConfig sim_cfg;
    sim_cfg.fm_deviation_hz = fm_deviation_hz;

    std::printf("Testing station waveform generation:\n");
    std::printf("  Station: %.3f MHz\n", freq_hz / 1e6);
    std::printf("  Center: %.3f MHz\n", center_hz / 1e6);
    std::printf("  Offset: %.3f kHz\n", (freq_hz - center_hz) / 1e3);
    std::printf("  Sample rate: %.1f MHz\n", fs_hz / 1e6);
    std::printf("  Duration: %.3f ms\n", duration_s * 1e3);
    std::printf("  FM deviation: %.1f kHz\n", fm_deviation_hz / 1e3);

    // Test basic waveform generation
    try {
        const auto waveform = synthesize_station_waveform(station, cfg, 0, sim_cfg);
        const std::size_t expected_ns = static_cast<std::size_t>(std::llround(duration_s * fs_hz));
        
        CHECK(waveform.size() == expected_ns, "waveform has correct length: %zu vs %zu", waveform.size(), expected_ns);
        
        // Check that the waveform is non-zero
        double sum_sq = 0.0;
        for (const auto& s : waveform) {
            sum_sq += std::norm(s);
        }
        CHECK(sum_sq > 0.0, "waveform has non-zero energy: %.6e", sum_sq);
        
        // Check the phase progression against the carrier plus the configured FM tones.
        const double df = freq_hz - center_hz;
        const double fa = 400.0;
        const double fb = 1100.0;
        const double Aa = 0.35;
        const double Ab = 0.15;
        const auto expected_phase = [&](std::size_t n) {
            const double t = static_cast<double>(n) / fs_hz;
            const double carrier = 2.0 * M_PI * df * t;
            const double fm = fm_deviation_hz *
                (Aa * std::sin(2.0 * M_PI * fa * t) / fa +
                 Ab * std::sin(2.0 * M_PI * fb * t) / fb);
            return carrier + fm;
        };
        
        double max_phase_err = 0.0;
        for (std::size_t n = 1; n < waveform.size(); ++n) {
            const double phase_n = std::arg(waveform[n]);
            const double phase_nm1 = std::arg(waveform[n-1]);
            double phase_diff = phase_n - phase_nm1;
            // Wrap to [-pi, pi]
            while (phase_diff <= -M_PI) phase_diff += 2*M_PI;
            while (phase_diff > M_PI) phase_diff -= 2*M_PI;
            double expected_step = expected_phase(n) - expected_phase(n - 1);
            while (expected_step <= -M_PI) expected_step += 2 * M_PI;
            while (expected_step > M_PI) expected_step -= 2 * M_PI;
            double phase_err = phase_diff - expected_step;
            while (phase_err <= -M_PI) phase_err += 2 * M_PI;
            while (phase_err > M_PI) phase_err -= 2 * M_PI;
            max_phase_err = std::max(max_phase_err, std::fabs(phase_err));
        }
        CHECK(max_phase_err < 0.1, "carrier phase progression accurate: err=%.6f rad", max_phase_err);
        
        // Test different station indices produce different waveforms
        const auto waveform0 = synthesize_station_waveform(station, cfg, 0, sim_cfg);
        const auto waveform1 = synthesize_station_waveform(station, cfg, 1, sim_cfg);
        bool identical = true;
        for (std::size_t n = 0; n < waveform0.size(); ++n) {
            if (std::abs(waveform0[n].real() - waveform1[n].real()) > 1e-6 ||
                std::abs(waveform0[n].imag() - waveform1[n].imag()) > 1e-6) {
                identical = false;
                break;
            }
        }
        CHECK(!identical, "different station indices produce different waveforms");
        
        // Test that the waveform is bounded (normalized to 1.0)
        double max_mag = 0.0;
        for (const auto& s : waveform) {
            max_mag = std::max<double>(max_mag, std::abs(s));
        }
        CHECK(std::fabs(max_mag - 1.0) < 0.01, "waveform magnitude is normalized: max=%.6f", max_mag);
        
        std::printf("\nWaveform statistics:\n");
        std::printf("  Length: %zu samples (%.3f ms at %.1f MHz)\n", waveform.size(), duration_s*1e3, fs_hz/1e6);
        std::printf("  Max magnitude: %.6f (expected 1.0)\n", max_mag);
        
        // Show a few sample values
        std::printf("\nSample values (first 5):\n");
        for (std::size_t n = 0; n < 5; ++n) {
            std::printf("  n=%3zu: I=%.6f Q=%.6f |mag|=%.6f phase=%.3f deg\n",
                        n, waveform[n].real(), waveform[n].imag(),
                        std::abs(waveform[n]), std::arg(waveform[n])*180.0/M_PI);
        }

    } catch (const std::exception& e) {
        std::printf("EXCEPTION: %s\n", e.what());
        return 1;
    }

    // Test error cases
    try {
        SilReceiverConfig bad_cfg = cfg;
        bad_cfg.fs_hz = 0.0;
        synthesize_station_waveform(station, bad_cfg, 0);
        CHECK(false, "should have thrown for zero sample rate");
    } catch (const std::invalid_argument&) {
        std::printf("\nCorrectly rejected zero sample rate\n");
    }

    try {
        SilReceiverConfig bad_cfg = cfg;
        bad_cfg.duration_s = 0.0;
        synthesize_station_waveform(station, bad_cfg, 0);
        CHECK(false, "should have thrown for zero duration");
    } catch (const std::invalid_argument&) {
        std::printf("Correctly rejected zero duration\n");
    }

    std::printf("\n");
    std::printf(g_fail ? "FAILED (%d checks)\n" : "PASS\n", g_fail);
    return g_fail ? 1 : 0;
}

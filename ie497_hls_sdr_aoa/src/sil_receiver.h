// sil_receiver.h
//
// Part 3 of the geographic SIL simulation: trace each station's plane wave to the
// reception sphere, then synthesize the two-antenna IQ capture by summing every
// hitting ray's contribution per antenna.
//
// Local frame (shared with plane_waves.h): origin = receiver, +x east, +y true north,
// +z up. The array is centered on the origin; rx0 sits at -d/2 and rx1 at +d/2 along
// the baseline, whose compass azimuth (rx0 -> rx1, from true north) is baseline_azimuth_deg.
//
// Conventions match the project's estimator:
//   dphi  = arg(rx1 * conj(rx0))
//   theta = asin(dphi * lambda / (2*pi*d))          (angle off broadside)
//   sin(theta) = cos(beta - alpha) * cos(elevation) (beta = bearing to station, alpha = baseline azimuth)
#pragma once

#include <complex>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "plane_waves.h"
#include "propagation.h"

struct SilConfig {
    double center_hz = 95.5e6;          // SDR center frequency
    double fs_hz = 12.5e6;              // complex sample rate
    double duration_s = 0.1;            // capture length
    double spacing_m = 0.8318;          // antenna baseline (32.75 in)
    double baseline_azimuth_deg = 0.0;  // compass azimuth of rx0 -> rx1 (the --angle flag)
    double fm_deviation_hz = 75e3;      // peak FM deviation
    double band_margin_hz = 100e3;      // keep |f - center| + margin <= fs/2, else drop (would alias)
    double sphere_radius_m = 0.0;       // reception sphere; 0 => Seidel & Rappaport default
    double target_rms = 0.1;            // output scaled so total RMS (I and Q, both channels) = this
    PropagationConfig propagation;      // part 5: free-space loss, radio horizon, noise floor
};

struct SilStationReport {
    std::size_t wave_index = 0;
    std::string callsign;
    double freq_mhz = 0.0;
    double bearing_deg = 0.0;           // true-north bearing receiver -> station, [-180, 180)
    long n_hit = 0;                     // rays that hit the reception sphere
    double expected_dphi_rad = 0.0;     // wrapped to [-pi, pi)
    double expected_theta_deg = 0.0;    // asin(cos(beta - alpha) * cos(el))
    // Part 5 link budget (NaN when propagation is disabled)
    double rx_power_dbm = 0.0;          // at the antenna terminals
    double fspl_db = 0.0;
    double path_loss_db = 0.0;          // loss actually applied (free space or Longley-Rice)
    double excess_loss_db = 0.0;        // path_loss_db - fspl_db
    int propagation_mode = 0;           // 0 free space, 1 line of sight, 2 diffraction, 3 troposcatter
    bool itm_fallback = false;          // Longley-Rice requested but free space used (path < 1 km)
    double snr_db = 0.0;                // station power over receiver noise in the full fs bandwidth
    bool beyond_horizon = false;        // only true if the horizon check is off
};

struct SilResult {
    std::vector<std::complex<float>> rx0, rx1;
    std::vector<SilStationReport> stations;   // stations actually synthesized
    std::vector<std::string> dropped;         // "CALLSIGN: reason"
    std::vector<std::string> warnings;
    double sphere_radius_m = 0.0;
    double noise_power_dbm = 0.0;             // per channel, full fs bandwidth (NaN if propagation disabled)
    double scale = 1.0;                       // factor applied to reach target_rms
};

// Seidel & Rappaport reception-sphere radius, r = spacing / sqrt(3), where `spacing` is
// the lateral ray spacing of the wavefront, radius * sqrt(pi / nrays).
double default_sphere_radius_m(double wavefront_radius_m, long nrays);

// Indices of rays whose closest approach to the receiver (origin) is within `sphere_radius_m`
// and that are heading toward it.
std::vector<std::size_t> rays_hitting_sphere(const std::vector<Ray>& rays, double sphere_radius_m);

// Throws std::invalid_argument on a bad config. `planes[i].wave_index` indexes `waves`.
SilResult run_sil_receiver(const std::vector<RadioWave>& waves,
                           const std::vector<PlaneWave>& planes,
                           long nrays, const SilConfig& cfg);

// Writes interleaved float32: rx0_I, rx0_Q, rx1_I, rx1_Q, ... (GNU Radio .sink layout).
void write_sink(const std::filesystem::path& path,
                const std::vector<std::complex<float>>& rx0,
                const std::vector<std::complex<float>>& rx1);
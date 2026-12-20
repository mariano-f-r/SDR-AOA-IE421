// sil_receiver.h
//
// Part 3 of the geographic SIL simulation: trace each station's plane wave to the
// reception sphere, then synthesize the two-antenna IQ capture by summing every
// hitting ray's contribution per antenna.
//
// Local frame (shared with rays.h): origin = receiver, +x east, +y true north, +z up.
// The array is centered on the origin; rx0 sits at -d/2 and rx1 at +d/2 along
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
#include <optional>
#include <string>
#include <vector>

#include "buildings.h"
#include "rays.h"

// The receiver's digital twin: the simulated receiver configuration that defines how the
// synthesized capture is produced.
struct SilReceiverConfig {
    double lat = 0.0;               // deg, WGS84
    double lon = 0.0;               // deg, WGS84
    double center_hz = 95.5e6;      // SDR center frequency
    double fs_hz = 12.5e6;          // complex sample rate
    double duration_s = 0.1;        // capture length
    double spacing_m = 0.8318;      // antenna baseline (32.75 in)
    double baseline_azimuth_deg = 0.0;  // compass azimuth of rx0 -> rx1 (the --angle flag)

    SilReceiverConfig() = default;
    SilReceiverConfig(double lat_, double lon_, double center_hz_ = 95.5e6,
                      double fs_hz_ = 12.5e6, double duration_s_ = 0.1,
                      double spacing_m_ = 0.8318, double baseline_azimuth_deg_ = 0.0)
        : lat(lat_), lon(lon_), center_hz(center_hz_), fs_hz(fs_hz_),
          duration_s(duration_s_), spacing_m(spacing_m_),
          baseline_azimuth_deg(baseline_azimuth_deg_) {}
};

// Waveform-generation settings.  Grouped separately from the receiver config because they
// describe the modulation source, not the receiver.
struct SilWaveformConfig {
    // Optional: path to a file containing waveform data.  When non-empty, the waveform
    // generator uses it to produce an arbitrary (more FM-like) waveform instead of the
    // synthetic two-tone FM.  Several aliases are accepted for convenience.
    std::filesystem::path waveform_file;
    std::filesystem::path waveform_path;
    std::filesystem::path waveform_filename;
    std::filesystem::path input_waveform;
    std::filesystem::path waveform_file_path;
    double waveform_sample_rate_hz = 0.0;  // 0 => infer from file / use cfg.fs_hz

    SilWaveformConfig() = default;
    explicit SilWaveformConfig(const std::filesystem::path& file,
                              double sample_rate_hz = 0.0)
        : waveform_file(file), waveform_path(file), waveform_filename(file),
          input_waveform(file), waveform_file_path(file),
          waveform_sample_rate_hz(sample_rate_hz) {}
};

// Other floating-point settings for the simulation (not the receiver).  Grouped separately
// from SilReceiverConfig for the same reason.
struct SilSimulationConfig {
    double radius_m = 1000.0;       // simulation radius (wavefront placement)
    long nrays = 4000;              // rays per wavefront
    double fm_deviation_hz = 75e3;  // peak FM deviation
    double band_margin_hz = 100e3;  // keep |f - center| + margin <= fs/2, else drop (would alias)
    double reception_sphere = 0.0;  // reception sphere radius; 0 => Seidel & Rappaport default
                                    // (distinct from the simulation radius)
    double target_rms = 0.1;        // output scaled so total RMS (I and Q, both channels) = this
    double receiver_height_m = 1.5;          // receiver antenna height above ground (m)
    double default_building_height_m = 10.0; // assumed height when OSM building height == 0
    double penetration_loss_db = 5.0;        // penetration loss through walls (dB)
    int max_bounces = 2;                     // maximum reflection bounces per ray
    int max_transmissions = 8;               // maximum wall transmissions per ray
    double min_power_ratio = 0.01;           // power cutoff as ratio of parent/initial ray power
    int polarization = 0;                    // 0 = TE/s (vertical pol on vertical wall), 1 = TM/p
    std::vector<Building> buildings;         // optional OSM building footprints (empty => LOS only)

    SilWaveformConfig waveform;     // modulation source settings

    SilSimulationConfig() = default;
    SilSimulationConfig(double radius_m_, long nrays_,
                        const SilWaveformConfig& waveform_ = {})
        : radius_m(radius_m_), nrays(nrays_), waveform(waveform_) {}
    SilSimulationConfig(double radius_m_, long nrays_, double fm_deviation_hz_,
                        double band_margin_hz_, double reception_sphere_,
                        double target_rms_, const SilWaveformConfig& waveform_ = {})
        : radius_m(radius_m_), nrays(nrays_), fm_deviation_hz(fm_deviation_hz_),
          band_margin_hz(band_margin_hz_), reception_sphere(reception_sphere_),
          target_rms(target_rms_), waveform(waveform_) {}
    SilSimulationConfig(double radius_m_, long nrays_, double fm_deviation_hz_,
                        double band_margin_hz_, double reception_sphere_,
                        double target_rms_, double receiver_height_m_,
                        double penetration_loss_db_, int max_bounces_,
                        double min_power_ratio_, const SilWaveformConfig& waveform_ = {})
        : radius_m(radius_m_), nrays(nrays_), fm_deviation_hz(fm_deviation_hz_),
          band_margin_hz(band_margin_hz_), reception_sphere(reception_sphere_),
          target_rms(target_rms_), receiver_height_m(receiver_height_m_),
          penetration_loss_db(penetration_loss_db_), max_bounces(max_bounces_),
          min_power_ratio(min_power_ratio_), waveform(waveform_) {}
};

struct SilResult {
    std::vector<std::complex<float>> rx0, rx1;  // the IQ samples captured at each antenna
};

// Seidel & Rappaport reception-sphere radius, r = spacing / sqrt(3),
// where `spacing` is the lateral ray spacing of the wavefront, radius * sqrt(pi / nrays).
double default_reception_sphere_m(double wavefront_radius_m, long nrays);

// The reception sphere sits at the center of the simulation sphere (the receiver's
// position); rays passing within it count as reaching the receiver, making ray tracing
// feasible. Indices of rays whose closest approach to the receiver is within
// `reception_sphere` and that are heading toward it.
std::vector<std::size_t> rays_hitting_sphere(const std::vector<Ray>& rays,
                                             double reception_sphere);

// Throws std::invalid_argument on a bad config. Iterates over each SilFmStation, derives its
// wavefront and rays in place, traces them, and sums the IQ at the two antennas. Produces
// only the two-channel IQ capture; arrival reference angles are reported elsewhere before the
// sim runs. The receiver's position and array live in `cfg`; `radius_m` is the simulation
// radius (wavefront placement).
SilResult run_sil_receiver(const std::vector<SilFmStation>& stations,
                           const SilReceiverConfig& rx_cfg,
                           const SilSimulationConfig& sim_cfg = {});



// Writes interleaved float32: rx0_I, rx0_Q, rx1_I, rx1_Q, ... (GNU Radio .sink layout).
void write_sink(const std::filesystem::path& path,
                const std::vector<std::complex<float>>& rx0,
                const std::vector<std::complex<float>>& rx1);
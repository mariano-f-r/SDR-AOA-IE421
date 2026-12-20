// sil_waveform.h
//
// Per-station waveform generation for the SIL simulation. Given a station and the receiver
// configuration, produce the station's complex-baseband waveform as a dense vector of I/Q
// samples (length = duration * fs). The waveform is the MODULATION only: it is phase-shared
// across the two antennas and carries no inter-antenna phase. The receiver multiplies this
// waveform by a per-antenna complex coefficient (amplitude + phase from ray tracing) sample
// by sample:
//
//     acc[k][n] += c[k] * s[n]
//
// where c[k] encodes the summed rays' phase/amplitude at antenna k and s[n] is this vector.
//
// By default a synthetic two-tone FM waveform is produced (varying per station_index).  An
// *arbitrary* waveform can instead be supplied through a SilWaveformConfig (or an explicit
// file path), so that captures can carry real FM-like modulation loaded from a file
// containing waveform data (complex I/Q or real audio/modulation samples).
#pragma once

#include <complex>
#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

#include "fm_stations.h"
#include "sil_receiver.h"

// Load a waveform from a file containing waveform data.  Complex I/Q data (binary float or
// double, interleaved real/imag, or text with two columns) is read directly; a single column
// of real samples is treated as an audio/modulation signal and FM-modulated onto a carrier
// by the caller.  Returns the samples and, when it can be inferred, sets `*sample_rate_hz`.
std::vector<std::complex<float>> load_waveform_from_file(
    const std::filesystem::path& path,
    double* sample_rate_hz = nullptr);

// Resolve which waveform file (if any) a waveform config asks for.  Empty if none.
std::filesystem::path effective_waveform_file(const SilWaveformConfig& cfg);

// Unshifted 0 Hz complex FM baseband envelope (for exact per-ray time-delay synthesis
// before mixing to the station's IF offset df = freq_hz - center_hz).
// Default uses realistic US FM broadcast composite MPX modulation: wideband L+R audio,
// 19 kHz stereo pilot (9%), 38 kHz DSB-SC L-R stereo subcarrier, and 57 kHz RDS (2.5%).
std::vector<std::complex<float>> synthesize_station_envelope(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const SilSimulationConfig& sim_cfg);

// The station's complex-baseband waveform over the capture, length = round(duration_s * fs).
std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index);

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const SilSimulationConfig& sim_cfg);

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file);

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg);

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::vector<std::complex<float>>& waveform_samples, double waveform_sample_rate_hz = 0.0,
    const SilSimulationConfig& sim_cfg = {});

// Convenience aliases for callers that expect a differently named entry point.
std::vector<std::complex<float>> synthesize_station_waveform_from_file(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg = {});

std::vector<std::complex<float>> synthesize_arbitrary_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg = {});

std::vector<std::complex<float>> load_waveform(
    const std::filesystem::path& path, double* sample_rate_hz = nullptr);

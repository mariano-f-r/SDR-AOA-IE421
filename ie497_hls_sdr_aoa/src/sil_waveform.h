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
#pragma once

#include <complex>
#include <cstddef>
#include <vector>

#include "fm_stations.h"
#include "sil_receiver.h"

// The station's complex-baseband waveform over the capture, length = round(duration_s * fs_hz).
// `station_index` varies the placeholder synthetic modulation (two FM tones) so distinct
// stations don't share an identical waveform. Replace the tone synthesis here with real
// FM/audio waveform generation.
std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& cfg, std::size_t station_index);
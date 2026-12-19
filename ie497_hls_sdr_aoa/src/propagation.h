// propagation.h
//
// Part 5 of the geographic SIL simulation: link budget for each station's wave as it
// reaches the receiver -- free-space attenuation, radio horizon, and receiver noise floor.
//
// All powers are absolute (watts). Longley-Rice (part 6) will replace the free-space
// term with a terrain-aware loss; the radio-horizon test then becomes a diffraction loss.
#pragma once

#include "fm_stations.h"
#include "longley_rice.h"

constexpr double kBoltzmann = 1.380649e-23;   // J/K
constexpr double kDipoleErpToEirp = 1.64;     // FCC ERP is relative to a half-wave dipole (+2.15 dBi)

// Path-loss model for the station -> receiver link.
enum class PathLossModel {
    FreeSpace,     // part 5: free-space loss (+ optional hard radio-horizon cutoff)
    LongleyRice,   // part 6: NTIA ITM, area mode (terrain irregularity, diffraction, troposcatter)
};

struct PropagationConfig {
    bool enabled = true;                // master switch: false = part 3 behavior (amplitude = sqrt(ERP), no noise)
    bool add_noise = true;              // add receiver noise (only when enabled)
    PathLossModel model = PathLossModel::FreeSpace;
    LongleyRiceConfig itm;              // used when model == LongleyRice
    bool apply_horizon = true;          // drop stations beyond the radio horizon (free-space model only:
                                        // Longley-Rice models diffraction/troposcatter beyond the horizon)
    double rx_gain_dbi = 0.0;           // receive antenna gain toward the horizon
    double rx_height_m = 10.0;          // receive antenna height above local ground (assumption)
    double default_tx_height_m = 100.0; // used when a station has no HAAT
    double k_factor = 4.0 / 3.0;        // effective-earth-radius factor (standard atmosphere)
    double noise_figure_db = 6.0;       // receiver noise figure
    double external_noise_db = 0.0;     // man-made/galactic noise above kT0 (10-25 dB is typical for urban VHF)
    double temperature_k = 290.0;
    unsigned seed = 1;                  // noise RNG seed
};

struct LinkBudget {
    double eirp_w = 0.0;
    double distance_m = 0.0;        // station -> receiver, used for the free-space loss
    double fspl_db = 0.0;
    double path_loss_db = 0.0;      // basic transmission loss actually used (free space or Longley-Rice)
    double excess_loss_db = 0.0;    // path_loss_db - fspl_db
    int propagation_mode = 0;       // 0 free space, 1 line of sight, 2 diffraction, 3 troposcatter
    bool itm_fallback = false;      // Longley-Rice requested but not applicable; free-space loss used
    long itm_warnings = 0;          // ITM warning flags
    double rx_power_w = 0.0;        // power at the receive antenna terminals
    double rx_power_dbm = 0.0;
    double tx_height_m = 0.0;
    bool tx_height_assumed = false; // station had no HAAT
    double horizon_m = 0.0;         // radio horizon for this tx/rx height pair
    bool beyond_horizon = false;
};

// 20*log10(4*pi*d/lambda). Distances below 10 wavelengths are clamped (near field).
double free_space_path_loss_db(double distance_m, double freq_hz);

// sqrt(2*k*Re*h_tx) + sqrt(2*k*Re*h_rx), meters.
double radio_horizon_m(double tx_height_m, double rx_height_m, double k_factor);

// Receiver noise power in `bandwidth_hz` (watts): k*T*B * noise figure * external noise.
double thermal_noise_power_w(double bandwidth_hz, const PropagationConfig& cfg);

LinkBudget compute_link_budget(const RadioWave& wave, const PropagationConfig& cfg);
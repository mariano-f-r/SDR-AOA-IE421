// longley_rice.h
//
// Part 6 of the geographic SIL simulation: Longley-Rice (ITS Irregular Terrain Model)
// basic transmission loss, via NTIA's reference implementation in third_party/itm
// (fetch it with scripts/fetch_itm.py).
//
// This wrapper uses ITM's *area prediction mode*: terrain is described statistically by
// the terrain irregularity parameter delta_h rather than by an elevation profile.
// itm.h defines macros (PI, MAX, MIN, ...) and `using namespace std`, so it is included
// only in longley_rice.cpp.
#pragma once

struct LongleyRiceConfig {
    // Radio environment
    int climate = 5;                     // 5 = continental temperate (1..7, see ITM docs)
    double refractivity_n0 = 301.0;      // surface refractivity, N-units (250..400)
    int polarization = 0;                // 0 = horizontal, 1 = vertical
    double ground_permittivity = 15.0;   // average ground
    double ground_conductivity = 0.005;  // S/m, average ground

    // Terrain (area mode)
    double terrain_delta_h_m = 30.0;     // irregularity: ~0 flat/water, 30 plains, 90 hills, 200 mountains
    int tx_siting = 2;                   // 0 random, 1 careful, 2 very careful (broadcast towers)
    int rx_siting = 1;                   // fixed receiver, deliberately placed

    // Variability (median by default)
    int mdvar = 3;                       // 3 = broadcast mode
    double time_pct = 50.0;
    double location_pct = 50.0;
    double situation_pct = 50.0;
};

struct LongleyRiceResult {
    bool ok = false;               // false: ITM rejected the inputs (see error)
    int error = 0;                 // ITM return code: 0 success, 1 success with warnings, >= 1000 error
    long warnings = 0;             // ITM warning bit flags (e.g. distance < 1 km)
    double basic_loss_db = 0.0;    // basic transmission loss, includes free-space loss
    double free_space_db = 0.0;
    int mode = 0;                  // 1 line of sight, 2 diffraction, 3 troposcatter
};

// Heights are structural heights above ground (m). ITM is specified for 20 MHz - 20 GHz,
// path distances above 1 km, and heights of 0.5 m - 3 km; inputs outside that are either
// rejected (ok = false) or flagged in `warnings`.
LongleyRiceResult longley_rice_area(double h_tx_m, double h_rx_m, double d_km, double f_mhz,
                                    const LongleyRiceConfig& cfg);
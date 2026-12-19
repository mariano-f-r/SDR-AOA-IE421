// longley_rice.cpp
#include "longley_rice.h"

#include "itm.h"   // NTIA ITM (third_party/itm/include); keep this include local to this file

LongleyRiceResult longley_rice_area(double h_tx_m, double h_rx_m, double d_km, double f_mhz,
                                    const LongleyRiceConfig& c) {
    LongleyRiceResult r;
    double loss_db = 0.0;
    long warnings = 0;
    IntermediateValues iv{};
    const int err = ITM_AREA_TLS_Ex(h_tx_m, h_rx_m, c.tx_siting, c.rx_siting, d_km,
                                    c.terrain_delta_h_m, c.climate, c.refractivity_n0, f_mhz,
                                    c.polarization, c.ground_permittivity, c.ground_conductivity,
                                    c.mdvar, c.time_pct, c.location_pct, c.situation_pct,
                                    &loss_db, &warnings, &iv);
    r.error = err;
    r.warnings = warnings;
    if (err != 0 && err != 1) return r;   // 0 = success, 1 = success with warnings, >= 1000 = error
    r.ok = true;
    r.basic_loss_db = loss_db;
    r.free_space_db = iv.A_fs__db;
    r.mode = iv.mode;
    return r;
}
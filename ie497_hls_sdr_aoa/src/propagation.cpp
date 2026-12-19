// propagation.cpp
#include "propagation.h"

#include <algorithm>
#include <cmath>

namespace {
constexpr double kPi = 3.14159265358979323846;
constexpr double kEarthRadiusM = 6371008.8;
double db_to_lin(double db) { return std::pow(10.0, db / 10.0); }
}  // namespace

double free_space_path_loss_db(double distance_m, double freq_hz) {
    const double lambda = kSpeedOfLight / freq_hz;
    const double d = std::max(distance_m, 10.0 * lambda);
    return 20.0 * std::log10(4.0 * kPi * d / lambda);
}

double radio_horizon_m(double tx_height_m, double rx_height_m, double k_factor) {
    const double a = 2.0 * k_factor * kEarthRadiusM;
    return std::sqrt(a * std::max(tx_height_m, 0.0)) + std::sqrt(a * std::max(rx_height_m, 0.0));
}

double thermal_noise_power_w(double bandwidth_hz, const PropagationConfig& cfg) {
    return kBoltzmann * cfg.temperature_k * bandwidth_hz *
           db_to_lin(cfg.noise_figure_db) * db_to_lin(cfg.external_noise_db);
}

LinkBudget compute_link_budget(const RadioWave& w, const PropagationConfig& cfg) {
    LinkBudget b;
    b.eirp_w = w.erp_w * kDipoleErpToEirp;   // pattern unknown: treated as omnidirectional at max ERP
    b.distance_m = w.distance_m;
    b.fspl_db = free_space_path_loss_db(w.distance_m, w.freq_hz);
    b.tx_height_assumed = !(w.haat_m > 0.0);
    b.tx_height_m = b.tx_height_assumed ? cfg.default_tx_height_m : w.haat_m;

    b.path_loss_db = b.fspl_db;
    b.propagation_mode = 0;
    if (cfg.model == PathLossModel::LongleyRice) {
        // ITM is specified for paths longer than 1 km; below that (and for any input it rejects)
        // fall back to free space, which is accurate for a short line-of-sight path anyway.
        const double d_km = w.distance_m / 1000.0;
        LongleyRiceResult lr;
        if (d_km >= 1.0) {
            lr = longley_rice_area(b.tx_height_m, cfg.rx_height_m, d_km, w.freq_hz / 1e6, cfg.itm);
        }
        if (lr.ok) {
            b.path_loss_db = lr.basic_loss_db;
            b.propagation_mode = lr.mode;
            b.itm_warnings = lr.warnings;
        } else {
            b.itm_fallback = true;
        }
    }
    b.excess_loss_db = b.path_loss_db - b.fspl_db;
    b.rx_power_w = b.eirp_w * db_to_lin(cfg.rx_gain_dbi) / db_to_lin(b.path_loss_db);
    b.rx_power_dbm = 10.0 * std::log10(b.rx_power_w * 1000.0);
    b.horizon_m = radio_horizon_m(b.tx_height_m, cfg.rx_height_m, cfg.k_factor);
    b.beyond_horizon = w.distance_m > b.horizon_m;
    return b;
}
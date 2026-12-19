// tests/test_longley_rice.cpp
//
// Part 6 checks: the Longley-Rice wrapper against NTIA's published area-mode test vectors,
// its behavior over FM-band paths, the link-budget integration, and the full synthesis.
// Usage: test_longley_rice <stations.csv> [lat=41.8746] [lon=-87.6301] [duration_s=0.01]
#include "sil_receiver.h"

#include <cstdio>
#include <cstdlib>

static int g_fail = 0;
#define CHECK(c, ...)                                                      \
    do {                                                                   \
        if (!(c)) {                                                        \
            ++g_fail;                                                      \
            if (g_fail <= 15) { std::printf("FAIL line %d: %s  ", __LINE__, #c); std::printf(__VA_ARGS__); std::printf("\n"); } \
        }                                                                  \
    } while (0)

int main(int argc, char** argv) {
    if (argc < 2) { std::printf("usage: %s <stations.csv> [lat] [lon] [duration_s]\n", argv[0]); return 2; }
    const double lat = argc > 2 ? std::atof(argv[2]) : 41.8746;
    const double lon = argc > 3 ? std::atof(argv[3]) : -87.6301;
    const double duration = argc > 4 ? std::atof(argv[4]) : 0.01;

    // ---- 1. NTIA area-mode reference vectors (third_party/itm/area.csv) --------------------
    struct Row { double h_tx, h_rx, dh; int mdvar; double d_km; int tx_site, rx_site; double eps, sigma, n0, f_mhz; int pol, climate; double t, l, s, expected; };
    const Row vectors[] = {
        {10,  1,   0, 0,  16, 0, 0, 15, 0.008, 301,  230, 0, 5, 87, 50, 50, 152.5},
        { 3,  1.5, 10, 1,  10, 1, 0, 15, 0.008, 301,  450, 0, 5, 40, 28, 25, 133.0},
        {15,  3,   5, 2, 100, 2, 1, 15, 0.008, 301,  980, 1, 4, 92, 53, 97, 224.1},
        { 3,  5,  20, 3,  75, 0, 1, 15, 0.008, 301, 3100, 1, 2, 50, 80, 43, 205.1},
        { 1.5, 10, 45, 0,  25, 1, 2, 15, 0.008, 301, 8900, 1, 1, 70, 99, 26, 156.0},
    };
    double worst = 0.0;
    for (const Row& r : vectors) {
        LongleyRiceConfig c;
        c.climate = r.climate; c.refractivity_n0 = r.n0; c.polarization = r.pol;
        c.ground_permittivity = r.eps; c.ground_conductivity = r.sigma;
        c.terrain_delta_h_m = r.dh; c.tx_siting = r.tx_site; c.rx_siting = r.rx_site;
        c.mdvar = r.mdvar; c.time_pct = r.t; c.location_pct = r.l; c.situation_pct = r.s;
        const LongleyRiceResult res = longley_rice_area(r.h_tx, r.h_rx, r.d_km, r.f_mhz, c);
        CHECK(res.ok, "vector at %.0f MHz rejected (error %d)", r.f_mhz, res.error);
        worst = std::max(worst, std::fabs(res.basic_loss_db - r.expected));
        CHECK(std::fabs(res.basic_loss_db - r.expected) < 0.1, "%.0f MHz: got %.2f dB, NTIA says %.1f dB", r.f_mhz, res.basic_loss_db, r.expected);
    }
    std::printf("NTIA area vectors: %zu rows, worst difference %.3f dB\n", sizeof(vectors) / sizeof(vectors[0]), worst);

    // ---- 2. FM-band behavior: tx 300 m, rx 10 m, 100 MHz, plains ---------------------------
    {
        const LongleyRiceConfig c;
        double prev = 0.0;
        for (double d : {5.0, 20.0, 60.0, 100.0, 200.0, 400.0}) {
            const LongleyRiceResult r = longley_rice_area(300.0, 10.0, d, 100.0, c);
            CHECK(r.ok, "d=%.0f km rejected", d);
            CHECK(r.basic_loss_db > prev, "loss not increasing at %.0f km", d);
            prev = r.basic_loss_db;
            if (d == 5.0) CHECK(r.mode == 1 && std::fabs(r.basic_loss_db - r.free_space_db) < 0.5, "5 km should be free-space-like line of sight (mode %d, excess %.2f)", r.mode, r.basic_loss_db - r.free_space_db);
            if (d == 100.0) CHECK(r.mode == 2 && r.basic_loss_db - r.free_space_db > 20.0, "100 km should be diffraction with >20 dB excess (mode %d)", r.mode);
            if (d == 400.0) CHECK(r.mode == 3, "400 km should be troposcatter (mode %d)", r.mode);
        }
        CHECK(!longley_rice_area(0.1, 10.0, 20.0, 100.0, c).ok, "tx height 0.1 m must be rejected");
        CHECK(!longley_rice_area(300.0, 10.0, 20.0, 10.0, c).ok, "10 MHz must be rejected");
        std::printf("behavior checks done\n");
    }

    // ---- 3. Link budget integration ---------------------------------------------------------
    {
        PropagationConfig pc;
        pc.model = PathLossModel::LongleyRice;
        pc.rx_gain_dbi = 3.0;
        RadioWave far;
        far.freq_hz = 98.7e6; far.wavelength_m = kSpeedOfLight / far.freq_hz;
        far.erp_w = 6000.0; far.distance_m = 80e3; far.haat_m = 280.0;
        const LinkBudget b = compute_link_budget(far, pc);
        const LongleyRiceResult lr = longley_rice_area(280.0, pc.rx_height_m, 80.0, 98.7, pc.itm);
        CHECK(!b.itm_fallback && b.propagation_mode == lr.mode && std::fabs(b.path_loss_db - lr.basic_loss_db) < 1e-9, "far budget uses ITM");
        const double expect_dbm = 10 * std::log10(6000.0 * 1.64 * 1000.0) + 3.0 - lr.basic_loss_db;
        CHECK(std::fabs(b.rx_power_dbm - expect_dbm) < 0.01, "rx %.3f vs %.3f dBm", b.rx_power_dbm, expect_dbm);
        CHECK(std::fabs(b.excess_loss_db - (b.path_loss_db - b.fspl_db)) < 1e-9, "excess");

        RadioWave near = far; near.distance_m = 663.0;                                           // inside ITM's 1 km minimum
        const LinkBudget n = compute_link_budget(near, pc);
        CHECK(n.itm_fallback && n.propagation_mode == 0 && std::fabs(n.path_loss_db - n.fspl_db) < 1e-9, "short path falls back to free space");

        pc.model = PathLossModel::FreeSpace;
        const LinkBudget fs = compute_link_budget(far, pc);
        CHECK(!fs.itm_fallback && fs.propagation_mode == 0 && std::fabs(fs.path_loss_db - fs.fspl_db) < 1e-9 && std::fabs(fs.excess_loss_db) < 1e-9, "free-space model unchanged");
        std::printf("link budget checks done (80 km path: %.1f dB loss, %.1f dB above free space)\n", b.path_loss_db, b.excess_loss_db);
    }

    // ---- 4. Full synthesis with Longley-Rice ---------------------------------------------------
    {
        const auto loaded = load_fm_stations(argv[1]);
        const auto waves = make_radio_waves(loaded.stations, lat, lon);
        const auto planes = make_plane_waves(waves, 1000.0);
        SilConfig cfg;
        cfg.duration_s = duration;
        cfg.propagation.model = PathLossModel::LongleyRice;
        cfg.propagation.add_noise = false;
        const SilResult lr_res = run_sil_receiver(waves, planes, 4000, cfg);

        SilConfig fs_cfg = cfg;
        fs_cfg.propagation.model = PathLossModel::FreeSpace;
        fs_cfg.propagation.apply_horizon = false;
        const SilResult fs_res = run_sil_receiver(waves, planes, 4000, fs_cfg);
        CHECK(lr_res.stations.size() == fs_res.stations.size(), "LR synthesizes every in-band station (the horizon cutoff does not apply): %zu vs %zu", lr_res.stations.size(), fs_res.stations.size());

        int n_far = 0, n_fallback = 0, n_modes[4] = {0, 0, 0, 0};
        double max_excess = -1e9;
        for (const auto& s : lr_res.stations) {
            const RadioWave& w = waves[s.wave_index];
            const double htx = loaded.stations[s.wave_index].haat_m > 0 ? loaded.stations[s.wave_index].haat_m : cfg.propagation.default_tx_height_m;
            ++n_modes[std::min(std::max(s.propagation_mode, 0), 3)];
            if (s.itm_fallback) {
                ++n_fallback;
                CHECK(w.distance_m < 1000.0, "%s fell back at %.0f m", s.callsign.c_str(), w.distance_m);
                CHECK(std::fabs(s.excess_loss_db) < 1e-9, "%s fallback excess", s.callsign.c_str());
            } else {
                const LongleyRiceResult r = longley_rice_area(htx, cfg.propagation.rx_height_m, w.distance_m / 1000.0, w.freq_hz / 1e6, cfg.propagation.itm);
                CHECK(r.ok && std::fabs(s.path_loss_db - r.basic_loss_db) < 1e-9 && s.propagation_mode == r.mode, "%s loss %.2f vs ITM %.2f", s.callsign.c_str(), s.path_loss_db, r.basic_loss_db);
            }
            CHECK(std::fabs(s.rx_power_dbm - (10 * std::log10(w.erp_w * 1.64 * 1000.0) - s.path_loss_db)) < 0.01, "%s rx power", s.callsign.c_str());
            const double horizon_km = 4.12 * (std::sqrt(htx) + std::sqrt(cfg.propagation.rx_height_m));
            if (w.distance_m / 1000.0 > 1.2 * horizon_km) { ++n_far; CHECK(s.excess_loss_db > 10.0 && s.propagation_mode >= 2, "%s beyond the horizon should show diffraction/scatter loss (excess %.1f dB, mode %d)", s.callsign.c_str(), s.excess_loss_db, s.propagation_mode); }
            max_excess = std::max(max_excess, s.excess_loss_db);
        }
        std::printf("synthesis: %zu stations (LOS %d, diffraction %d, troposcatter %d, free-space fallback %d), %d beyond the horizon, largest excess loss %.1f dB\n",
                    lr_res.stations.size(), n_modes[1], n_modes[2], n_modes[3], n_fallback, n_far, max_excess);
    }

    std::printf(g_fail ? "FAILED (%d checks)\n" : "PASS\n", g_fail);
    return g_fail ? 1 : 0;
}
// fm_stations.h
//
// FM station CSV parsing (Record form) and the deriving of SIL station objects for the
// geographic SIL simulation.
#pragma once

#include <cstddef>
#include <filesystem>
#include <string>
#include <vector>

constexpr double kSpeedOfLight = 299792458.0;  // m/s



// One row of chicago_fm_station_metadata[_erp].csv (only the fields the sim needs).
// This is the Record form: static facts about a transmitter, straight from the file.
struct FmStationMetadata {
    double freq_mhz = 0.0;
    std::string callsign;
    std::string station_name;
    std::string city;
    double lat = 0.0;      // deg, WGS84
    double lon = 0.0;      // deg, WGS84
    double erp_kw = 0.0;   // effective radiated power, kW
    double haat_m = 0.0;   // height above average terrain (m); 0 if missing (needed for Longley-Rice later)
    bool use_for_aoa = false;
    std::string fcc_class;
    std::string fcc_status;
    long facility_id = 0;
};

struct StationLoadOptions {
    bool only_use_for_aoa = false;  // keep only rows with use_for_aoa == YES
};

struct StationLoadResult {
    std::vector<FmStationMetadata> stations;
    std::vector<std::string> warnings;
    std::size_t rows_read = 0;
    std::size_t rows_skipped = 0;
    std::size_t rows_filtered = 0;
};

// Loads every usable FmStationMetadata row from `csv_path` and returns them. Throws
// std::runtime_error on a fatal problem (unopenable file or missing required column).
// Non-fatal parse problems (bad/non-positive numeric fields, empty rows, rows dropped by
// `opts`) are printed to stderr as they are encountered, not returned.
StationLoadResult load_fm_stations(
    const std::filesystem::path& csv_path,
    const StationLoadOptions& opts = {}
);

// A transmitter expressed for the SIL simulation. Consumes one FmStationMetadata Record to
// derive the parameters the sim needs, including its own geographic position (sufficient for
// it to carry out its propagation role).
struct RadioWave {
    std::string callsign;

    double freq_hz = 0.0;
    double wavelength_m = 0.0;
    double erp_w = 0.0;
    double haat_m = 0.0;

    double tx_lat = 0.0;
    double tx_lon = 0.0;

    double distance_m = 0.0;
    double bearing_deg = 0.0;
};

// Derive one SilFmStation from each FmStationMetadata record.
std::vector<RadioWave> make_radio_waves(
    const std::vector<FmStationMetadata>& metadata,
    double receiver_lat,
    double receiver_lon
);

// The ideal angle off broadside at which a station's clean, single-line-of-sight arrival
// would strike the array, given its bearing from the receiver and the array's baseline
// azimuth (the receiver's angle to true north). Reference only (the SIL sim produces the IQ;
// recovering the angle is the estimator's job).
double ideal_theta_deg(double bearing_deg, double baseline_azimuth_deg);

// Great-circle helpers (spherical earth, R = 6371008.8 m).
double haversine_distance_m(double lat1_deg, double lon1_deg, double lat2_deg, double lon2_deg);
// Initial bearing from point 1 to point 2, degrees in [-180, 180) relative to true north
// (positive = east), matching the --angle convention.
double initial_bearing_deg(double lat1_deg, double lon1_deg, double lat2_deg, double lon2_deg);
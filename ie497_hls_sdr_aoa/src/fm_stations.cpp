// fm_stations.cpp
#include "fm_stations.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEarthRadiusM = 6371008.8;
constexpr double deg2rad(double d) { return d * kPi / 180.0; }
constexpr double rad2deg(double r) { return r * 180.0 / kPi; }

std::string trim(const std::string& s) {
    std::size_t b = 0, e = s.size();
    while (b < e && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

std::string upper(std::string s) {
    for (char& c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return s;
}

// RFC-4180-ish single-line split: handles quoted fields, commas inside quotes, "" escapes.
std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> out;
    std::string cur;
    bool in_quotes = false;
    for (std::size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (in_quotes) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') { cur += '"'; ++i; }
                else in_quotes = false;
            } else {
                cur += c;
            }
        } else if (c == '"') {
            in_quotes = true;
        } else if (c == ',') {
            out.push_back(cur);
            cur.clear();
        } else {
            cur += c;
        }
    }
    out.push_back(cur);
    return out;
}

// Parse a fully-consumed finite double. Returns false on empty / non-numeric / non-finite.
bool parse_double(const std::string& raw, double& out) {
    const std::string s = trim(raw);
    if (s.empty()) return false;
    char* end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || *end != '\0' || !std::isfinite(v)) return false;
    out = v;
    return true;
}

}  // namespace

double haversine_distance_m(double lat1, double lon1, double lat2, double lon2) {
    const double p1 = deg2rad(lat1), p2 = deg2rad(lat2);
    const double dp = p2 - p1, dl = deg2rad(lon2 - lon1);
    const double a = std::sin(dp / 2) * std::sin(dp / 2) +
                     std::cos(p1) * std::cos(p2) * std::sin(dl / 2) * std::sin(dl / 2);
    return 2.0 * kEarthRadiusM * std::asin(std::min(1.0, std::sqrt(a)));
}

double initial_bearing_deg(double lat1, double lon1, double lat2, double lon2) {
    const double p1 = deg2rad(lat1), p2 = deg2rad(lat2), dl = deg2rad(lon2 - lon1);
    const double y = std::sin(dl) * std::cos(p2);
    const double x = std::cos(p1) * std::sin(p2) - std::sin(p1) * std::cos(p2) * std::cos(dl);
    double b = rad2deg(std::atan2(y, x));  // (-180, 180]
    if (b >= 180.0) b -= 360.0;
    return b;
}

StationLoadResult load_fm_stations(
    const std::filesystem::path& csv_path,
    const StationLoadOptions& opts
) {
    std::ifstream in(csv_path);
    if (!in) throw std::runtime_error("cannot open station CSV: " + csv_path.string());

    std::string line;
    if (!std::getline(in, line)) throw std::runtime_error("station CSV is empty: " + csv_path.string());
    if (line.size() >= 3 && static_cast<unsigned char>(line[0]) == 0xEF &&
        static_cast<unsigned char>(line[1]) == 0xBB && static_cast<unsigned char>(line[2]) == 0xBF) {
        line.erase(0, 3);  // UTF-8 BOM
    }
    if (!line.empty() && line.back() == '\r') line.pop_back();

    std::map<std::string, std::size_t> col;
    {
        const auto names = split_csv_line(line);
        for (std::size_t i = 0; i < names.size(); ++i) col[trim(names[i])] = i;
    }
    for (const char* req : {"freq_mhz", "callsign", "lat", "lon", "erp_kw"}) {
        if (!col.count(req)) {
            throw std::runtime_error(std::string("station CSV missing required column '") + req + "'");
        }
    }

    auto field = [&](const std::vector<std::string>& f, const char* name) -> std::string {
        auto it = col.find(name);
        if (it == col.end() || it->second >= f.size()) return "";
        return trim(f[it->second]);
    };

    auto skip = [&](const FmStationMetadata& s, std::size_t line_no, const std::string& why) {
        std::cerr << "warning: station line " << line_no << " ("
                  << (s.callsign.empty() ? "?" : s.callsign) << "): " << why << "\n";
    };

    StationLoadResult result;
    std::size_t line_no = 1;
    while (std::getline(in, line)) {
        ++line_no;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (trim(line).empty()) continue;
        ++result.rows_read;

        const auto f = split_csv_line(line);
        FmStationMetadata s;
        s.callsign = field(f, "callsign");

        if (!parse_double(field(f, "freq_mhz"), s.freq_mhz) || s.freq_mhz <= 0.0) { skip(s, line_no, "bad freq_mhz"); ++result.rows_skipped; continue; }
        if (!parse_double(field(f, "lat"), s.lat) || s.lat < -90.0 || s.lat > 90.0) { skip(s, line_no, "bad lat"); ++result.rows_skipped; continue; }
        if (!parse_double(field(f, "lon"), s.lon) || s.lon < -180.0 || s.lon > 180.0) { skip(s, line_no, "bad lon"); ++result.rows_skipped; continue; }
        if (!parse_double(field(f, "erp_kw"), s.erp_kw) || s.erp_kw <= 0.0) { skip(s, line_no, "missing or non-positive erp_kw"); ++result.rows_skipped; continue; }

        s.station_name = field(f, "station_name");
        s.city = field(f, "city");
        s.fcc_class = field(f, "fcc_class");
        s.fcc_status = field(f, "fcc_status");
        if (!parse_double(field(f, "haat_m"), s.haat_m)) s.haat_m = 0.0;
        double fid = 0.0;
        if (parse_double(field(f, "facility_id"), fid)) s.facility_id = static_cast<long>(fid);
        s.use_for_aoa = upper(field(f, "use_for_aoa")) == "YES";

        if (opts.only_use_for_aoa && !s.use_for_aoa) {
            skip(s, line_no, "filtered out (not use_for_aoa)");
            continue;
        }
        result.stations.push_back(std::move(s));
    }
    return result;
}

/*
SilFmStation::SilFmStation(const FmStationMetadata& meta)
    : callsign(meta.callsign),
      freq_hz(meta.freq_mhz * 1e6),
      wavelength_m(kSpeedOfLight / (meta.freq_mhz * 1e6)),
      erp_w(meta.erp_kw * 1000.0),
      haat_m(meta.haat_m),
      tx_lat(meta.lat),
      tx_lon(meta.lon) {}

std::vector<SilFmStation> make_sil_stations(std::vector<FmStationMetadata> metadata) {
    std::vector<SilFmStation> stations;
    stations.reserve(metadata.size());
    for (const FmStationMetadata& m : metadata) stations.emplace_back(m);
    return stations;
}
*/

std::vector<RadioWave> make_radio_waves(
    const std::vector<FmStationMetadata>& metadata,
    double receiver_lat,
    double receiver_lon
) {
    std::vector<RadioWave> waves;
    waves.reserve(metadata.size());

    for (const auto& meta : metadata) {
        RadioWave wave;

        wave.callsign = meta.callsign;
        wave.freq_hz = meta.freq_mhz * 1e6;
        wave.wavelength_m = kSpeedOfLight / wave.freq_hz;
        wave.erp_w = meta.erp_kw * 1000.0;
        wave.haat_m = meta.haat_m;

        wave.tx_lat = meta.lat;
        wave.tx_lon = meta.lon;

        wave.distance_m = haversine_distance_m(
            receiver_lat, receiver_lon,
            meta.lat, meta.lon
        );

        wave.bearing_deg = initial_bearing_deg(
            receiver_lat, receiver_lon,
            meta.lat, meta.lon
        );

        waves.push_back(std::move(wave));
    }

    return waves;
}

double ideal_theta_deg(double bearing_deg, double baseline_azimuth_deg) {
    // sin(theta) = cos(beta - alpha) * cos(el); el = 0 for a horizontally-arriving wave.
    const double beta = bearing_deg * kPi / 180.0;
    const double alpha = baseline_azimuth_deg * kPi / 180.0;
    const double proj = std::max(-1.0, std::min(1.0, std::cos(beta - alpha)));
    return std::asin(proj) * 180.0 / kPi;
}
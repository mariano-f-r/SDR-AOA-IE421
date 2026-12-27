// geographic_sil_simulation.cpp
//
// Software-in-the-loop (SIL) simulation configuration runner.
//
// The simulation is configured by a receiver's geographic position and the
// angle of an incoming signal relative to true north.

#include "buildings.h"
#include "fm_stations.h"
#include "rays.h"
#include "sil_receiver.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kLatMin = -90.0;
constexpr double kLatMax = 90.0;
constexpr double kLonMin = -180.0;
constexpr double kLonMax = 180.0;
constexpr double kAngleMin = -180.0;
constexpr double kAngleMax = 180.0;

void print_help(const char *prog) {
  std::cout
      << "Usage: " << prog
      << " --lat <deg> --lon <deg> --angle <deg> --file <path>\n"
      << "  --lat <deg>    Receiver latitude (WGS84), [" << kLatMin << ", "
      << kLatMax << "].\n"
      << "  --lon <deg>    Receiver longitude (WGS84), [" << kLonMin << ", "
      << kLonMax << "].\n"
      << "  --angle <deg>  Receiver angle relative to true north, ["
      << kAngleMin << ", " << kAngleMax << "].\n"

      << "  --radius <m>   Simulation radius in meters (default 1000).\n"
      << "  --nrays <n>    Rays per wavefront, positive integer (default "
         "4000).\n"
      << "  --stations <path>  FM station metadata CSV "
         "(chicago_fm_station_metadata[_erp].csv).\n"
      << "  --buildings <path> Building footprints file (default: auto-fetch OSM via\n"
         "                     scripts/fetch_buildings.py).\n"
      << "  --no-buildings     Disable building fetch and multipathing (LOS only).\n"
      << "  --no-multipath     Alias for --no-buildings.\n"
      << "  --aoa-only         Keep only stations with use_for_aoa == YES.\n"
      << "  --station <callsign>  Simulate/visualize one station only.\n"
      << "  --ray-geojson <path>  Write receiver-reaching ray paths and station/receiver\n"
         "                     locations as GeoJSON (open in QGIS or geojson.io).\n"
      << "  --visualize-only      Trace paths and write the map without a full IQ capture.\n"
      << "  --list-waves       Print the per-station wave table as CSV.\n"
      << "  --output <path>   Output interleaved two-channel IQ file.\n"
      << "  --duration <s>    IQ capture duration (default 0.1).\n"
      << "  --fs <hz>         Complex sample rate (default 12.5 MHz).\n"
      << "  --center <hz>     SDR center frequency (default 95.5 MHz).\n"
      << "  --spacing <m>     Antenna spacing (default 0.8318).\n"
      << "  --waveform-file <path>  Optional file containing waveform data; uses an\n"
      << "                     arbitrary (more FM-like) waveform instead of synthetic.\n"
      << "  --waveform-path <path>  Alias for --waveform-file.\n"
      << "  --waveform <path>       Alias for --waveform-file.\n"
      << "  --waveform-rate <hz>    Sample rate of the waveform file (default: infer).\n"
      << "  --receiver-height <m>   Receiver antenna height above ground (default 121.92 = 400 ft).\n"
      << "  --default-building-height <m> Assumed height when OSM omits height (default 40).\n"
      << "  --penetration-loss <dB> Wall penetration loss (default 5 dB).\n"
      << "  --noise-floor <dB>      Ray-cutoff & receiver noise floor relative to signal (default -40 dB).\n"
      << "  --polarization <te|tm>  Wall reflection polarization (default te).\n"
      << "  --help         Show this help.\n";
}

double local_lat(double north_m, double origin_lat) {
  return origin_lat + north_m / 6371008.8 * 180.0 / 3.14159265358979323846;
}
double local_lon(double east_m, double origin_lat, double origin_lon) {
  constexpr double kPi = 3.14159265358979323846;
  return origin_lon + east_m / (6371008.8 * std::cos(origin_lat * kPi / 180.0)) * 180.0 / kPi;
}

void write_ray_geojson(const std::filesystem::path& path, const SilFmStation& station,
                       double rx_lat, double rx_lon, double receiver_height_m,
                       const std::vector<SilResult::RayPath>& paths) {
  std::ofstream out(path);
  if (!out) throw std::runtime_error("cannot write ray GeoJSON: " + path.string());
  out << std::setprecision(10)
      << "{\"type\":\"FeatureCollection\",\"features\":["
      << "{\"type\":\"Feature\",\"properties\":{\"kind\":\"receiver\",\"height_m\":"
      << receiver_height_m << "},\"geometry\":{\"type\":\"Point\",\"coordinates\":["
      << rx_lon << ',' << rx_lat << "]}},"
      << "{\"type\":\"Feature\",\"properties\":{\"kind\":\"station\",\"callsign\":\""
      << station.callsign << "\"},\"geometry\":{\"type\":\"Point\",\"coordinates\":["
      << station.tx_lon << ',' << station.tx_lat << "]}}";
  for (const auto& ray : paths) {
    if (ray.callsign != station.callsign || ray.points.size() < 2) continue;
    const char* stroke = ray.diffracted ? "#9467bd"
                        : ray.reflections > 0 ? "#d62728"
                        : ray.transmissions > 0 ? "#2ca02c" : "#1f77b4";
    out << ",{\"type\":\"Feature\",\"properties\":{\"kind\":\"ray\",\"callsign\":\""
        << station.callsign << "\",\"reflections\":" << ray.reflections
        << ",\"transmissions\":" << ray.transmissions
        << ",\"diffracted\":" << (ray.diffracted ? "true" : "false")
        << ",\"power_w\":" << ray.power_w << ",\"stroke\":\"" << stroke
        << "\",\"stroke-width\":1,\"stroke-opacity\":0.65"
        << "},\"geometry\":{\"type\":\"LineString\",\"coordinates\":[["
        << station.tx_lon << ',' << station.tx_lat << ']';
    for (const Vec2& point : ray.points) {
      out << ",[" << local_lon(point.x, rx_lat, rx_lon) << ','
          << local_lat(point.y, rx_lat) << ']';
    }
    out << "]}}";
  }
  out << "]}\n";
}

// Parse an arg into a double, or throw std::invalid_argument on non-numeric /
// non-finite.
double parse_required_double(const char *arg, const char *flag) {
  char *end = nullptr;
  const double value = std::strtod(arg, &end);
  if (arg == end || *end != '\0' || !std::isfinite(value)) {
    throw std::invalid_argument(std::string(flag) +
                                " expects a finite number, got '" + arg + "'");
  }
  return value;
}

// Parse an arg into a positive integer, or throw std::invalid_argument.
long parse_positive_int(const char *arg, const char *flag) {
  char *end = nullptr;
  const long value = std::strtol(arg, &end, 10);
  if (arg == end || *end != '\0' || value <= 0) {
    throw std::invalid_argument(
        std::string(flag) + " expects a positive integer, got '" + arg + "'");
  }
  return value;
}

// Parse an arg into a non-negative integer, or throw std::invalid_argument.
long parse_non_negative_int(const char *arg, const char *flag) {
  char *end = nullptr;
  const long value = std::strtol(arg, &end, 10);
  if (arg == end || *end != '\0' || value < 0) {
    throw std::invalid_argument(std::string(flag) +
                                " expects a non-negative integer, got '" + arg +
                                "'");
  }
  return value;
}

// Return the canonical path if the file exists and is readable, else throw.
std::filesystem::path get_readable_file(const char *arg, const char *flag) {
  std::error_code ec;
  std::filesystem::path path(arg);
  std::filesystem::path canonical = std::filesystem::canonical(path, ec);
  if (ec) {
    throw std::invalid_argument(std::string(flag) +
                                " path is not accessible: '" + arg + "'");
  }
  if (!std::filesystem::is_regular_file(canonical, ec) || ec) {
    throw std::invalid_argument(std::string(flag) +
                                " path is not a regular file: '" + arg + "'");
  }
  return canonical;
}

// Locate scripts/fetch_buildings.py relative to the executable or working directory.
std::filesystem::path find_fetch_buildings_script(const char *prog) {
  std::error_code ec;
  const std::filesystem::path exe_dir =
      std::filesystem::weakly_canonical(std::filesystem::path(prog), ec)
          .parent_path();
  const std::vector<std::filesystem::path> candidates = {
      exe_dir / ".." / "scripts" / "fetch_buildings.py",
      std::filesystem::path("scripts") / "fetch_buildings.py",
      std::filesystem::path("ie497_hls_sdr_aoa") / "scripts" /
          "fetch_buildings.py",
  };
  for (const auto &c : candidates) {
    if (std::filesystem::is_regular_file(c, ec) && !ec) {
      return std::filesystem::weakly_canonical(c, ec);
    }
  }
  return {};
}

// Run scripts/fetch_buildings.py automatically so multipathing works out of the box.
std::filesystem::path fetch_osm_buildings(const char *prog, double lat,
                                          double lon, double radius_m) {
  const std::filesystem::path script = find_fetch_buildings_script(prog);
  if (script.empty()) {
    throw std::runtime_error(
        "could not locate scripts/fetch_buildings.py for automatic OSM fetch "
        "(pass --buildings <path> or --no-buildings)");
  }

  const std::filesystem::path project_root = script.parent_path().parent_path();
  const std::filesystem::path out_path = project_root / "data" / "buildings.osm";
  std::error_code ec;
  std::filesystem::create_directories(out_path.parent_path(), ec);

#ifdef _WIN32
  const char *python_bin = "python";
#else
  const char *python_bin = "python3";
#endif

  std::ostringstream cmd;
  cmd << python_bin << " \"" << script.string() << "\""
      << " --lat " << std::fixed << std::setprecision(6) << lat
      << " --lon " << lon
      << " --radius " << std::setprecision(1) << radius_m
      << " --out \"" << out_path.string() << "\"";

#ifdef _WIN32
  // cmd.exe strips outer quotes when a command line starts and ends with '"'.
  const std::string shell_cmd = "\"" + cmd.str() + "\"";
#else
  const std::string shell_cmd = cmd.str();
#endif

  std::cout << "  fetching OSM buildings via " << script.filename().string()
            << " ...\n";
  const int rc = std::system(shell_cmd.c_str());
  if (rc != 0) {
    throw std::runtime_error(
        "automatic OSM building fetch failed (exit code " + std::to_string(rc) +
        "). Check network/cache or pass --buildings <path> / --no-buildings.");
  }
  return out_path;
}

} // namespace

int main(int argc, char **argv) {
  bool have_lat = false, have_lon = false, have_angle = false,
       have_stations = false, aoa_only = false,
       list_waves = false, disable_multipath = false, visualize_only = false,
       have_duration = false;
  std::string selected_station;
  std::filesystem::path ray_geojson_path;
  double lat = 0.0, lon = 0.0, angle = 0.0;
  std::filesystem::path stations_path;
  std::filesystem::path buildings_path;
  double radius = 1000.0; // meters
  long nrays = 4000;      // rays per wavefront

  std::filesystem::path output_path = "output/geographic_sil_capture.iq";

  double duration_s = 0.1;
  double fs_hz = 12.5e6;
  double center_hz = 95.5e6;
  double spacing_m = 0.8318;
  std::filesystem::path waveform_file;
  double waveform_rate = 0.0;

  // Multipath propagation parameters
  double receiver_height = kDefaultReceiverHeightM;
  double default_building_height = 40.0;  // fallback height when OSM omits height (m)
  double penetration_loss = 5.0;          // wall penetration loss (dB)
  double noise_floor_db = -40.0;          // ray-cutoff & receiver noise floor (dB rel signal)
  int polarization = 0;                   // 0 = TE/s, 1 = TM/p

  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    if (arg == "--help") {
      print_help(argv[0]);
      return 0;
    }
    if (arg == "--aoa-only") {
      aoa_only = true;
      continue;
    }
    if (arg == "--list-waves") {
      list_waves = true;
      continue;
    }
    if (arg == "--no-buildings" || arg == "--no-multipath") {
      disable_multipath = true;
      continue;
    }
    if (arg == "--visualize-only") {
      visualize_only = true;
      continue;
    }
    if (i + 1 >= argc) {
      std::cerr << arg << " requires an argument.\n";
      print_help(argv[0]);
      return 1;
    }
    const char *value = argv[++i];
    try {
      if (arg == "--lat") {
        lat = parse_required_double(value, "--lat");
        have_lat = true;
      } else if (arg == "--lon") {
        lon = parse_required_double(value, "--lon");
        have_lon = true;
      } else if (arg == "--angle") {
        angle = parse_required_double(value, "--angle");
        have_angle = true;
      } else if (arg == "--radius") {
        radius = parse_required_double(value, "--radius");
        if (radius <= 0.0) {
          throw std::invalid_argument(
              "--radius expects a positive value, got '" +
              std::to_string(radius) + "'");
        }
      } else if (arg == "--nrays") {
        nrays = parse_positive_int(value, "--nrays");
      } else if (arg == "--stations") {
        stations_path = get_readable_file(value, "--stations");
        have_stations = true;
      } else if (arg == "--buildings") {
        buildings_path = get_readable_file(value, "--buildings");
      } else if (arg == "--output") {
        output_path = value;
      } else if (arg == "--station") {
        selected_station = value;
      } else if (arg == "--ray-geojson") {
        ray_geojson_path = value;
      } else if (arg == "--duration") {
        duration_s = parse_required_double(value, "--duration");
        if (duration_s <= 0.0)
          throw std::invalid_argument("--duration must be positive");
        have_duration = true;
      } else if (arg == "--fs") {
        fs_hz = parse_required_double(value, "--fs");
        if (fs_hz <= 0.0)
          throw std::invalid_argument("--fs must be positive");
      } else if (arg == "--center") {
        center_hz = parse_required_double(value, "--center");
        if (center_hz <= 0.0)
          throw std::invalid_argument("--center must be positive");
      } else if (arg == "--spacing") {
        spacing_m = parse_required_double(value, "--spacing");
        if (spacing_m <= 0.0)
          throw std::invalid_argument("--spacing must be positive");
      } else if (arg == "--waveform-file" || arg == "--waveform-path" ||
                 arg == "--waveform" || arg == "--waveform-file-path") {
        waveform_file = get_readable_file(value, arg.c_str());
      } else if (arg == "--waveform-rate" || arg == "--waveform-sample-rate") {
        waveform_rate = parse_required_double(value, arg.c_str());
        if (waveform_rate <= 0.0)
          throw std::invalid_argument("waveform rate must be positive");
      } else if (arg == "--receiver-height") {
        receiver_height = parse_required_double(value, "--receiver-height");
        if (receiver_height < 0.0)
          throw std::invalid_argument("receiver height must be non-negative");
      } else if (arg == "--default-building-height") {
        default_building_height =
            parse_required_double(value, "--default-building-height");
        if (default_building_height <= 0.0)
          throw std::invalid_argument(
              "default building height must be positive");
      } else if (arg == "--penetration-loss") {
        penetration_loss = parse_required_double(value, "--penetration-loss");
        if (penetration_loss < 0.0)
          throw std::invalid_argument("penetration loss must be non-negative");
      } else if (arg == "--noise-floor") {
        noise_floor_db = parse_required_double(value, "--noise-floor");
        if (noise_floor_db >= 0.0)
          throw std::invalid_argument("noise floor must be negative (dB)");
      } else if (arg == "--polarization") {
        const std::string pol = value;
        if (pol == "te" || pol == "TE" || pol == "s" || pol == "0") {
          polarization = 0;
        } else if (pol == "tm" || pol == "TM" || pol == "p" || pol == "1") {
          polarization = 1;
        } else {
          throw std::invalid_argument("--polarization expects 'te' or 'tm'");
        }
      } else {
        std::cerr << "Unknown arg: " << arg << "\n";
        print_help(argv[0]);
        return 1;
      }
    } catch (const std::invalid_argument &e) {
      std::cerr << e.what() << "\n";
      return 1;
    }
  }

  if (!have_lat || !have_lon || !have_angle || !have_stations) {
    std::cerr << "Error: --lat, --lon, --angle and --stations are all "
                 "required.\n";
    print_help(argv[0]);
    return 1;
  }
  if (visualize_only && ray_geojson_path.empty()) {
    std::cerr << "--visualize-only requires --ray-geojson <path>\n";
    return 1;
  }
  if (visualize_only && !have_duration) duration_s = 1.0 / fs_hz;

  // Validate the receiver position and angle.
  const bool lat_ok = std::isfinite(lat) && lat >= kLatMin && lat <= kLatMax;
  const bool lon_ok = std::isfinite(lon) && lon >= kLonMin && lon <= kLonMax;
  const bool angle_ok =
      std::isfinite(angle) && angle >= kAngleMin && angle <= kAngleMax;
  if (!lat_ok || !lon_ok || !angle_ok) {
    std::cerr << "Invalid receiver: latitude [" << int(kLatMin) << ", "
              << int(kLatMax) << "], longitude [" << int(kLonMin) << ", "
              << int(kLonMax) << "], angle [" << int(kAngleMin) << ", "
              << int(kAngleMax) << "] deg.\n";
    return 1;
  }

  std::cout << "Geographic SIL simulation\n"
            << "  position: " << lat << " deg lat, " << lon << " deg lon\n"
            << "  angle   : " << angle << " deg relative to true north\n"

            << "  radius  : " << radius << " m\n"
            << "  nrays   : " << nrays << "\n";

  // part 2

  StationLoadOptions load_opts;
  load_opts.only_use_for_aoa = aoa_only;
  std::vector<FmStationMetadata> metadata;
  try {
    metadata = load_fm_stations(stations_path, load_opts);
  } catch (const std::runtime_error &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }

  std::vector<SilFmStation> sil_stations = make_sil_stations(metadata);
  if (!selected_station.empty()) {
    sil_stations.erase(std::remove_if(sil_stations.begin(), sil_stations.end(),
        [&](const SilFmStation& s) { return s.callsign != selected_station; }), sil_stations.end());
    if (sil_stations.empty()) {
      std::cerr << "Station not found: " << selected_station << '\n';
      return 1;
    }
  }
  std::cout << "  stations: " << sil_stations.size() << " loaded\n";
  if (!ray_geojson_path.empty() &&
      (selected_station.empty() || sil_stations.size() != 1)) {
    std::cerr << "--ray-geojson requires --station <callsign>\n";
    return 1;
  }

  // Ideal (clean single-LOS) arrival angle off broadside per station, for reference. The
  // SIL just produces IQ; recovering the angle is the estimator's job.
  std::cout << "\nExpected (ideal) arrival angles:\n";
  for (const SilFmStation &s : sil_stations) {
    const double bearing =
        initial_bearing_deg(lat, lon, s.tx_lat, s.tx_lon);
    std::cout << "  " << s.callsign << ": theta = " << std::setprecision(4)
              << ideal_theta_deg(bearing, angle) << " deg\n";
  }
  std::cout << std::defaultfloat << "\n";

  if (list_waves) {
    std::cout << std::fixed
              << "callsign,freq_mhz,erp_w,bearing_deg\n";
    for (const auto &s : sil_stations) {
      const double b =
          initial_bearing_deg(lat, lon, s.tx_lat, s.tx_lon);
      const double bearing_360 = b < 0 ? b + 360.0 : b;
      std::cout << s.callsign << ',' << std::setprecision(1) << s.freq_hz / 1e6
                << ',' << s.erp_w << ',' << std::setprecision(2)
                << bearing_360 << '\n';
    }
    std::cout << std::defaultfloat;
  }

  // Building footprints (OSM). Multipathing is ON by default: if --buildings
  // was not passed (and --no-buildings/--no-multipath was not set), fetch/load
  // buildings automatically via scripts/fetch_buildings.py (cached on disk).
  std::vector<Building> buildings;
  if (!disable_multipath) {
    if (buildings_path.empty()) {
      try {
        buildings_path = fetch_osm_buildings(argv[0], lat, lon, radius);
      } catch (const std::runtime_error &e) {
        std::cerr << e.what() << "\n";
        return 1;
      }
    }
    try {
      buildings = load_buildings(buildings_path.string());
    } catch (const std::runtime_error &e) {
      std::cerr << e.what() << "\n";
      return 1;
    }
    std::cout << "  buildings: " << buildings.size()
              << " footprints loaded from " << buildings_path << "\n";
  } else {
    std::cout << "  buildings: disabled (--no-buildings/--no-multipath)\n";
  }

  // ---------------------------------------------------------
  // PART 3: Ray tracing and two-antenna IQ synthesis
  // ---------------------------------------------------------

  std::cout << "\nRunning Part 3: SIL receiver simulation\n";

  SilReceiverConfig sil_rx_cfg(lat, lon, center_hz, fs_hz, duration_s, spacing_m, angle);

  SilSimulationConfig sil_sim_cfg(
      radius, nrays, 75e3, 100e3, 0.0, 0.1,
      receiver_height, penetration_loss, noise_floor_db,
      SilWaveformConfig(waveform_file, waveform_rate));
  sil_sim_cfg.default_building_height_m = default_building_height;
  sil_sim_cfg.polarization = polarization;
  sil_sim_cfg.buildings = std::move(buildings);

  try {
    const SilResult result =
        run_sil_receiver(sil_stations, sil_rx_cfg, sil_sim_cfg);

    std::cout << "  IQ samples: " << result.rx0.size() << "\n";

    if (!ray_geojson_path.empty()) {
      if (!ray_geojson_path.parent_path().empty())
        std::filesystem::create_directories(ray_geojson_path.parent_path());
      write_ray_geojson(ray_geojson_path, sil_stations.front(), lat, lon,
                        receiver_height, result.ray_paths);
      std::cout << "  traced ray map data: " << ray_geojson_path << '\n';
    }
    if (visualize_only) return 0;

    // Create output directory if necessary.
    if (!output_path.parent_path().empty()) {
      std::filesystem::create_directories(output_path.parent_path());
    }

    // Write interleaved two-channel IQ data.
    write_sink(output_path, result.rx0, result.rx1);

    std::cout << "\nIQ capture successfully written to: " << output_path
              << '\n';

  } catch (const std::exception &e) {
    std::cerr << "SIL simulation failed: " << e.what() << '\n';
    return 1;
  }


  // First, get parsing of FM radio stations working. You will need to know
  // location, and the initial power these waves are broadcast with. Second, use
  // the radius of simulation to set up plane waves (an assumption) at the edge
  // of the radius, coming from each radio station. Third, use ray tracing to
  // trace the paths of these waves to see if they hit with the reception sphere
  // (see Seidel and Rappaport to determine sizing). if they do, then simulate
  // the waves arriving and hitting the array of antenna (this will require
  // summing each ray's IQ data per antenna). Fourth, once this is done, we can
  // use the CPU golden reference to reconstruct AoA estimations from this
  // SILSIM. Fifth and sixth are implemented by make_wavefront() and the ray
  // builders in rays.cpp: free-space and ITM loss are folded into per-ray power
  // before IQ summation. The receiver adds its kTB noise floor separately. ITM
  // uses generic terrain/climate assumptions because no elevation profile exists.
  //
  // later: building reflection, diffraction, knife edge diffraction/attenuation
  //
  // Each wave (ray), will have a waveform (bogus data), which we can make by
  // getting audio and setting it up as a short FM sample data, a power, and a
  // center frequency associated with the station the ray is sent from, as well
  // as a direction and position needed for ray tracing. As should be obvious,
  // each ray travels at the speed of light. If you recall correctly, phase
  // advances by 2pi * distance / lambda (which is the wavelength).

  return 0;
}

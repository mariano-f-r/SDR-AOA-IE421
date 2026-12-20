// sil_waveform.cpp
#include "sil_waveform.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr double kPi = 3.14159265358979323846;

std::string read_text(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot open waveform file: " + path.string());
    std::ostringstream ss;
    ss << in.rdbuf();
    if (!in.good() && !in.eof()) throw std::runtime_error("error reading waveform file: " + path.string());
    return ss.str();
}

std::vector<unsigned char> read_bytes(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) throw std::runtime_error("cannot open waveform file: " + path.string());
    const auto sz = in.tellg();
    if (sz < 0) throw std::runtime_error("cannot stat waveform file: " + path.string());
    std::vector<unsigned char> buf(static_cast<std::size_t>(sz));
    in.seekg(0, std::ios::beg);
    if (!buf.empty()) in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size()));
    if (!in.good() && !in.eof()) throw std::runtime_error("error reading waveform file: " + path.string());
    return buf;
}

bool is_text_bytes(const std::vector<unsigned char>& buf) {
    if (buf.empty()) return true;
    std::size_t printable = 0;
    for (unsigned char c : buf) {
        if (c == '\n' || c == '\r' || c == '\t' || (c >= 32 && c < 127)) ++printable;
    }
    return (static_cast<double>(printable) / static_cast<double>(buf.size())) > 0.95;
}

bool file_is_real_modulation(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz <= 0) return false;
    in.seekg(0, std::ios::beg);
    std::vector<unsigned char> buf(static_cast<std::size_t>(sz));
    in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size()));

    std::size_t printable = 0;
    for (unsigned char c : buf) if (c == '\n' || c == '\r' || c == '\t' || (c >= 32 && c < 127)) ++printable;
    if (static_cast<double>(printable) / static_cast<double>(buf.size()) > 0.95) {
        std::string text(buf.begin(), buf.end());
        std::istringstream in2(text);
        std::string line;
        int cols = 0;
        bool seen = false;
        while (std::getline(in2, line)) {
            if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
            std::istringstream ls(line);
            double a, b;
            if (ls >> a >> b) { cols = 2; seen = true; break; }
            std::istringstream ls2(line);
            double x;
            if (ls2 >> x) { cols = 1; seen = true; }
        }
        if (!seen) return false;
        return cols == 1;
    }
    if (buf.size() % (2 * sizeof(double)) == 0) return false;
    if (buf.size() % (2 * sizeof(float)) == 0) return false;
    if (buf.size() % sizeof(float) == 0) return true;
    return false;
}

std::vector<double> resample_real(const std::vector<double>& in, double in_rate, double out_rate, std::size_t out_n) {
    std::vector<double> out(out_n, 0.0);
    if (in.empty()) return out;
    if (in_rate <= 0.0) in_rate = out_rate;
    if (out_rate <= 0.0) out_rate = in_rate;
    const double ratio = in_rate / out_rate;
    for (std::size_t i = 0; i < out_n; ++i) {
        const double pos = static_cast<double>(i) * ratio;
        const std::size_t i0 = static_cast<std::size_t>(std::floor(pos)) % in.size();
        const std::size_t i1 = (i0 + 1) % in.size();
        const double frac = pos - std::floor(pos);
        out[i] = in[i0] * (1.0 - frac) + in[i1] * frac;
    }
    return out;
}

std::vector<std::complex<float>> resample_complex(const std::vector<std::complex<float>>& in, double in_rate, double out_rate, std::size_t out_n) {
    std::vector<std::complex<float>> out(out_n, std::complex<float>(0, 0));
    if (in.empty()) return out;
    if (in_rate <= 0.0) in_rate = out_rate;
    if (out_rate <= 0.0) out_rate = in_rate;
    const double ratio = in_rate / out_rate;
    for (std::size_t i = 0; i < out_n; ++i) {
        const double pos = static_cast<double>(i) * ratio;
        const std::size_t i0 = static_cast<std::size_t>(std::floor(pos)) % in.size();
        const std::size_t i1 = (i0 + 1) % in.size();
        const double frac = pos - std::floor(pos);
        const std::complex<double> a(in[i0]), b(in[i1]);
        const std::complex<double> v = a * (1.0 - frac) + b * frac;
        out[i] = std::complex<float>(static_cast<float>(v.real()), static_cast<float>(v.imag()));
    }
    return out;
}

std::vector<double> parse_real_text(const std::string& text) {
    std::vector<double> vals;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream ls(line);
        double x;
        if (ls >> x) vals.push_back(x);
    }
    return vals;
}

bool has_two_columns(const std::string& text) {
    std::istringstream in(text);
    std::string line;
    bool any = false;
    bool two = true;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
        std::istringstream ls(line);
        double a, b;
        if (ls >> a >> b) {
            any = true;
        } else {
            std::istringstream ls2(line);
            double x;
            if (ls2 >> x) two = false;
        }
    }
    return any && two;
}

std::vector<std::complex<float>> parse_complex_text(const std::string& text) {
    std::vector<std::complex<float>> out;
    std::istringstream in(text);
    std::string line;
    while (std::getline(in, line)) {
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
        std::istringstream ls(line);
        double a, b;
        if (ls >> a >> b) out.emplace_back(static_cast<float>(a), static_cast<float>(b));
    }
    if (out.empty()) {
        std::istringstream in2(text);
        double x;
        std::vector<double> flat;
        while (in2 >> x) flat.push_back(x);
        for (std::size_t i = 0; i + 1 < flat.size(); i += 2)
            out.emplace_back(static_cast<float>(flat[i]), static_cast<float>(flat[i + 1]));
    }
    return out;
}

std::vector<std::complex<float>> synthesize_from_complex_samples(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t /*station_index*/,
    const std::vector<std::complex<float>>& samples, double in_rate, bool real_modulation,
    const SilSimulationConfig& sim_cfg) {
    const std::size_t ns = static_cast<std::size_t>(std::llround(rx_cfg.duration_s * rx_cfg.fs_hz));
    const double df = station.freq_hz - rx_cfg.center_hz;
    double rate = in_rate;
    if (rate <= 0.0) rate = (sim_cfg.waveform.waveform_sample_rate_hz > 0.0) ? sim_cfg.waveform.waveform_sample_rate_hz : rx_cfg.fs_hz;

    if (real_modulation) {
        std::vector<double> mod(samples.size());
        for (std::size_t i = 0; i < samples.size(); ++i) mod[i] = samples[i].real();
        double mx = 0.0;
        for (double x : mod) mx = std::max(mx, std::fabs(x));
        if (mx > 0.0) for (double& x : mod) x /= mx;
        auto rs = resample_real(mod, rate, rx_cfg.fs_hz, ns);
        std::vector<std::complex<float>> s(ns);
        double phase = 0.0;
        for (std::size_t n = 0; n < ns; ++n) {
            phase += 2.0 * kPi * sim_cfg.fm_deviation_hz * rs[n] / rx_cfg.fs_hz;
            const double carrier = 2.0 * kPi * df * static_cast<double>(n) / rx_cfg.fs_hz;
            s[n] = std::polar(1.0f, static_cast<float>(carrier + phase));
        }
        return s;
    }

    return resample_complex(samples, rate, rx_cfg.fs_hz, ns);
}

} // namespace

std::filesystem::path effective_waveform_file(const SilWaveformConfig& cfg) {
    for (const auto& p : {cfg.waveform_file, cfg.waveform_path, cfg.waveform_filename,
                          cfg.input_waveform, cfg.waveform_file_path}) {
        if (!p.empty()) return p;
    }
    return {};
}

std::vector<std::complex<float>> load_waveform_from_file(const std::filesystem::path& path, double* sample_rate_hz) {
    if (sample_rate_hz) *sample_rate_hz = 0.0;
    if (path.empty()) return {};

    const auto bytes = read_bytes(path);
    if (bytes.empty()) return {};

    if (is_text_bytes(bytes)) {
        const std::string text(bytes.begin(), bytes.end());
        if (has_two_columns(text)) {
            return parse_complex_text(text);
        }
        auto reals = parse_real_text(text);
        std::vector<std::complex<float>> out;
        out.reserve(reals.size());
        for (double x : reals) out.emplace_back(static_cast<float>(x), 0.0f);
        return out;
    }

    if (bytes.size() % (2 * sizeof(double)) == 0 && bytes.size() >= 2 * sizeof(double)) {
        const std::size_t n = bytes.size() / (2 * sizeof(double));
        std::vector<std::complex<float>> out;
        out.reserve(n);
        const double* d = reinterpret_cast<const double*>(bytes.data());
        for (std::size_t i = 0; i < n; ++i)
            out.emplace_back(static_cast<float>(d[2 * i]), static_cast<float>(d[2 * i + 1]));
        return out;
    }
    if (bytes.size() % (2 * sizeof(float)) == 0 && bytes.size() >= 2 * sizeof(float)) {
        const std::size_t n = bytes.size() / (2 * sizeof(float));
        std::vector<std::complex<float>> out;
        out.reserve(n);
        const float* f = reinterpret_cast<const float*>(bytes.data());
        for (std::size_t i = 0; i < n; ++i)
            out.emplace_back(f[2 * i], f[2 * i + 1]);
        return out;
    }
    if (bytes.size() % sizeof(float) == 0) {
        const std::size_t n = bytes.size() / sizeof(float);
        std::vector<std::complex<float>> out;
        out.reserve(n);
        const float* f = reinterpret_cast<const float*>(bytes.data());
        for (std::size_t i = 0; i < n; ++i)
            out.emplace_back(f[i], 0.0f);
        return out;
    }

    throw std::runtime_error("unrecognized waveform file format: " + path.string());
}

std::vector<std::complex<float>> load_waveform(const std::filesystem::path& path, double* sample_rate_hz) {
    return load_waveform_from_file(path, sample_rate_hz);
}

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index) {
    SilSimulationConfig sim_cfg;
    return synthesize_station_waveform(station, rx_cfg, station_index, sim_cfg);
}

std::vector<std::complex<float>> synthesize_station_envelope(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const SilSimulationConfig& sim_cfg) {
    if (!(rx_cfg.fs_hz > 0.0) || !(rx_cfg.duration_s > 0.0)) {
        throw std::invalid_argument("fs and duration must be positive for waveform synthesis");
    }
    const std::filesystem::path wf = effective_waveform_file(sim_cfg.waveform);
    if (!wf.empty()) {
        // Return the supplied waveform shifted back to 0 Hz so per-ray delay applies cleanly
        // without attenuating high IF offsets.
        SilReceiverConfig zero_if = rx_cfg;
        zero_if.center_hz = station.freq_hz;
        double sr = sim_cfg.waveform.waveform_sample_rate_hz;
        auto samples = load_waveform_from_file(wf, &sr);
        if (sr == 0.0) sr = sim_cfg.waveform.waveform_sample_rate_hz;
        const bool real_mod = file_is_real_modulation(wf);
        return synthesize_from_complex_samples(station, zero_if, station_index, samples, sr, real_mod, sim_cfg);
    }

    // Realistic US FM broadcast composite MPX modulation:
    //   - L+R mono program audio: multi-harmonic speech/music-like sum (0.3-13.5 kHz)
    //   - 19 kHz stereo pilot tone: 9% of peak deviation (FCC 47 CFR 73.322)
    //   - L-R stereo DSB-SC subcarrier at 38 kHz (phase-locked 2 * 19 kHz)
    //   - RDS/RBDS subcarrier at 57 kHz (phase-locked 3 * 19 kHz, ~2.5% deviation)
    const std::size_t ns = static_cast<std::size_t>(std::llround(rx_cfg.duration_s * rx_cfg.fs_hz));
    const double fs = rx_cfg.fs_hz;
    const double fm_dev = sim_cfg.fm_deviation_hz;
    const double seed = static_cast<double>(station_index + 1);

    // Distinct per-station harmonic audio frequencies & phases.
    constexpr int kAudioTones = 6;
    double l_freqs[kAudioTones], r_freqs[kAudioTones];
    double l_phases[kAudioTones], r_phases[kAudioTones];
    const double base_l = 220.0 + 47.0 * std::fmod(seed * 7.0, 13.0);
    const double base_r = 260.0 + 53.0 * std::fmod(seed * 11.0, 13.0);
    const double mults[kAudioTones] = {1.0, 1.5, 2.3, 4.1, 7.6, 13.2};
    const double amps[kAudioTones]  = {0.30, 0.24, 0.18, 0.13, 0.09, 0.06};
    for (int i = 0; i < kAudioTones; ++i) {
        l_freqs[i] = std::min(14000.0, base_l * mults[i]);
        r_freqs[i] = std::min(14000.0, base_r * mults[i]);
        l_phases[i] = std::fmod(seed * (1.73 + 0.91 * i), 2.0 * kPi);
        r_phases[i] = std::fmod(seed * (2.41 + 1.13 * i), 2.0 * kPi);
    }

    constexpr double kPilotHz = 19000.0;
    constexpr double kPilotAmp = 0.09;
    constexpr double kStereoAmp = 0.42;
    constexpr double kMonoAmp = 0.44;
    constexpr double kRdsAmp = 0.025;
    constexpr double kRdsBitRateHz = 1187.5;  // exact RDS symbol rate (57 kHz / 48)
    const std::uint32_t rds_seed = static_cast<std::uint32_t>(0x9e3779b9u * (station_index + 1u));

    const double phase_step_scale = 2.0 * kPi * fm_dev / fs;
    double inst_phase = 0.0;
    std::vector<std::complex<float>> s(ns);

    for (std::size_t n = 0; n < ns; ++n) {
        const double t = static_cast<double>(n) / fs;

        // Slow loudness/envelope variation (speech/music cadence).
        const double env_l = 0.65 + 0.35 * std::sin(2.0 * kPi * (2.1 + 0.37 * std::fmod(seed, 5.0)) * t + 0.4 * seed);
        const double env_r = 0.65 + 0.35 * std::sin(2.0 * kPi * (2.7 + 0.29 * std::fmod(seed, 7.0)) * t + 1.1 * seed);

        double left = 0.0, right = 0.0;
        for (int i = 0; i < kAudioTones; ++i) {
            left  += amps[i] * std::sin(2.0 * kPi * l_freqs[i] * t + l_phases[i]);
            right += amps[i] * std::sin(2.0 * kPi * r_freqs[i] * t + r_phases[i]);
        }
        left  *= env_l;
        right *= env_r;

        const double mono = 0.5 * (left + right);
        const double diff = 0.5 * (left - right);

        const double w_pilot = 2.0 * kPi * kPilotHz * t;
        const double pilot = std::sin(w_pilot);
        const double stereo_sc = std::sin(2.0 * w_pilot);
        const double rds_sc = std::sin(3.0 * w_pilot);

        // Deterministic differential-like BPSK RDS symbol stream at 1187.5 bps.
        const std::uint32_t sym = static_cast<std::uint32_t>(t * kRdsBitRateHz);
        std::uint32_t h = sym ^ rds_seed;
        h ^= h >> 16; h *= 0x7feb352du; h ^= h >> 15;
        const double rds_bit = (h & 1u) ? 1.0 : -1.0;

        const double mpx = std::clamp(
            kMonoAmp * mono + kPilotAmp * pilot + kStereoAmp * diff * stereo_sc + kRdsAmp * rds_bit * rds_sc,
            -1.0, 1.0);

        inst_phase += phase_step_scale * mpx;
        if (inst_phase > kPi) inst_phase -= 2.0 * kPi;
        else if (inst_phase < -kPi) inst_phase += 2.0 * kPi;
        s[n] = std::polar(1.0f, static_cast<float>(inst_phase));
    }
    return s;
}

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const SilSimulationConfig& sim_cfg) {
    const std::filesystem::path wf = effective_waveform_file(sim_cfg.waveform);
    if (!wf.empty()) {
        double sr = sim_cfg.waveform.waveform_sample_rate_hz;
        auto samples = load_waveform_from_file(wf, &sr);
        if (sr == 0.0) sr = sim_cfg.waveform.waveform_sample_rate_hz;
        const bool real_mod = file_is_real_modulation(wf);
        return synthesize_from_complex_samples(station, rx_cfg, station_index, samples, sr, real_mod, sim_cfg);
    }

    auto env = synthesize_station_envelope(station, rx_cfg, station_index, sim_cfg);
    const double df = station.freq_hz - rx_cfg.center_hz;
    const std::size_t ns = env.size();
    for (std::size_t n = 0; n < ns; ++n) {
        const double carrier = 2.0 * kPi * std::fmod(df * static_cast<double>(n) / rx_cfg.fs_hz, 1.0);
        const std::complex<float> lo(static_cast<float>(std::cos(carrier)), static_cast<float>(std::sin(carrier)));
        env[n] *= lo;
    }
    return env;
}

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file) {
    SilSimulationConfig sim_cfg;
    sim_cfg.waveform.waveform_file = waveform_file;
    return synthesize_station_waveform(station, rx_cfg, station_index, sim_cfg);
}

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg) {
    SilSimulationConfig cfg = sim_cfg;
    if (!waveform_file.empty()) cfg.waveform.waveform_file = waveform_file;
    return synthesize_station_waveform(station, rx_cfg, station_index, cfg);
}

std::vector<std::complex<float>> synthesize_station_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::vector<std::complex<float>>& waveform_samples, double waveform_sample_rate_hz,
    const SilSimulationConfig& sim_cfg) {
    if (waveform_samples.empty()) {
        SilSimulationConfig cfg = sim_cfg;
        cfg.waveform.waveform_file.clear();
        return synthesize_station_waveform(station, rx_cfg, station_index, cfg);
    }
    SilSimulationConfig cfg = sim_cfg;
    cfg.waveform.waveform_sample_rate_hz = waveform_sample_rate_hz;
    if (effective_waveform_file(cfg.waveform).empty()) {
        // No file; treat provided samples as the waveform directly.
    }
    double sr = waveform_sample_rate_hz;
    if (sr <= 0.0) sr = sim_cfg.waveform.waveform_sample_rate_hz;
    if (sr <= 0.0) sr = rx_cfg.fs_hz;
    // Determine real modulation by checking if all imag parts are zero.
    bool real_mod = true;
    for (const auto& c : waveform_samples) if (std::fabs(c.imag()) > 1e-12f) { real_mod = false; break; }
    return synthesize_from_complex_samples(station, rx_cfg, station_index, waveform_samples, sr, real_mod, cfg);
}

std::vector<std::complex<float>> synthesize_station_waveform_from_file(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg) {
    return synthesize_station_waveform(station, rx_cfg, station_index, waveform_file, sim_cfg);
}

std::vector<std::complex<float>> synthesize_arbitrary_waveform(
    const SilFmStation& station, const SilReceiverConfig& rx_cfg, std::size_t station_index,
    const std::filesystem::path& waveform_file, const SilSimulationConfig& sim_cfg) {
    return synthesize_station_waveform(station, rx_cfg, station_index, waveform_file, sim_cfg);
}


#include "golden.h"
#include "iq_file_reader.h"
#include "fft.h"
#include "math_utils.h"
#include "fm_stations.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
constexpr double PI = 3.14159265358979323846;
constexpr std::size_t FFT_SIZE = 262144;

// Isolate one station from a two-channel capture.
// The station is first shifted to baseband, then filtered in the frequency domain.
TwoChannelIq isolate_station(
    const TwoChannelIq& input,
    double frequency_offset_hz,
    double sample_rate_hz)
{
    if (input.ch1.size() != input.ch2.size()) {
        throw std::runtime_error("Channel lengths do not match");
    }

    if (input.ch1.size() < FFT_SIZE) {
        throw std::runtime_error("Not enough IQ samples for FFT window");
    }

    TwoChannelIq output;
    output.ch1.resize(FFT_SIZE);
    output.ch2.resize(FFT_SIZE);

    // Use a longer, Hann-windowed block before the FFT. The old short rectangular
    // block leaked strong nearby transmitters into weaker station channels.
    // Mix the desired station down to baseband.
    for (std::size_t n = 0; n < FFT_SIZE; ++n) {
        double phase = -2.0 * PI * frequency_offset_hz *
                       static_cast<double>(n) / sample_rate_hz;

        std::complex<float> oscillator(
            static_cast<float>(std::cos(phase)),
            static_cast<float>(std::sin(phase)));

        const float window = static_cast<float>(
            0.5 * (1.0 - std::cos(2.0 * PI * static_cast<double>(n) /
                                  static_cast<double>(FFT_SIZE - 1))));
        output.ch1[n] = input.ch1[n] * oscillator * window;
        output.ch2[n] = input.ch2[n] * oscillator * window;
    }

    // Transform both channels.
    fft_inplace(output.ch1);
    fft_inplace(output.ch2);

    // Keep the central 80 kHz and smoothly taper to zero by 100 kHz.
    // This helps reject neighboring stations.
    const double passband_hz = 80000.0;
    const double stopband_hz = 100000.0;

    for (std::size_t k = 0; k < FFT_SIZE; ++k) {
        const long signed_bin =
            (k <= FFT_SIZE / 2)
                ? static_cast<long>(k)
                : static_cast<long>(k) - static_cast<long>(FFT_SIZE);

        const double frequency =
            static_cast<double>(signed_bin) * sample_rate_hz / FFT_SIZE;

        const double abs_frequency = std::abs(frequency);
        float gain = 0.0f;

        if (abs_frequency <= passband_hz) {
            gain = 1.0f;
        } else if (abs_frequency < stopband_hz) {
            const double t =
                (abs_frequency - passband_hz) /
                (stopband_hz - passband_hz);

            // Raised-cosine transition.
            gain = static_cast<float>(
                0.5 * (1.0 + std::cos(PI * t)));
        }

        output.ch1[k] *= gain;
        output.ch2[k] *= gain;
    }

    // Inverse FFT: conjugate, forward FFT, conjugate, divide by N.
    for (auto& x : output.ch1) x = std::conj(x);
    for (auto& x : output.ch2) x = std::conj(x);

    fft_inplace(output.ch1);
    fft_inplace(output.ch2);

    const float scale = 1.0f / static_cast<float>(FFT_SIZE);

    for (auto& x : output.ch1) x = std::conj(x) * scale;
    for (auto& x : output.ch2) x = std::conj(x) * scale;

    return output;
}

double wrap_degrees(double degrees) {
    while (degrees >= 180.0) degrees -= 360.0;
    while (degrees < -180.0) degrees += 360.0;
    return degrees;
}
}

int main(int argc, char* argv[]) {
    if (argc != 8) {
        std::cerr
            << "Usage: test_golden_sil <stations.csv> <iq_file> "
            << "<lat> <lon> <center_MHz> <sample_rate_MHz> <baseline_angle_deg>\n";
        return 1;
    }

    try {
        const std::string csv_path = argv[1];
        const std::string iq_path = argv[2];

        const double latitude = std::stod(argv[3]);
        const double longitude = std::stod(argv[4]);
        const double center_hz = std::stod(argv[5]) * 1e6;
        const double sample_rate_hz = std::stod(argv[6]) * 1e6;
        const double baseline_angle_deg = std::stod(argv[7]);

        std::cout << "Reading IQ capture...\n";
        TwoChannelIq capture = read_float32_two_channel(iq_path);

        std::cout << "Read " << capture.ch1.size()
                  << " samples per channel.\n";

        std::cout << "Loading station metadata...\n";
        const auto metadata = load_fm_stations(csv_path);
        const auto stations = make_sil_stations(metadata);

        std::cout << "\nRunning CPU golden reference...\n\n";

        std::cout << std::left
                  << std::setw(12) << "CALLSIGN"
                  << std::setw(12) << "FREQ MHz"
                  << std::setw(14) << "dphi rad"
                  << std::setw(16) << "CALCULATED deg"
                  << std::setw(16) << "EXPECTED deg"
                  << std::setw(14) << "ERROR deg"
                  << '\n';

        std::cout << std::string(80, '-') << '\n';

        int tested = 0;
        double sum_error = 0.0;
        double sum_squared_error = 0.0;
        double sum_absolute_error = 0.0;
        double max_absolute_error = 0.0;

        for (const auto& station : stations) {
            const double offset_hz = station.freq_hz - center_hz;

            // Skip stations outside the captured frequency range.
            if (std::abs(offset_hz) + 100000.0 > sample_rate_hz / 2.0) {
                continue;
            }

            TwoChannelIq isolated =
                isolate_station(capture, offset_hz, sample_rate_hz);

            GoldenResult result = run_golden(
                isolated.ch1,
                isolated.ch2,
                static_cast<float>(station.freq_hz),
                0.8318f);

            const double measured_theta_deg =
                static_cast<double>(result.theta) * 180.0 / PI;

            // Horizontal-plane expectation (zero elevation).
            const double angle_difference =
                (initial_bearing_deg(latitude, longitude, station.tx_lat, station.tx_lon) -
                 baseline_angle_deg) * PI / 180.0;

            const double expected_theta_deg =
                std::asin(std::cos(angle_difference)) * 180.0 / PI;

            const double error_deg =
                wrap_degrees(measured_theta_deg - expected_theta_deg);

            sum_error += error_deg;
            sum_squared_error += error_deg * error_deg;
            sum_absolute_error += std::abs(error_deg);
            max_absolute_error = std::max(max_absolute_error, std::abs(error_deg));

            std::cout << std::left
                      << std::setw(12) << station.callsign
                      << std::setw(12) << std::fixed
                      << std::setprecision(3) << station.freq_hz / 1e6
                      << std::setw(14) << std::setprecision(5)
                      << result.dphi
                      << std::setw(16) << std::setprecision(4)
                      << measured_theta_deg
                      << std::setw(16) << expected_theta_deg
                      << std::setw(14) << error_deg
                      << '\n';

            ++tested;
        }

        std::cout << "\nTested " << tested << " stations.\n"
                  << "Mean error: " << sum_error / tested << " deg\n"
                  << "Mean absolute error: " << sum_absolute_error / tested << " deg\n"
                  << "RMSE: " << std::sqrt(sum_squared_error / tested) << " deg\n"
                  << "Maximum absolute error: " << max_absolute_error << " deg\n";

        if (tested == 0) {
            std::cerr << "No stations were within the capture bandwidth.\n";
            return 1;
        }

    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << '\n';
        return 1;
    }

    return 0;
}

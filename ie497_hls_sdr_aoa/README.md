# SDR + AoA Project

## Project Overview

This project implements a two-channel FFT-based Angle of Arrival (AoA) estimator using C++ and HLS. It is designed for both CPU-based validation and FPGA acceleration via HLS. The system demonstrates real-world RF signal processing by combining SDR data, DSP techniques, calibration, and metadata integration to perform reliable multi-source direction estimation.

## Research & Analysis Notes

Beyond the C++/MATLAB pipeline, the `research/` directory holds the provenance-tagged analysis of the real two-channel capture. Every claim is tagged (**VERIFIED** / **REPORTED** / **ASSUMED** / **UNKNOWN**), and negative results and retractions are recorded, not just averages.

- [`research/REPORT.md`](research/REPORT.md) — platform audit + baseline experiments.
- [`research/findings.md`](research/findings.md) — provenance-tagged findings, including retracted overclaims.
- [`research/PANORAMA.md`](research/PANORAMA.md) — RF direction panorama over the FM band, and the sample-rate pinning.
- [`research/PHASE_OFFSET.md`](research/PHASE_OFFSET.md) — inter-channel phase-offset stability and the across-retune calibration method.
- [`research/HD_GROUND_TRUTH.md`](research/HD_GROUND_TRUTH.md) — HD Radio as per-station ground truth: the FCC facility-ID + ~24 m coordinate match, and why this capture can't decode HD (a controlled negative).

**Sample rate (current):** the capture's rate is a **provisional pin to ~12.5 MHz** (≈12.53 MHz) from the 19 kHz FM stereo pilot — not independently certified (see `research/PANORAMA.md`). The documented 5 MHz is **refuted** and the earlier ~15 MHz (implied by the committed CSV offsets) is **superseded** — use `12500000` as the sample-rate argument. The raw inter-antenna phase (`dphi`) is fs-independent; because `fs` only relabels the absolute frequency in the bearing formula, each carrier's bearing shifts well under ~1° across the plausible 10–15 MHz range — so the direction results are **robust to** the exact rate, not strictly independent of it.

### What the Research Found (honest, provenance-tagged summary)

New users should read this before trusting any headline number. Every claim below is tagged **VERIFIED** (from code/data), **REPORTED** (from notes), **ASSUMED**, or **UNKNOWN**, following [`research/findings.md`](research/findings.md) (status 2026-10-21). Negative results and retractions are recorded here on purpose — they are first-class findings, not failures to hide.

#### Retraction — the "HD beats analog" headline was an artifact

- **Retracted claim:** an earlier note said *"of 7 HD-detectable stations, 6 had HD inter-antenna coherence ≥ analog; WLQI analog ≈ 0.46 vs HD ≈ 0.99."*
- **Corrected finding (VERIFIED** — `scripts/hd_vs_analog.py` with the contamination guard, `data/capture02.sink`, 400 Welch windows**):** the apparent HD advantage was **adjacent-channel leakage, not HD**. Of the 7 stations with energy in the 129–199 kHz "HD" band, **0 are plausible IBOC and 7 are contaminated**. Genuine HD Radio (IBOC) is a *symmetric dual-sideband* OFDM signal sitting **~10–20 dB below** its analog host carrier; every flagged station instead showed a **one-sided** sideband that was **stronger than its own carrier** (impossible for its own HD). WLQI's "HD" band is ~100% energy from **WCKL at +201 kHz**.
- **UNKNOWN:** `hd_radio` is UNKNOWN in the metadata for every station, so "HD detected" was only a **spectral-energy test** here — never verified IBOC decoding.
- **Follow-up ([`research/HD_GROUND_TRUTH.md`](research/HD_GROUND_TRUTH.md)):** later HD-Radio ground-truth work found an FCC facility-ID + **~24 m** transmitter-coordinate match, plus a **controlled decode NEGATIVE** — `nrsc5` cannot lock HD from this wideband capture.

#### What survives (VERIFIED — but relative, not accuracy claims)

- **Analog correlation is content-dependent (VERIFIED):** the analog modulation skirts' inter-antenna coherence tracks the program's modulation energy — **8 of 12 stations** show a positive per-time-block correlation (quiet program → worse correlation), e.g. WTBC-FM r=+0.91, WCCQ +0.90, WWDV +1.00, WLQI +0.78. This is a *relative* observation on one capture, **not** a bearing-accuracy claim.
- **The AoA math is correct (VERIFIED):** the phase convention `dphi = arg(rx1·conj(rx0))`, `theta = asin(dphi·λ/(2π·d))` (angle off broadside) is internally self-consistent across the C++ pipeline, the HLS/CPU golden path, and the Python tools; `|x|>1 → NaN` is correct rejection.
- **No spatial aliasing (VERIFIED):** `d = 0.8318 m < λ/2` across the whole FM band (d/λ ≈ 0.25–0.30). But the array is **under-spaced**, so sin(θ) only spans ≈±88–108° and phase noise maps to a *larger* angle error than a half-wave array would give.

#### What is NOT established (UNKNOWN / REPORTED)

- **Absolute AoA accuracy is UNKNOWN:** no measured θ has ever been compared to an independently known transmitter bearing. The `simulate_aoa → estimate` check only recovers an *injected* angle (a convention/consistency unit test, same relation injected and inverted) — that is **not** evidence of real-world accuracy.
- **Two real antennas is REPORTED, not VERIFIED:** the two channels are coherent and distinct (wideband cross-spectrum |ρ| ≈ 0.6–0.74, stable phase — rules out a duplicated or independent-tuner channel), but a splitter from one antenna, or two chains with a fixed cable-phase offset, would look identical. Confirming a real 0.8318 m spatial baseline needs an antenna-swap capture or a single known-bearing source.
- **One capture, not replicates (VERIFIED):** `sample.sink` is a **byte-prefix of** `capture02.sink`, so there is exactly **one** capture session; the ~1000 FFT windows are correlated observations of one geometry, **not** independent experimental replicates.
- **Sample rate: documented 5 MHz is REFUTED** (true rate ~10–15 MHz, exact value UNKNOWN in `findings.md`; later narrowed to ~12.5 MHz via the stereo-pilot pin in `research/PANORAMA.md`). Because the committed analysis assumed ~15 MHz, **all absolute station IDs/frequencies are provisional**.
- **UNKNOWN:** receiver GPS location and antenna baseline azimuth — without them, θ cannot be turned into a compass bearing or validated.

#### Reproducibility gaps (fix before citing any result)

- The committed `output/multistation_aoa_calibrated.csv` is a **stale 31-column** schema from an older binary; the current code emits **38 columns**; the matching run (`output/real_nav_run.csv`) is git-ignored. The committed plots come from the stale CSV while `aoa_summary.txt` comes from the untracked run — **the committed artifacts are not a self-consistent set**.
- Captures are git-ignored with no checksums, and no run recorded its exact CLI (fs / center / spacing / windows), so **no headline number is reproducible from a fresh clone today**.
- `navigate_without_gps.py` / `hd_vs_analog.py` default `--csv` to the stale CSV, whose missing columns make `fix` / `selfcal` silently return "need ≥2 stations".

#### Honest bottom line

The signal-characterization, simulation, and bearings-only-resection scaffolding is sound and (in the code) honestly caveated. But **no statement of absolute AoA accuracy, of HD being better for bearing, of a "final receiver position," or of real source localization is supported** by this single, un-ground-truthed, parameter-ambiguous capture. Treat such claims as *relative / repeatability* statements pending (a) recorded capture metadata, (b) an independent bearing reference, and (c) more than one spatial observation.

### Research findings (provenance-tagged)

> **Scope & honesty.** Everything below comes from a **single continuous dual-channel capture** (`data/capture02.sink`, ~53 s, one fixed tune + gain). The many FFT windows are therefore *correlated observations of one geometry* — within-capture **repeatability**, not independent replicates and not real-world accuracy. All bearings are **relative / uncalibrated**. Negative results and retractions are kept on purpose; each claim carries its provenance tag.

**1. The whole FM band as a direction map — `rf_direction_panorama.py` (VERIFIED, within-capture).**
A second coherent antenna adds an entire *direction* axis to the ordinary 1-D spectrum for free: for every frequency bin the inter-channel phase is a relative arrival bearing, `θ(f) = asin(clip(arg⟨X1·conj(X0)⟩·c/(2π·f·d), −1, 1))`. Averaged over the whole capture, **13 coherent carriers separate into distinct `(frequency, bearing)` blobs, and 12 of 13 have a carrier-core bearing spread under 5°** (many 0.1–0.8°). The map is **robust to the sample-rate ambiguity**: the raw per-bin inter-channel phase (`dphi`) is fs-independent, and since `fs` enters a carrier's bearing only through the absolute-frequency relabeling in `θ`'s denominator, changing the assumed `fs` across the plausible 10–15 MHz range shifts each bearing by well under ~1° (sub-degree near band center) — not strictly identical, but robust to the project's biggest unknown. (`--fs2` prints how the frequency *labels* move; it reuses the first-fs bearing rather than recomputing, so it illustrates the relabeling, not a re-derivation.)

![RF direction panorama — frequency × relative bearing × power](research/figures/rf_direction_panorama.png)

```bash
python scripts/rf_direction_panorama.py --iq data/capture02.sink --fs 12.53e6 --center 95.5e6 \
  --spacing 0.8318 --nfft 8192 --nwin 6000 --chunks 40 \
  --labels data/chicago_fm_station_metadata_erp.csv \
  --csv-out research/figures/panorama_carriers.csv \
  --out research/figures/rf_direction_panorama.png --fs2 10e6
```
Read-only; streams the ~10 GB file in bounded chunks; numpy + matplotlib only.

**2. How bearings move over time — `rf_bearing_tracks.py` (REPORTED).**
Streaming the whole file and tracking each carrier's power, inter-channel phase (= bearing), and coherence vs time shows the capture is **not globally stationary**: strong carriers (prov. WCKL, WLQI) stay **phase-pinned** (coherence ≈ 1.0, bearing flat → array/clock stable); one carrier near 96.0 MHz (prov. WLKG) **deep-fades > 24 dB quasi-periodically with coherence collapsing 1.0 → ~0.4 in lockstep**; and ~90.5 / ~93.8 MHz **wander 42–44° in bearing at near-flat power**. After referencing every carrier to a stable one to strip any shared LO/clock drift, per-emitter residuals of 30–54° remain — so the drift is **per-emitter / per-path, not one instrument artifact**. A bearing that moves while power stays flat is invisible to a single antenna.

![RF bearing tracks over time — power, relative bearing, coherence](research/figures/rf_bearing_tracks.png)

```bash
python scripts/rf_bearing_tracks.py --iq data/capture02.sink --fs 12.53e6 --center 95.5e6 \
  --spacing 0.8318 --nfft 8192 --positions 60 --win-per-chunk 300 --band-khz 25 \
  --from-csv research/figures/panorama_carriers.csv \
  --freqs 97.7,97.9,100.0,96.0,90.5,93.8 --ref WCKL \
  --out research/figures/rf_bearing_tracks.png
```
Needs the panorama sidecar CSV (`--from-csv`, produced by the panorama's `--csv-out`) or an explicit `--freqs` list.

**3. The hard 2-element ceiling, demonstrated — `spatial_null.py` (VERIFIED physics + a controlled NEGATIVE).**
Two coherent antennas place **exactly one** complex null (`y = X1 − w·X0`); its depth is set by the band's inter-channel coherence, `depth = −10·log10(1 − |γ|²)`. On synthetic ground truth (`validate`) one source nulls deep, two already drop the coherence, and three cannot be cleaned by one null — the ceiling. On real data a well-behaved control carrier (~97.9 MHz) nulls to a **17 dB median (min 15.6 dB), 0/80 collapses**, while the ~96.0 MHz carrier **fails about half the time** (coherence < 0.7 at ~51% of points; the single null falls to ~0.6 dB). That failure is **not** a hidden second emitter or a resolved second path — careful re-analysis showed it is a *faded* carrier plus frequency-selective inter-channel phase, and a single moving path reproduces it as well as two arrivals would. **Two elements cannot tell those apart.**

![Spatial-null tracking — the 2-element ceiling on a fading carrier](research/figures/rf_spatial_null_wlkg.png)

```bash
python scripts/spatial_null.py validate                              # synthetic ground truth
python scripts/spatial_null.py table --iq data/capture02.sink        # per-station null depths
python scripts/spatial_null.py track --iq data/capture02.sink \
  --target-freq 96.0 --control-freq 97.9 --positions 80 \
  --out research/figures/rf_spatial_null_wlkg.png                     # the headline probe
```

**4. Inter-channel phase offset — `phase_offset.py` (MEASURED bound + a RETRACTION).**
Every bearing depends on the inter-channel phase offset the hardware adds when the synthesizer locks; a **retune re-rolls it and a gain change can shift it**, so any calibration is per-configuration. Within this one tune + gain the cleanest carriers hold to **~2.4–2.9° over the full 53 s with no jump, step, or ramp** — an **upper bound** on within-tune drift (it still contains each station's own propagation + noise, so it is *not* a hardware-only number). An earlier draft that isolated a **~2.7° "common-mode = hardware offset" is retracted**: the cross-station average provably leaks propagation (inject 2° common + 8° per-station → the extractor returns 4.4°, not 2°), and the cleanest carriers don't track it. Cleanly isolating the hardware offset needs a **reference tone injected into both channels across ≥ 2 retunes** — the tooling is ready — the `offset` mode reads it from the real multi-config captures, and the method recovers injected offsets to < 0.1° on synthetic ground truth (the `validate` mode) — but no such capture exists yet.

![Inter-channel phase-offset stability over the capture](research/figures/phase_offset_stability.png)

```bash
python scripts/phase_offset.py stability --iq data/capture02.sink --positions 80 --band-khz 50 \
  --n-carriers 10 --min-sep-khz 200 --coh-min 0.9 --out research/figures/phase_offset_stability.png
python scripts/phase_offset.py validate   # synthetic across-retune method (no capture needed)
```

**5. HD Radio as per-station ground truth — a VERIFIED match, and an honest decode NEGATIVE.**
Bearings are relative partly because station identity and the receiver's own position/orientation are unknown. HD Radio (IBOC / NRSC-5) would resolve identity: its digital sidebands carry the station's **FCC facility ID and transmitter coordinates**.
- **VERIFIED match (`hd_match_figure.py`):** an NRSC-5 decode of **WLIT 93.9** self-reports facility **70042** at **41.8787, −87.6356**; the project's FCC metadata row for facility 70042 is **WLIT-FM at 41.878917, −87.635611** — **facility ID exact, coordinates ~24 m apart**. So the HD "Station location" field is the licensed transmitter site. *Scope: this cross-checks a reference HD decode against the FCC database; it does **not** decode HD from this project's own capture.*
- **Controlled NEGATIVE (`hd_decode_attempt.py`):** decoding HD straight out of `capture02.sink` gives **zero synchronisation across ~150 attempts** (7 strongest stations × both spectral orientations × a 12.49–12.57 MHz fs grid × coherent two-antenna combining, ~+3 dB). A **positive control** (nrsc5 decodes its own bundled sample) and a **pipeline control** (that sample round-trips through this exact resampler + cu8 packer and still decodes) both pass — so this is **SNR-limited** (the digital sits ~20–40 dB under the analog on a wideband survey capture), **not a tooling bug**. Pulling coordinates end-to-end needs a dedicated, higher-gain, single-station capture.
- **Presence check (`hd_sideband_check.py`, REPORTED / inconclusive):** looking for the ±129–199 kHz IBOC plateaus in the PSD is **adjacent-channel-contaminated** on the dense 200 kHz FM grid, so per-station PSD verdicts are unreliable; the decoder-in-the-loop test above is authoritative (and negative).

![HD self-report vs FCC licensing data — facility 70042 matches to ~24 m](research/figures/hd_match.png)

```bash
python scripts/hd_match_figure.py                       # self-contained figure, no capture needed
python scripts/hd_sideband_check.py                     # PSD presence check (streams one window)
python scripts/hd_decode_attempt.py --carrier 91.408 --nrsc5 /path/to/nrsc5   # needs scipy + nrsc5
```
`hd_match.png` is committed; `hd_sideband_check.png` is generated at runtime. Full write-up: [`research/HD_GROUND_TRUTH.md`](research/HD_GROUND_TRUTH.md).

**6. Retraction — "HD beats analog" was an artifact (`hd_vs_analog.py`).**
An earlier headline (HD inter-antenna coherence ≥ analog for 6 of 7 stations; WLQI analog ≈ 0.46 vs HD ≈ 0.99) is **withdrawn**. Re-run with a contamination guard, **0 of 7 "HD" detections are plausible IBOC** — all 7 are adjacent-channel leakage (a *one-sided* sideband **+2 to +37 dB above** the host carrier, impossible for a station's own HD, which is symmetric and sits ~10–20 dB *below* its carrier). The coherence method itself was sound (bandwidth-matched, 400 Welch segments); the confound was spectral contamination. The tool and its honest scope are documented under **HD vs. Analog Coherence** below.

### What is NOT established yet

Stated plainly so nothing above is over-read:
- **No absolute AoA accuracy.** No measured angle has ever been compared against an independently known transmitter bearing. The `simulate_aoa` → estimator check only recovers an *injected* angle (a convention/consistency unit test), which is not evidence of real-world accuracy.
- **No real-world localization / receiver fix.** One stationary capture, correlated windows, and FM stations at a single receiver do not form independent intersections for an unknown emitter. The positioning tools run against **synthetic** ground truth and against this capture; a real fix needs recorded receiver GPS + baseline azimuth (not yet captured).
- **The 0.8318 m two-antenna baseline is REPORTED, not VERIFIED.** A one-antenna splitter, or two chains with a fixed cable-phase offset, would look identical in the cross-spectrum; confirming a real spatial baseline needs an antenna-swap capture or one surveyed known-bearing source.
- **Sample rate is provisional** (~12.5 MHz, pilot-pinned, not independently certified), so absolute station IDs are provisional — though bearings are only weakly sensitive to it (each shifts well under ~1° across the plausible 10–15 MHz range).
- **One capture only** (`sample.sink` is a byte-prefix of `capture02.sink`).
- **Reproducibility.** The committed `output/multistation_aoa_calibrated.csv` and plots come from an **older run and a 31-column schema (center 98 MHz)**, while the current binary emits the 38-column FCC-geometry schema at center 95.5 MHz; captures are git-ignored and un-checksummed. Regenerate results from your own capture with the current build rather than citing the committed example numbers.

### Acceptance tests (honesty guards)

`tests/test_acceptance.py` turns the AoA conventions and honesty guards into runnable checks (numpy-only, no hardware or captures): plane-wave angle recovery, out-of-range phase → NaN (not a fabricated angle), channel-swap sign flip, circular vs naive wrapped-mean, pure noise → no spurious coherence, and bearings-only resection being well-conditioned under good geometry but degenerate (huge GDOP) for parallel bearings. **7/7 pass** as of the last report.
```bash
python tests/test_acceptance.py          # or: python -m pytest tests/test_acceptance.py
```

## Updated Folder Structure
```
ie497_hls_sdr_aoa/
├── build/               # CMake build output (gitignored, regenerable)
├── data/                # Input data / metadata
│   ├── chicago_fm_station_metadata.csv      # Active FM station metadata (FCC-sourced)
│   ├── chicago_fm_station_metadata_erp.csv  # ERP-weighted station selection
│   ├── fmq.kml                              # FCC FM Query geographic export
│   ├── capture02.sink                       # Main dual-channel IQ capture (gitignored, ~10 GB)
│   ├── sample.sink                          # Dual-channel IQ used by the MATLAB pipeline (gitignored)
│   └── shortcapture_100mHz.iq               # Short single-channel RTL-SDR capture
├── src/                 # C++ pipeline + analysis utilities
│   ├── analyze_multistation_aoa.cpp         # Main multi-station AoA pipeline
│   ├── analyze_gr_sink_fft.cpp / _phase.cpp # Single-capture FFT / phase inspectors
│   ├── fft.cpp/.h, math_utils.cpp/.h        # FFT + math core
│   ├── gr_complex_sink_reader.*, iq_file_reader.*   # Capture readers
│   └── golden.*, signal_gen.*, frequency_sweep.*    # CPU golden reference + synthetic IQ
├── hls/                 # Vitis/Vivado HLS kernel, testbench, run_hls.tcl
├── matlab/              # MATLAB validation
│   └── aoa_matlab_pipeline.m                # Raw IQ -> station isolation -> chunk correlation -> AoA
├── scripts/             # Python / MATLAB tooling
│   ├── fetch_fcc_fm.py                      # FCC FM Query import (GPS/ERP/HAAT); ERP-weighted selection
│   ├── build_chicago_stations.py            # Legacy metadata scrape/merge
│   ├── simulate_aoa.py                      # Ground-truth validation, error/aliasing sweep, MUSIC, aperture
│   ├── navigate_without_gps.py              # Bearing resection, ambiguity resolver, self-calibration
│   ├── multipath_probe.py                   # Per-subband multipath diagnosis
│   ├── hd_vs_analog.py                      # HD-vs-analog inter-channel coherence probe
│   ├── hd_sideband_check.py                 # IBOC digital-sideband presence check
│   ├── hd_decode_attempt.py                 # NRSC-5 decode attempt (controlled negative)
│   ├── hd_match_figure.py                   # HD self-report vs FCC ground-truth figure
│   ├── rf_direction_panorama.py             # RF direction panorama over the FM band
│   ├── rf_bearing_tracks.py                 # Per-station bearing tracks over time
│   ├── spatial_null.py                      # Spatial-null / mirror-ambiguity probe
│   ├── phase_offset.py                      # Inter-channel phase-offset stability
│   ├── plot_multistation_aoa.py, plot_results.py    # Plotting
│   └── visualize_aoa.m                      # MATLAB AoA visualization
├── research/            # Provenance-tagged analysis of the real capture
│   ├── REPORT.md, findings.md               # Platform audit; provenance-tagged findings + retractions
│   ├── PANORAMA.md, PHASE_OFFSET.md         # Direction panorama + sample-rate pinning; phase-offset stability
│   ├── HD_GROUND_TRUTH.md                   # HD Radio as per-station ground truth (facility-ID + ~24 m match)
│   ├── 00_inventory.md, 01_questions_and_hypotheses.md
│   ├── experiments/                         # pin_fs_pilot.py, pin_sample_rate.py
│   └── figures/                             # Generated analysis figures (PNG)
├── tests/
│   └── test_acceptance.py                   # AoA-convention + honesty-guard acceptance tests
├── output/              # Generated results (multistation_aoa_calibrated.csv) and plots/
├── CMakeLists.txt       # Build configuration
└── README.md            # Project documentation
```

## Features
1. **CPU Golden Reference**:
   - Implements a CPU-based AoA estimator for verification.
   - Includes FFT and signal generation utilities.

2. **HLS Kernel**:
   - High-Level Synthesis (HLS) kernel for FPGA implementation.
   - Configurable for carrier frequency and antenna spacing.

3. **Frequency Sweep**:
   - Generates synthetic IQ data for multiple carrier frequencies.
   - Outputs results to CSV for MATLAB visualization.

4. **RTL-SDR Integration**:
   - Captures real RF IQ data using RTL-SDR.
   - Processes IQ data to detect the strongest frequency component.

5. **MATLAB Raw IQ Debug Pipeline**:
   - Loads the raw two-channel GNU Radio `.sink` capture directly.
   - Splits RX0/RX1 interleaved IQ samples.
   - Isolates one station using frequency shifting and lowpass filtering.
   - Uses chunk-wise correlation instead of a single global peak so unstable/noisy chunks can be rejected.
   - Converts the stable mean phase difference into an AoA estimate.

## Steps to Set Up and Run the Project

### 1. Clone the Repository
```bash
git clone <repository-url>
cd ie497_hls_sdr_aoa
```

### 2. Build the Project
```bash
mkdir -p build
cd build
cmake ..
cmake --build .
```

> The CPU pipeline builds with no extra dependencies. The HLS testbench target (`aoa_tb`) additionally needs Xilinx Vitis/Vivado HLS headers (`ap_axi_sdata.h`, `hls_stream.h`), which ship only with a Xilinx toolchain install. CMake automatically detects whether those headers are present and **skips `aoa_tb` when they are not** (e.g. on macOS), so the rest of the build still succeeds. HLS synthesis is run separately via `hls/run_hls.tcl` in Vitis HLS. To force-build the testbench, point CMake at the headers with `-DXILINX_HLS_INCLUDE_DIR=/path/to/Vitis_HLS/include` (or set `$XILINX_HLS`).

### 3. Capture IQ Data with RTL-SDR
Run the following command on your VM to capture IQ data:
```bash
timeout 3 rtl_sdr -d 0 -f 100000000 -s 2048000 shortcapture_100mHz.iq
```
- Captures 3 seconds of RF data at 100 MHz with a sample rate of 2.048 MS/s.
- The output file will be saved as `shortcapture_100mHz.iq`.

### 4. Transfer the IQ File
Transfer the captured IQ file to your local machine:
```bash
scp user@host:/path/to/shortcapture_100mHz.iq /path/to/ie497_hls_sdr_aoa/data/
```

### 5. Run the Demos

#### Frequency Sweep Demo
```bash
./output/aoa_demo --sweep --csv data/sweep_results.csv
```
- Runs a frequency sweep and outputs results to a CSV file for MATLAB visualization.

#### Live FFT Demo
```bash
./output/live_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
```
- Processes the IQ file, runs FFT, detects the strongest peak, and prints the estimated frequency.

#### IQ FFT Demo
```bash
./output/iq_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
```
- Reads the IQ file, converts unsigned 8-bit interleaved IQ data into `std::complex<float>`, runs FFT, detects the strongest peak, and prints the estimated frequency.

#### analyze_gr_sink_fft

This utility analyzes a GNU Radio `.sink` file and performs FFT analysis on the RX0 and RX1 channels.

##### Usage
```
./output/analyze_gr_sink_fft <file_path> <sample_rate_hz>
```

- `<file_path>`: Path to the `.sink` file to analyze.
- `<sample_rate_hz>`: Sample rate in Hz.

##### Functionality
1. Reads the first 1,000,000 complex samples from the specified `.sink` file.
2. Splits the interleaved samples into RX0 and RX1 channels.
3. Takes the first 8192 samples from each channel.
4. Runs FFT on RX0 and RX1 samples using the existing `fft_inplace` function.
5. Finds the top 5 FFT peak bins for each channel by magnitude.
6. Converts the bins to frequency offsets using the provided sample rate and FFT length.
7. Prints the following:
   - RX0 top 5 bins, magnitudes, and frequency offsets.
   - RX1 top 5 bins, magnitudes, and frequency offsets.
   - Average power of RX0 and RX1 samples.

##### Example
```
./output/analyze_gr_sink_fft data/capture02.sink 1000000
```
This will analyze the file `data/capture02.sink` with a sample rate of 1 MHz.

### analyze_gr_sink_phase

This utility analyzes a GNU Radio `.sink` file to compute the phase difference between RX0 and RX1 channels.

#### Usage
```
./output/analyze_gr_sink_phase <file_path> <sample_rate_hz> [<rf_center_hz> <antenna_spacing_m>]
```

- `<file_path>`: Path to the `.sink` file to analyze.
- `<sample_rate_hz>`: Sample rate in Hz.
- `<rf_center_hz>` (optional): RF carrier frequency in Hz.
- `<antenna_spacing_m>` (optional): Distance between antennas in meters.

#### Functionality
1. Reads the first 1,000,000 complex samples from the specified `.sink` file.
2. Splits the interleaved samples into RX0 and RX1 channels.
3. Takes the first 8192 samples from each channel.
4. Runs FFT on RX0 and RX1 samples using the existing `fft_inplace` function.
5. Finds the strongest shared peak bin (excluding DC and first few bins).
6. Computes the phase difference (`dphi`) between RX0 and RX1 at the peak bin.
7. Prints:
   - FFT length
   - Peak bin
   - Frequency offset
   - RX0 magnitude at peak
   - RX1 magnitude at peak
   - Phase of RX0 (phi0)
   - Phase of RX1 (phi1)
   - Phase difference (dphi) in radians and degrees

8. Optionally estimates AoA if RF carrier frequency and antenna spacing are provided:
   - Computes wavelength (`lambda = c / rf_center_hz`).
   - Computes AoA using `theta = asin((dphi * lambda) / (2 * pi * antenna_spacing_m))`.

#### Example
```
./output/analyze_gr_sink_phase data/capture02.sink 1000000
```
This will analyze the file `data/capture02.sink` with a sample rate of 1 MHz and print the phase difference.

```
./output/analyze_gr_sink_phase data/capture02.sink 1000000 2.4e9 0.1
```
This will additionally estimate the AoA using an RF carrier frequency of 2.4 GHz and an antenna spacing of 0.1 meters.

## AoA Estimation Formula

Angle of Arrival is computed using the phase difference between two spatially separated receivers:

θ = asin((Δφ · λ) / (2πd))

Where:
- Δφ = phase difference between RX0 and RX1
- λ = wavelength (c / frequency)
- d = antenna spacing

This relationship enables conversion from phase delay to physical direction.

## Metadata Sources

The project integrates real-world FM station metadata to enhance AoA analysis. Metadata now comes from the authoritative FCC database, with the legacy web-scrape kept as a fallback:
- **FCC FM Query** (primary): Authoritative licensed-station records including transmitter GPS, ERP, HAAT, station class, and license status.
- **RadioLineup** (legacy): Scraped source for station frequencies and callsigns.
- **WorldRadioMap** (legacy): Scraped source for additional station details.

### FCC FM Database Import (Primary Source)
- **Script**: `fetch_fcc_fm.py`
- **Why**: The legacy scrapers leave `hd_radio` and `has_repeaters_or_boosters` as `UNKNOWN` and carry no transmitter coordinates, even though the C++ trust gate depends on those fields. The FCC FM Query is the authoritative source and also provides the transmitter GPS needed to compute a true bearing to each station.
- **Data Source**: FCC FM Query pipe-delimited text output (`list=4`), the current authoritative source now that CDBS is frozen.
  ```
  https://transition.fcc.gov/fcc-bin/fmq?state=IL&serv=FM&freq=0.0&fre2=107.9&list=4
  ```
- **Functionality**:
  - Downloads the FM Query text output per state (default: IL; add `IN,WI` for the full metro).
  - Parses callsign, frequency, transmitter GPS (DMS → decimal), ERP, HAAT, station class, and license status.
  - Filters to stations within a radius (default 75 mi) of a reference point (default: downtown Chicago) using a haversine distance.
  - Selects, per 0.1 MHz channel, the transmitter with the highest predicted received power (ERP combined with a log-distance path-loss model and an antenna-height term), because the receiver hears the strongest co-channel signal rather than merely the nearest. Channels whose two strongest candidates fall within a small margin are flagged `use_for_aoa=NO` as co-channel-ambiguous. The legacy nearest-transmitter behavior remains available via `--select closest`.
  - Writes `data/chicago_fm_station_metadata.csv` (backing up any existing file to `.csv.bak`). The first nine columns match the schema the C++ loader already reads; GPS/ERP/HAAT columns are appended after, so the existing pipeline is unaffected.

#### Usage
```bash
cd scripts
python fetch_fcc_fm.py --states IL,IN,WI --radius-miles 75
```

#### Parameters
- `--states`: comma-separated state codes to query (default: `IL`). Add `IN,WI` to include nearby out-of-state transmitters that a Chicago receiver still hears.
- `--service`: FCC service code (default: `FM` = full power; `FL` = LPFM, `FX` = translator, `FB` = booster).
- `--radius-miles`: keep stations within this distance of the reference point (default: `75`).
- `--ref-lat` / `--ref-lon`: reference latitude/longitude for the distance and bearing (default: downtown Chicago). Set these to the receiver location to make `bearing_from_ref_deg` the true transmitter bearing.
- `--output`: output CSV path (default: `data/chicago_fm_station_metadata.csv`).
- `--raw-file`: parse a locally saved FM Query text file instead of fetching over the network (useful behind restrictive networks).
- `--select`: per-channel selection strategy — `strongest` (default; the ERP/distance/HAAT received-power model, matching what the receiver actually hears) or `closest` (the legacy nearest-transmitter behavior).
- `--path-loss-n`: path-loss exponent for the received-power model (`2` = free space, approximately `2.8` for a typical VHF metro; default `2.8`).
- `--ambiguity-db`: if the strongest and runner-up co-channel candidates fall within this many decibels, the channel is flagged `use_for_aoa=NO` (default `3.0`).

#### Extended Metadata Columns
The existing nine columns are preserved. The following are appended:
- `lat`, `lon`: transmitter latitude/longitude in decimal degrees.
- `erp_kw`: effective radiated power in kW.
- `haat_m`: height above average terrain in meters.
- `fcc_class`: FCC station class (A, B1, B, C3 … C0).
- `fcc_status`: license status (LIC / CP / APP).
- `distance_mi`: great-circle distance from the reference point.
- `bearing_from_ref_deg`: bearing from the reference point to the transmitter.
- `facility_id`, `licensee`: FCC facility ID and licensee name.

### Legacy Metadata Processing
- **Script**: `build_chicago_stations.py`
- **Functionality**:
  - Scrapes station data from RadioLineup and WorldRadioMap.
  - Deduplicates and merges rows by FM frequency, preferring RadioLineup when available.
  - Cleans and validates callsigns, rejecting translators and fake rows.
  - Outputs a robust metadata CSV: `data/chicago_fm_station_metadata.csv`.

### Why Metadata Matters
- **Station Identification**: Matches detected frequencies to real stations.
- **Filtering**: Ensures only valid stations are used for AoA.
- **Visualization**: Enables station-aware plots with meaningful labels.
- **Ground Truth**: Transmitter GPS enables a true bearing to each station for validating and calibrating the AoA estimate.

## Commands Used
1. **Capture IQ Data**:
   ```bash
   timeout 3 rtl_sdr -d 0 -f 100000000 -s 2048000 shortcapture_100mHz.iq
   ```

2. **Build the Project**:
   ```bash
   mkdir -p build
   cd build
   cmake ..
   cmake --build .
   ```

3. **Run the Demos**:
   - Frequency Sweep:
     ```bash
     ./output/aoa_demo --sweep --csv data/sweep_results.csv
     ```
   - Live FFT:
     ```bash
     ./output/live_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
     ```
   - IQ FFT:
     ```bash
     ./output/iq_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
     ```
   - Analyze GNU Radio Sink FFT:
     ```bash
     ./output/analyze_gr_sink_fft data/capture02.sink 1000000
     ```
   - Analyze GNU Radio Sink Phase:
     ```bash
     ./output/analyze_gr_sink_phase data/capture02.sink 1000000
     ```
     ```bash
     ./output/analyze_gr_sink_phase data/capture02.sink 1000000 2.4e9 0.1
     ```

## Quick Start

Start from the project directory (`ie497_hls_sdr_aoa`). After the build step you stay
in `build/`, and every command below runs from there using `../` paths — no jumping
between directories.

```bash
# Build
mkdir -p build && cd build
cmake ..
cmake --build .

# (you are now in build/; the commands below are relative to build/)

# 1. Fetch station metadata from the FCC (writes ../data/chicago_fm_station_metadata.csv)
python ../scripts/fetch_fcc_fm.py --states IL,IN,WI --radius-miles 75

# 2. Run the multi-station AoA pipeline (reads ../data, writes ../output)
../output/analyze_multistation_aoa ../data/capture02.sink 12500000 95500000 0.8318 100 10

# 3. Generate plots
python ../scripts/plot_multistation_aoa.py
```


## MATLAB Raw IQ AoA Debug Pipeline

A MATLAB validation path was added under `matlab/aoa_matlab_pipeline.m`. This script is separate from the C++ multi-station pipeline and is meant to directly inspect the raw SDR capture before too much processing changes the signal.

The C++ pipeline already performs station detection, metadata matching, phase extraction, calibration, and multi-station AoA estimation. However, the MATLAB script was added as a debugging/validation path because it is easier to visually inspect the raw IQ data, FFTs, filtered station signal, correlation strength, and phase stability in MATLAB.

The main reasoning is:

- AoA depends on the phase relationship between RX0 and RX1.
- If the raw IQ is processed too aggressively before phase extraction, the phase relationship can become less trustworthy.
- Looking at the raw two-channel IQ directly helps verify whether the signal is actually present and whether both receive channels see the same station.
- A single strongest correlation value can be misleading if only one chunk is clean or if noise dominates a section of the capture.
- Chunk-wise correlation gives a better view of phase stability over time.
- Filtering out low-score chunks avoids using weak/noisy regions in the AoA estimate.

### Input File Used

The current MATLAB script reads:

```matlab
iq_file = 'data/sample.sink';
```

The file is treated as raw two-channel interleaved float32 IQ data in this format:

```text
rx0_I, rx0_Q, rx1_I, rx1_Q, rx0_I, rx0_Q, rx1_I, rx1_Q, ...
```

This is why the parser separates the data as:

```matlab
rx0 = raw(1:4:end) + 1j * raw(2:4:end);
rx1 = raw(3:4:end) + 1j * raw(4:4:end);
```

### Current MATLAB Configuration

```matlab
center_freq_hz = 95.5e6;
sample_rate_hz = 5e6;
antenna_spacing_m = 32.75 * 0.0254;
f0_norm = 0.05;
bw_norm = 0.005;
chunk_len = 65536;
score_threshold = 8;
```

Meaning:

- `center_freq_hz = 95.5e6`: SDR center frequency is 95.5 MHz.
- `sample_rate_hz = 5e6`: capture sample rate is 5 MSPS.
- `antenna_spacing_m = 32.75 * 0.0254`: antenna spacing converted from inches to meters, approximately 0.8318 m.
- `f0_norm = 0.05`: normalized station offset selected from the spectrum/waterfall-style inspection.
- `bw_norm = 0.005`: lowpass bandwidth used after shifting the selected station to baseband.
- `chunk_len = 65536`: number of samples per correlation chunk.
- `score_threshold = 8`: minimum correlation score required for a chunk to be trusted.

### MATLAB Pipeline Steps

1. **Load raw IQ**
   - Opens `data/sample.sink` as binary float32 data.
   - Prints the number of float values loaded.

2. **Parse RX0/RX1**
   - Splits the interleaved capture into two complex streams.
   - RX0 and RX1 are trimmed to the same length.

3. **Raw FFT check**
   - Computes an FFT for RX0 and RX1.
   - Plots both spectra to verify that both channels contain comparable station content.

4. **Station isolation**
   - Multiplies both channels by a complex exponential to shift the selected station offset to baseband.
   - Applies a lowpass filter to isolate that station.

5. **Filtered FFT check**
   - Plots the filtered RX0 and RX1 spectra.
   - Confirms whether the selected station was actually isolated.

6. **Chunk-wise correlation**
   - Splits the filtered signal into chunks.
   - For each chunk, computes:

```matlab
c = sum(x0 .* conj(x1));
phases(k) = angle(c);
scores(k) = abs(c);
```

   - `angle(c)` gives the phase difference between RX0 and RX1 for that chunk.
   - `abs(c)` gives the strength/reliability of the correlation for that chunk.

7. **Good chunk filtering**
   - Keeps only chunks where:

```matlab
good_idx = scores > score_threshold;
```

   - This prevents low-quality chunks from affecting the final phase estimate.

8. **Circular mean phase**
   - Uses a circular mean instead of a normal arithmetic mean:

```matlab
mean_phase = angle(mean(exp(1j * good_phases)));
```

   - This matters because phase wraps around at `-pi` and `pi`.

9. **Phase to AoA conversion**
   - Converts the mean phase into an angle using:

```text
theta = asin((lambda * mean_phase) / (2 * pi * antenna_spacing_m))
```

   - If the asin input is outside `[-1, 1]`, the script warns that the result is physically invalid without calibration or phase wrapping.

### MATLAB Plots Generated

The MATLAB script generates the following debug plots:

- **Raw RX0 vs RX1 FFT**: verifies the original spectrum in both channels.
- **Filtered RX0 vs RX1**: verifies that the selected station was isolated.
- **Chunk-wise Correlation Strength**: shows which chunks are strong enough to trust.
- **Chunk-wise Phase**: shows the phase estimate per chunk.
- **Filtered Phase: Good Chunks Only**: shows only the phase values that passed the correlation threshold.

### Current MATLAB Run Summary

The current run loaded the raw `.sink` file successfully and produced a usable AoA estimate from the good chunks:

```text
Loaded 52428800 float32 values
RX0 samples: 13107200
RX1 samples: 13107200
Good chunks: 19 / 200
Mean phase: -0.494842 rad
Std phase: 0.021488 rad
asin input value: -0.297413
Estimated AoA: -17.3023 degrees
```

Expanded summary:

```text
Center freq: 95.500 MHz
Sample rate: 5.000 MHz
Antenna spacing: 0.8318 m
Station offset f0_norm: 0.0500 cycles/sample
Mean phase: -0.494842 rad
Std phase: 0.021488 rad
AoA theta: -17.3023 deg
```

### Interpretation of the MATLAB Result

The result is meaningful because the script found 19 strong chunks out of 200 total chunks. Those 19 chunks produced a very tight phase distribution with a standard deviation of approximately `0.0215 rad`, which means the trusted chunks were internally stable.

The estimated AoA from this isolated station was approximately:

```text
-17.3 degrees
```

This should be interpreted as a raw phase-based estimate from the current capture and selected station offset. It is useful for validation/debugging, but final direction accuracy still depends on calibration, antenna geometry, multipath, station identity, and whether the selected signal is actually the intended FM/HD station.

### Why Chunk Correlation Is Better Than One Global Correlation

Using one global correlation over the full capture can hide problems because the final value mixes clean signal regions, weak regions, silence/noise, and possible interference. Chunking makes the quality visible.

With chunking:

- Strong chunks can be selected.
- Weak chunks can be rejected.
- Phase stability can be checked visually.
- Bad sections of the capture do not dominate the final estimate.
- The standard deviation of good phases gives a sanity check for reliability.

This is why the MATLAB path uses `scores > score_threshold` before computing the final mean phase.

### Relationship to the C++ Pipeline

The MATLAB pipeline does not replace the C++ implementation. It validates the raw signal behavior and helps debug whether the two-channel SDR capture contains enough clean phase information for AoA.

The C++ pipeline is still the main multi-station path:

- It detects multiple candidate stations.
- It associates them with station metadata.
- It computes phase/AoA over time.
- It applies calibration and filtering.
- It exports metadata-enriched results to CSV.

The MATLAB script is mainly a simpler single-station raw-IQ inspection path.

### How to Run the MATLAB Pipeline

From the project root, run:

```matlab
matlab/aoa_matlab_pipeline.m
```

or open the file in MATLAB and press **Run**.

Make sure the IQ file path inside the script points to the correct file:

```matlab
iq_file = 'data/sample.sink';
```

## End-to-End Pipeline

The multi-station AoA estimation pipeline processes SDR IQ data through the following steps:

1. **.sink IQ Input**: Raw IQ data captured from SDR hardware.
2. **FFT**: Converts time-domain signals to the frequency domain to separate stations.
3. **Peak Detection**: Identifies candidate FM stations based on spectral peaks.
4. **Frequency Snapping**: Matches detected peaks to known FM frequencies.
5. **Metadata Matching**: Associates stations with real-world metadata (callsigns, frequencies, etc.).
6. **Phase Difference Calculation**: Computes Δφ between two receivers to estimate direction.
7. **Calibration**: Applies bias correction to account for hardware offsets.
8. **AoA Estimation**: Converts phase differences to angles of arrival.
9. **Filtering**: Removes noisy or unreliable stations to ensure stable results.

### Why Each Step Matters
- **FFT**: Separates stations in the frequency domain.
- **Metadata Matching**: Ensures detected stations are real and trustworthy.
- **Phase Difference**: Extracts directional information from signal delays.
- **Calibration**: Corrects hardware-induced phase offsets.
- **Filtering**: Removes weak/noisy signals for reliable AoA estimates.

## Run Multi-Station AoA (Main Pipeline)

```bash
cd build
../output/analyze_multistation_aoa ../data/capture02.sink 12500000 95500000 0.8318 100 10
```

### Parameters
- **Sample Rate**: `12500000` (~12.5 MSPS — a *provisional* pin from the 19 kHz FM stereo pilot, not independently certified; the documented 5 MHz is refuted and the earlier 15 MHz superseded. The raw inter-antenna phase is fs-independent and bearings shift well under ~1° across the plausible 10–15 MHz range, so direction results are robust to the exact rate — see `research/PANORAMA.md`.)
- **Center Frequency**: `95500000` (95.5 MHz)
- **Antenna Spacing**: `0.8318` (meters; the 32.75-inch array baseline)
- **Window Limit**: `100` (windows processed from the capture)
- **Number of Stations Tracked**: `10`

Note: The value `100` is a tuning parameter used for detection/windowing behavior and does not directly represent the FFT length (which is larger internally).

### Generate Plots

After the pipeline writes `output/multistation_aoa_calibrated.csv`, render the time-series plots and summary:

```bash
cd scripts
python plot_multistation_aoa.py
```

This reads the calibrated CSV and writes PNGs to `output/plots/` (AoA, phase difference, magnitude, frequency, and high-confidence AoA over time) plus a text summary `output/plots/aoa_summary.txt`. It also prints a console summary of the trusted and high-confidence stations.

> Plotting needs `numpy`, `pandas`, and `matplotlib`. Run it with a Python that has them installed. If your active environment (for example the GNU Radio conda env) is missing them, install them into it first:
> ```bash
> python -m pip install pandas matplotlib pillow
> ```
> Use `python -m pip` so the packages install into the same interpreter that runs the script. NumPy is pulled in automatically as a dependency. `pillow` is listed explicitly because some environments (e.g. a GNU Radio env that already ships a partial matplotlib) can be missing it, which surfaces as `ModuleNotFoundError: No module named 'PIL'`. If pip reports a package as *already satisfied* but the import still fails, a `PYTHONPATH` entry in your shell profile is exposing another Python's `site-packages` to pip; clear it for the install: `PYTHONPATH= python -m pip install pandas matplotlib pillow`. Afterwards `python ../scripts/plot_multistation_aoa.py` works directly. (If you instead use a separate virtual environment whose NumPy is shadowed by a `PYTHONPATH` entry in your shell profile, clear it for the run: `PYTHONPATH= /path/to/venv/bin/python plot_multistation_aoa.py`.)

## Validation and GPS-Free Positioning Toolkit

The core pipeline estimates an angle of arrival for each detected station. The tools in this section are built on top of that output to (1) verify the estimator against ground truth, (2) characterize its error, and (3) invert bearings into a receiver position — the project's objective of position estimation without GPS. Each tool is self-contained, depends only on NumPy (with Matplotlib for optional plots), and does not modify the C++ pipeline. Several can be exercised entirely from synthetic data, which decouples algorithm development from the availability of recorded hardware captures.

### AoA Simulation and Validation — `scripts/simulate_aoa.py`

Generates ground-truth test signals and validates the estimator. It provides three modes.

**`emit-iq`** writes a synthetic two-channel IQ file in the exact interleaved `complex64` layout that `analyze_multistation_aoa` reads (`rx0[0], rx1[0], rx0[1], rx1[1], …`), with one or more tones placed at chosen FM channels, each carrying a chosen true angle of arrival, plus optional additive noise and a per-channel calibration offset. Running the C++ estimator on the generated file therefore tests the entire chain against a known answer.

```bash
python scripts/simulate_aoa.py --rf-center 98e6 emit-iq --stations "99.1:0,103.5:25" --windows 20 --out data/sim_aoa.iq
```

**`sweep`** runs a NumPy replica of the estimator over ranges of angle and signal-to-noise ratio, reports the RMS error, and demonstrates spatial aliasing when the antenna spacing exceeds one half wavelength.

```bash
python scripts/simulate_aoa.py sweep
```

**`music`** implements an N-element MUSIC direction-of-arrival estimator alongside a conventional beamformer for comparison. On a two-element array it matches the phase-difference method, because an N-element array resolves at most N−1 sources; its advantage in separating closely spaced sources appears only as elements are added.

```bash
python scripts/simulate_aoa.py music --n-elements 4 --sources "18,24"
```

**`aperture`** models a synthetic aperture — one antenna stepped along a rail to N known positions, with a second antenna as a fixed phase reference — and shows how direction finding sharpens as positions are added (the beam narrows and closely spaced sources become resolvable). It quantifies the benefit of a movable baseline before that hardware exists, since a stationary scene plus a coherent reference lets the sequential measurements combine into one synthetic array.

```bash
python scripts/simulate_aoa.py aperture --positions 2,3,4,8,16 --sources "16,24"
```

### GPS-Free Positioning — `scripts/navigate_without_gps.py`

Converts bearings to known transmitters into a receiver position, and provides the supporting geodesy and calibration tools. It exposes four subcommands.

- **`validate`** — a synthetic ground-truth test of the position fix: it places a receiver, computes exact bearings to real transmitters, adds bearing noise, solves, and reports the position error and the geometric quality (GDOP).
- **`fix`** — runs on a real `analyze_multistation_aoa` output CSV: it aggregates each trusted station's angle over time, recovers a receiver position from the transmitter bearings, and reports how well the measured angles agree with a single geometry.
- **`resolve`** — a synthetic validation of the two-element left/right ambiguity resolver, which selects the correct one of each station's two candidate bearings using the known transmitter geometry.
- **`selfcal`** — solves jointly for the receiver location and array orientation that best explain the measured angles, with an optional `--ransac` pass that rejects outlier stations and reports the largest self-consistent subset.

```bash
python scripts/navigate_without_gps.py validate
python scripts/navigate_without_gps.py fix --csv output/multistation_aoa_calibrated.csv
python scripts/navigate_without_gps.py selfcal --csv output/multistation_aoa_calibrated.csv --ransac
```

The underlying model relates a station's true bearing β, the array baseline azimuth α, and the measured broadside angle θ by `sin θ = cos(β − α)`. Converting a measured angle to a compass bearing therefore requires the array orientation, which `selfcal` estimates from the data and which is otherwise fixed by aligning the baseline to a known direction.

### Multipath Diagnosis — `scripts/multipath_probe.py`

Reads the raw two-channel capture directly and measures how the inter-antenna phase varies across each station's occupied bandwidth. A clean direct-path signal produces an essentially constant angle across the band; frequency-selective variation that remains coherent across analysis windows indicates multipath or an analog channel-response mismatch. The per-station band spread serves as a physically motivated reliability metric for selecting stations.

```bash
python scripts/multipath_probe.py --iq data/capture02.sink --from-csv output/multistation_aoa_calibrated.csv --windows 300
```

### HD vs. Analog Coherence — `scripts/hd_vs_analog.py`

Tests, on an existing capture, whether HD (IBOC) sidebands correlate more cleanly between the two antennas than the analog FM core, and whether the analog correlation quality depends on program content. The metric is the inter-channel magnitude-squared coherence (MSC, 0–1): it reports, per station, the coherence of the carrier, the analog modulation skirts, and the HD sidebands, separates genuine IBOC energy from adjacent-channel leakage (by the sideband-vs-host power sign and symmetry), and runs a time-blocked "content test" checking whether the analog skirt correlates worse when the program is quiet. Analog FM is content-dependent — a quiet or steadily repetitive program correlates poorly — whereas HD's wideband OFDM would correlate consistently, so HD would be the cleaner AoA source where it is genuinely present; on this capture, though, the apparent HD-band energy was adjacent-channel leakage, not verified IBOC, so "HD detected" is only a spectral-energy test here. Analog remains useful for transmitter-geometry coverage.

```bash
python scripts/hd_vs_analog.py --iq data/capture02.sink --from-csv output/multistation_aoa_calibrated.csv --windows 400
```

> These tools require a Python environment with NumPy (and Matplotlib for the optional plots). See the environment note under **Generate Plots** if imports fail. The `fix`, `selfcal`, and `multipath_probe` tools expect a metadata-enriched CSV produced by the current `analyze_multistation_aoa` build (the appended transmitter-geometry columns).

## System Limitations

- AoA accuracy depends heavily on signal strength and SNR
- Multipath reflections can distort phase measurements
- Weak stations may appear in detection but fail filtering
- Metadata gaps (missing stations) can lead to unmatched frequencies
- **Absolute AoA accuracy on the real capture is UNKNOWN** — it has never been checked against an independently known transmitter bearing (see **What the Research Found**). The receiver GPS location and antenna baseline azimuth are UNKNOWN, so θ cannot yet be turned into a compass bearing.

These limitations reflect real-world RF environments and motivate filtering and calibration steps.

## Example Output

The pipeline produces:
- Per-station AoA estimates over time
- Calibrated phase differences
- Signal strength metrics
- Metadata-enriched station identification
- Transmitter geometry (GPS, ERP, HAAT, class, expected bearing) per station

Outputs are saved in:
output/multistation_aoa_calibrated.csv

### Transmitter Geometry Columns

When the metadata CSV is sourced from `fetch_fcc_fm.py`, each result row also carries the transmitter geometry pulled from the matched FCC record:
- `tx_lat`, `tx_lon`: transmitter latitude/longitude in decimal degrees.
- `erp_kw`, `haat_m`, `fcc_class`: effective radiated power, height above average terrain, and FCC station class.
- `expected_bearing_deg`: bearing from the reference point (set via `fetch_fcc_fm.py --ref-lat/--ref-lon`) to the transmitter.

### Bearing Validation and Positioning

`expected_bearing_deg` is the ground-truth direction to each station. With the metadata reference point set to the receiver array's GPS location, the measured `theta_calibrated_deg` can be compared directly against `expected_bearing_deg`. Several stations at known bearings can then be used to solve for the array orientation and phase bias jointly, replacing the single mean-phase calibration. This step requires the recorded receiver location and antenna baseline orientation for the capture.

The tooling for this comparison, for the joint orientation solve, and for inverting the bearings into a receiver position is provided in the **Validation and GPS-Free Positioning Toolkit** section (`navigate_without_gps.py`). It can be exercised now against synthetic ground truth and against recorded captures; supplying the recorded receiver location and antenna baseline orientation turns the result into a final receiver position.

## Key Observations

### Results
- Multiple stations are detected, but only a subset produce stable AoA.
- Strong signals result in stable angles, while weak signals are discarded.

### Example Insight
- **WCKL**: Consistently produces stable AoA (~55–62°) due to strong magnitude and low variance.

> **Read this as repeatability, not accuracy.** "Stable" means low variance within one capture, not a validated bearing: per [`research/findings.md`](research/findings.md), absolute AoA accuracy is **UNKNOWN** (no measured θ has been compared to an independently known transmitter bearing), and WCKL is one of the stations whose apparent "HD" energy was adjacent-channel leakage. See **What the Research Found** above.

## Cleaned Plot Descriptions

### Time-Series Plots
- **AoA vs Time**: `theta_calibrated_over_time.png`
- **Phase Difference vs Time**: `dphi_calibrated_over_time.png`
- **Signal Magnitude vs Time**: `rank1_magnitude_over_time.png`
- **Frequency vs Time**: `station_frequency_over_time.png`
- **High-Confidence AoA vs Time**: `high_confidence_aoa_by_station.png`

## Legacy / Debug Utilities (Optional)

### Frequency Sweep Demo
```bash
./output/aoa_demo --sweep --csv data/sweep_results.csv
```
- Runs a frequency sweep and outputs results to a CSV file for MATLAB visualization.

### Live FFT Demo
```bash
./output/live_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
```
- Processes the IQ file, runs FFT, detects the strongest peak, and prints the estimated frequency.

### IQ FFT Demo
```bash
./output/iq_fft_demo data/shortcapture_100mHz.iq 100000000 2048000
```
- Reads the IQ file, converts unsigned 8-bit interleaved IQ data into `std::complex<float>`, runs FFT, detects the strongest peak, and prints the estimated frequency.

## Appendix: GNU Radio Setup

This utility analyzes a GNU Radio `.sink` file and performs FFT analysis on the RX0 and RX1 channels.

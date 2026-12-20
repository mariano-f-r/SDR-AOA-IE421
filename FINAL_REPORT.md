# Final Project Report: SILSIM Development and Validation Report

**Repository reviewed:** `SDR-AOA-IE421`  
**Status date:** 20 December 2026

## 1. Project scope

This repository contains two related but independent SDR angle-of-arrival projects:

1. **FM / HLS AoA** in [`ie497_hls_sdr_aoa/`](ie497_hls_sdr_aoa/): continuous FM broadcast signals, a two-channel receiver, CPU/HLS AoA processing, and analysis of real IQ captures.
2. **ADS-B AoA** in [`ie497_adsb_aoa/`](ie497_adsb_aoa/): intermittent 1090 MHz aircraft bursts, decoded aircraft positions, and phase-based calibration and analysis.

**SILSIM** means the geographic software-in-the-loop simulation in the FM project. It is an added simulation and validation path. It is distinct from the preexisting measured-data pipeline: SILSIM synthesizes IQ from selected station metadata, a configured receiver location and antenna orientation, propagation assumptions, and simulated paths. The real-capture pipeline processes recorded IQ from hardware. SILSIM can check conventions and exercise the AoA processing path against known injected geometry; it does not establish real-world AoA accuracy or replace a surveyed hardware measurement.

The detailed FM capture findings remain in [`ie497_hls_sdr_aoa/research/REPORT.md`](ie497_hls_sdr_aoa/research/REPORT.md), [`findings.md`](ie497_hls_sdr_aoa/research/findings.md), and the linked research notes. The ADS-B project's dated evidence is in [`ie497_adsb_aoa/docs/LOG.md`](ie497_adsb_aoa/docs/LOG.md).

## 2. Existing code before SILSIM

The FM project's original processing path reads a GNU Radio two-channel capture, isolates FM stations, estimates inter-channel phase, and turns it into a relative AoA. The repository also has a CPU golden reference and an HLS implementation/testbench. Its core AoA relation is based on

$$
\theta = \arcsin\left(\frac{\Delta\phi c}{2\pi f d}\right)
$$

where the phase is measured between the two receive channels and the angle is relative to the antenna baseline convention. The FM project uses a reported 0.8318 m baseline and a provisional sample-rate estimate near 12.5 MHz. Bearings are relative and uncalibrated; the array has a mirror ambiguity. See the FM project's agent guide and research report for measurement caveats.

The ADS-B project uses the same general inter-channel phase idea for decoded bursts, but its data format, frequency, geometry, scripts, and evidence are separate. It uses ADS-B positions as conditional truth/calibration. Its results should not be attributed to SILSIM or to the FM capture analysis.

## 3. SILSIM design and capabilities

SILSIM is implemented primarily by `src/geographic_sil_simulation.cpp`, `src/rays.cpp`, `src/sil_receiver.cpp`, and `src/sil_waveform.cpp` within `ie497_hls_sdr_aoa`.

- **Geographic configuration:** receiver latitude/longitude, antenna angle, station CSV, simulation radius, ray count, RF center/sample rate, and output IQ path are configurable from the CLI.
- **Station propagation:** `make_wavefront()` derives station-to-receiver range and free-space path loss from station frequency and ERP. It applies the project's ERP-to-EIRP factor and, for supported ranges, Longley–Rice/ITM area-mode loss. Current ITM inputs use generic climate, refractivity, receiver height, and terrain-irregularity assumptions; there is no per-link elevation profile or measured terrain database in this calculation.
- **Ray geometry:** stations outside the simulation region produce an incoming arc of rays; stations within it radiate rays around the transmitter. Rays carry wavelength, phase/path state, and a power value.
- **Buildings and multipath:** `scripts/fetch_buildings.py` obtains OSM building footprints and converts them to a receiver-local frame. The C++ ray tracer models wall reflection/transmission and diffraction paths. Missing OSM heights use a configurable default (40 m in the current CLI). This is a simplified 2D horizontal geometry model, not a full 3D electromagnetic solver.
- **Waveforms and IQ:** station waveforms use synthetic FM tones by default, with optional file-based waveform input. The receiver combines station/ray contributions at two antenna positions, adds receiver noise, applies output scaling, and writes interleaved two-channel IQ.
- **Default signal settings:** the generated waveform is an FM MPX composite with synthetic left/right program audio, 19 kHz stereo pilot, 38 kHz stereo subcarrier, and a simulated RDS/RBDS subcarrier. The current default FM deviation is 75 kHz. Building multipath is enabled by default, with automatic OSM fetching; unknown OSM building heights default to 40 m; receiver height defaults to 1.5 m; the relative noise floor defaults to −40 dB. Multipath output uses a sparse tapped-delay line for per-ray excess delay.
- **Downstream checks:** `tests/test_golden_sil.cpp` can analyze generated float IQ and print expected versus calculated station angles and errors. `scripts/rf_direction_panorama.py` produces a frequency-versus-relative-bearing panorama from IQ.

SILSIM's propagation, waveform, and ray settings are simulation inputs. Agreement between generated IQ and its configured station geometry is a controlled consistency result, not independent evidence that the physical receiver has the same accuracy.

## 4. Development history from Git

The recent commit history records the main SILSIM additions and integration:

| Commit | Contribution |
| --- | --- |
| `34874de` — “so like p6 baseline implentation should be good, we need to work on testing” | Establishes the Part 6 baseline and calls out testing as the next step. |
| `8a651a7` — “adding back attenuation + longley-rice” | Adds/reinstates distance attenuation and Longley–Rice/ITM propagation work. |
| `1e5f479` — “initial OSM support” | Introduces OSM building support for the simulation. |
| `ef00f95` — “waveform generation” | Adds generated station waveforms for IQ synthesis. |
| `3caba3f` — “multipath fixed” | Integrates and fixes multipath behavior. |
| `f5e5d1b` — “power fix” | Revises ray power handling and waveform-test behavior. |
| `c00f391` — “more accurate multipath” | Refines the multipath implementation. |
| `3644570` — merge of `multipath2` | Integrates the multipath work into the main branch. |

The history is useful for understanding why SILSIM exists alongside, rather than as a replacement for, the measured-data path. It also shows that power allocation and multipath have been iterative areas of development.

## 5. Example SILSIM workflow

From `ie497_hls_sdr_aoa/`, a Windows PowerShell build using `g++` can be run as:

~~~powershell
$itm = Get-ChildItem third_party/itm/src -Filter *.cpp | ForEach-Object { $_.FullName }
g++ -std=c++17 -O2 -Isrc -Ihls -Ithird_party/itm/include `
  src/geographic_sil_simulation.cpp src/buildings.cpp src/fm_stations.cpp `
  src/rays.cpp src/sil_receiver.cpp src/sil_waveform.cpp $itm `
  -o output/geographic_sil_simulation.exe
~~~

Example 5 km simulation:

~~~powershell
.\output\geographic_sil_simulation.exe --lat 41.8876 --lon -87.6268 `
  --angle 45 --nrays 2000 --radius 5000 `
  --stations data/chicago_fm_station_metadata_erp.csv `
  --output output/geographic_sil_capture.iq
~~~

Then analyze the generated IQ:

~~~powershell
python scripts/rf_direction_panorama.py `
  --iq output/geographic_sil_capture.iq `
  --fs 12500000 --center 95500000 --spacing 0.8318 `
  --nfft 8192 --nwin 150 --chunks 10 `
  --labels data/chicago_fm_station_metadata_erp.csv `
  --csv-out research/figures/panorama_sil.csv `
  --out research/figures/rf_direction_panorama_sil.png
~~~

The 5 km run needs building data for that radius if multipath is enabled. Automatic OSM fetching has recently failed because Overpass endpoints returned errors and one endpoint's TLS certificate was rejected by Python. A cached 1 km building file exists for the example location but does not cover the full 5 km region. `--no-buildings` allows a line-of-sight-only run; it disables building multipath.

## 6. Evidence and known limitations

- The generated direction panorama artifacts `research/figures/panorama_sil.csv` and `rf_direction_panorama_sil.png` are present in the FM project. The CSV contains eight carrier rows with high reported coherence and small core spreads. The artifact alone does not record enough run metadata to treat it as a reproducible benchmark.
- The working tree now also contains a 5 km OSM building cache for (41.8876, −87.6268), a 20 MB `output/geographic_sil_capture.iq`, and regenerated panorama output. Their modification times are 19:38, 19:57, and 19:58 on 20 December 2026, respectively. The earlier Overpass/TLS failure was followed by these artifacts, so the initial failed command should not be described as the final run status. No run log was found to confirm every exact CLI option used to produce the later files.
- A prior CPU golden-reference run was reported at about **0.3892° RMSE over 45 stations** for generated SIL IQ. This is an injected-geometry consistency check: expected angles come from the simulation setup. It is not a blind real-world accuracy measurement.
- A station-power check run during development confirmed that the wavefront attenuation model gives very different received powers for near and far examples (about 0.51 dBm versus −70.00 dBm in that test). The corresponding temporary test source was later removed; the current CMake file still lists a `test_station_power` target, so that target should be reconciled with the checked-out test files before relying on it.
- OSM availability and Python TLS trust can block a multipath run before IQ generation, as happened on the first reported 5 km attempt. A 5 km building cache and later IQ/panorama artifacts are now present, but reproducibility still needs a saved run command and configuration.
- Power allocation is an active modeling concern. Current `rays.cpp` assigns the attenuated wavefront power to every constructed ray, while the restored receiver version still uses positive ray power as its hit indicator. Since all rays are assigned positive power, that receiver check no longer distinguishes rays that hit the reception sphere from misses. This needs a receiver-side hit-selection update before the current per-ray power semantics are considered correct end-to-end.
- Terrain attenuation is an ITM area-mode estimate using generic parameters. It is not a terrain-profile measurement for each transmitter path.
- Synthetic FM content and an idealized geometric model are useful for pipeline testing, but do not model every aspect of a physical broadcast or building environment.
- The FM capture evidence still has its own independent limitations: one capture session, provisional sample-rate and baseline metadata, relative/un-calibrated bearings, and no surveyed reference bearings. The report and research notes explicitly distinguish those limits.
- The ADS-B project has separate stronger ground-truth routes through decoded aircraft positions, but those results do not validate the FM SILSIM model.

## 7. Recommended next steps

1. Fix receiver hit selection so it uses ray geometry or an explicit hit list, rather than `power_w > 0`, while preserving the intended attenuated power on rays.
2. Restore a station-power regression test and align its CMake target with an actual checked-in test source.
3. Record complete CLI/configuration metadata alongside generated IQ and panorama outputs, including radius, ray count, building source, model settings, and source commit.
4. Record and rerun the successful 5 km multipath configuration from the current cache; retain a line-of-sight run as a comparison.
5. Validate SILSIM against cases with known analytical geometry and controlled attenuation/multipath expectations, then keep those results separate from real-capture accuracy claims.
6. For real FM AoA accuracy, collect a repeatable capture with recorded receiver position, antenna baseline orientation, and an independently surveyed transmitter bearing.

## Conclusion

The repository now contains a substantial FM SIL simulation path in addition to its original real-capture AoA pipeline and its independent ADS-B project. SILSIM links geographic station metadata, propagation loss, ray tracing, FM waveform generation, two-channel IQ synthesis, and existing analysis tools. Its main value is controlled end-to-end development and consistency testing. The project should keep its simulation results clearly labeled and address the current receiver hit-selection and test-target gaps before presenting per-ray power results as a complete multipath validation.


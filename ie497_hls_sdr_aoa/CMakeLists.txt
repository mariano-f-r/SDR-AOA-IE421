cmake_minimum_required(VERSION 3.10)
project(ie497_hls_sdr_aoa CXX)

# Toolchain file for MSYS2
set(CMAKE_SYSTEM_NAME Windows)
find_program(CMAKE_C_COMPILER gcc /c/msys64/ucrt64/bin /c/msys64/usr/bin)
find_program(CMAKE_CXX_COMPILER g++ /c/msys64/ucrt64/bin /c/msys64/usr/bin)
find_program(CMAKE_MAKE_PROGRAM ninja /c/msys64/usr/bin)

if(NOT CMAKE_C_COMPILER OR NOT CMAKE_CXX_COMPILER OR NOT CMAKE_MAKE_PROGRAM)
    message(FATAL_ERROR "MSYS2 tools not found")
endif()

message(STATUS "C compiler: ${CMAKE_C_COMPILER}")
message(STATUS "CXX compiler: ${CMAKE_CXX_COMPILER}")
message(STATUS "Make program: ${CMAKE_MAKE_PROGRAM}")

# Ensure C++17 standard is used for compatibility with std::filesystem
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Output dir
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/output)

# Main CPU demo
add_executable(aoa_demo
    src/main.cpp
    src/signal_gen.cpp
    src/fft.cpp
    src/math_utils.cpp
    src/golden.cpp
    src/frequency_sweep.cpp
)

target_include_directories(aoa_demo PRIVATE src hls)

# HLS testbench.
# This target includes aoa_top.h, which pulls in Xilinx Vitis/Vivado HLS headers
# (ap_axi_sdata.h, hls_stream.h). Those ship only with a Xilinx toolchain install,
# so build aoa_tb only when those headers are found and skip it otherwise. This
# keeps `cmake --build .` working for the CPU pipeline on machines without Vitis.
file(GLOB _xilinx_hls_candidates
    /opt/Xilinx/Vitis_HLS/*/include
    /tools/Xilinx/Vitis_HLS/*/include
    /opt/Xilinx/Vivado/*/include
)
find_path(XILINX_HLS_INCLUDE_DIR
    NAMES ap_axi_sdata.h
    PATHS
        $ENV{XILINX_HLS}/include
        $ENV{XILINX_VITIS}/include
        $ENV{XILINX_VIVADO}/include
        ${_xilinx_hls_candidates}
)

if(XILINX_HLS_INCLUDE_DIR)
    message(STATUS "Xilinx HLS headers found (${XILINX_HLS_INCLUDE_DIR}); building aoa_tb")
    add_executable(aoa_tb
        hls/tb_aoa.cpp
        hls/aoa_top.cpp
        src/fft.cpp
        src/math_utils.cpp
    )
    target_include_directories(aoa_tb PRIVATE hls src ${XILINX_HLS_INCLUDE_DIR})
else()
    message(STATUS "Xilinx HLS headers (ap_axi_sdata.h) not found; skipping aoa_tb HLS testbench. "
                   "CPU targets still build. HLS synthesis runs via hls/run_hls.tcl in Vitis HLS.")
endif()

# Add live_fft_demo executable
add_executable(live_fft_demo
    src/live_fft_demo.cpp
    src/iq_file_reader.cpp
    src/fft.cpp
    src/math_utils.cpp
)

target_include_directories(live_fft_demo PRIVATE src hls)
# Link libraries if needed
# target_link_libraries(live_fft_demo <libraries>)

# Add iq_fft_demo executable
add_executable(iq_fft_demo
    src/iq_fft_demo.cpp
    src/iq_file_reader.cpp
    src/fft.cpp
    src/math_utils.cpp
)

# Include directories for iq_fft_demo
target_include_directories(iq_fft_demo PRIVATE src hls)

# Add target for inspect_gr_sink
add_executable(inspect_gr_sink src/inspect_gr_sink.cpp src/gr_complex_sink_reader.cpp)
target_include_directories(inspect_gr_sink PRIVATE src)
set_target_properties(inspect_gr_sink PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/../output)

# Add target for analyze_gr_sink_fft
add_executable(analyze_gr_sink_fft src/analyze_gr_sink_fft.cpp src/gr_complex_sink_reader.cpp src/fft.cpp)
target_include_directories(analyze_gr_sink_fft PRIVATE src)
target_include_directories(analyze_gr_sink_fft PRIVATE hls)
set_target_properties(analyze_gr_sink_fft PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/../output)

# Add target for analyze_gr_sink_phase
add_executable(analyze_gr_sink_phase src/analyze_gr_sink_phase.cpp src/gr_complex_sink_reader.cpp src/fft.cpp)
target_include_directories(analyze_gr_sink_phase PRIVATE src hls)
set_target_properties(analyze_gr_sink_phase PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/../output)

# Add target for analyze_multistation_aoa
add_executable(analyze_multistation_aoa src/analyze_multistation_aoa.cpp src/fft.cpp)
target_include_directories(analyze_multistation_aoa PRIVATE src hls)

# Geographic software-in-the-loop AoA simulation (position + angle flags)
add_library(itm STATIC
    third_party/itm/src/ComputeDeltaH.cpp
    third_party/itm/src/DiffractionLoss.cpp
    third_party/itm/src/FindHorizons.cpp
    third_party/itm/src/FreeSpaceLoss.cpp
    third_party/itm/src/FresnelIntegral.cpp
    third_party/itm/src/H0Function.cpp
    third_party/itm/src/InitializeArea.cpp
    third_party/itm/src/InitializePointToPoint.cpp
    third_party/itm/src/InverseComplementaryCumulativeDistributionFunction.cpp
    third_party/itm/src/itm_area.cpp
    third_party/itm/src/itm_p2p.cpp
    third_party/itm/src/KnifeEdgeDiffraction.cpp
    third_party/itm/src/LinearLeastSquaresFit.cpp
    third_party/itm/src/LineOfSightLoss.cpp
    third_party/itm/src/LongleyRice.cpp
    third_party/itm/src/QuickPfl.cpp
    third_party/itm/src/SigmaHFunction.cpp
    third_party/itm/src/SmoothEarthDiffraction.cpp
    third_party/itm/src/TerrainRoughness.cpp
    third_party/itm/src/TroposcatterLoss.cpp
    third_party/itm/src/ValidateInputs.cpp
    third_party/itm/src/Variability.cpp
)
target_include_directories(itm PUBLIC third_party/itm/include)

add_executable(geographic_sil_simulation
    src/geographic_sil_simulation.cpp
    src/buildings.cpp
    src/fm_stations.cpp
    src/rays.cpp
    src/sil_receiver.cpp
    src/sil_waveform.cpp
)
target_include_directories(geographic_sil_simulation PRIVATE src hls)
target_link_libraries(geographic_sil_simulation PRIVATE itm)

# Tests
add_executable(test_sil_waveform tests/test_sil_waveform.cpp
    src/fm_stations.cpp
    src/rays.cpp
    src/sil_receiver.cpp
    src/sil_waveform.cpp
)
target_include_directories(test_sil_waveform PRIVATE src hls)
target_link_libraries(test_sil_waveform PRIVATE itm)

add_executable(test_golden_sil tests/test_golden_sil.cpp
    src/fm_stations.cpp
    src/rays.cpp
    src/sil_receiver.cpp
    src/golden.cpp
    src/sil_waveform.cpp
    src/fft.cpp
    src/iq_file_reader.cpp
    src/math_utils.cpp
)
target_include_directories(test_golden_sil PRIVATE src hls)
target_link_libraries(test_golden_sil PRIVATE itm)

add_executable(test_station_power
    tests/test_station_power.cpp
    src/fm_stations.cpp
    src/rays.cpp
)
target_include_directories(test_station_power PRIVATE src)
target_link_libraries(test_station_power PRIVATE itm)

# Include directory for HLS headers
include_directories(hls)

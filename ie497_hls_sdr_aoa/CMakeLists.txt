cmake_minimum_required(VERSION 3.10)
project(ie497_hls_sdr_aoa CXX)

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

# ===========================================================================
# Geographic software-in-the-loop AoA simulation (parts 1-6)
# ===========================================================================

# NTIA Irregular Terrain Model (Longley-Rice). Populate third_party/itm once with:
#     python scripts/fetch_itm.py
if(NOT EXISTS ${CMAKE_SOURCE_DIR}/third_party/itm/include/itm.h)
    message(FATAL_ERROR "NTIA ITM sources not found. Run:  python scripts/fetch_itm.py")
endif()
file(GLOB ITM_SOURCES ${CMAKE_SOURCE_DIR}/third_party/itm/src/*.cpp)
add_library(itm STATIC ${ITM_SOURCES})
target_include_directories(itm PUBLIC ${CMAKE_SOURCE_DIR}/third_party/itm/include)

# Sources shared by the simulator and its tests.
set(SIL_CORE_SOURCES
    src/fm_stations.cpp
    src/plane_waves.cpp
    src/propagation.cpp
    src/sil_receiver.cpp
    src/longley_rice.cpp
)

add_executable(geographic_sil_simulation
    src/geographic_sil_simulation.cpp
    ${SIL_CORE_SOURCES}
)
target_include_directories(geographic_sil_simulation PRIVATE src hls)
target_link_libraries(geographic_sil_simulation PRIVATE itm)

# ---------------------------------------------------------------------------
# SIL unit tests (parts 1-6): one executable per file in tests/
# ---------------------------------------------------------------------------
foreach(t test_plane_waves test_sil_receiver test_propagation test_longley_rice)
    if(EXISTS ${CMAKE_SOURCE_DIR}/tests/${t}.cpp)
        add_executable(${t} tests/${t}.cpp ${SIL_CORE_SOURCES})
        target_include_directories(${t} PRIVATE src hls)
        target_link_libraries(${t} PRIVATE itm)
    else()
        message(STATUS "tests/${t}.cpp not found; skipping ${t}")
    endif()
endforeach()

# Part 4: golden-reference check against a simulated capture.
add_executable(test_golden_sil
    tests/test_golden_sil.cpp
    src/golden.cpp
    src/fft.cpp
    src/math_utils.cpp
    src/iq_file_reader.cpp
    src/fm_stations.cpp
)
target_include_directories(test_golden_sil PRIVATE src hls)

# ---------------------------------------------------------------------------
# CTest: run `ctest --output-on-failure` from the build directory.
# ---------------------------------------------------------------------------
enable_testing()
set(SIL_STATIONS ${CMAKE_SOURCE_DIR}/data/chicago_fm_station_metadata_erp.csv)
set(SIL_CAPTURE  ${CMAKE_BINARY_DIR}/sil_capture.iq)

foreach(t test_plane_waves test_sil_receiver test_propagation test_longley_rice)
    if(TARGET ${t})
        add_test(NAME ${t} COMMAND ${t} ${SIL_STATIONS})
    endif()
endforeach()

# Generate a capture with the simulator, then check it with the golden reference.
# --file is required by the simulator but not read, so the station CSV stands in for it.
add_test(NAME sil_generate COMMAND geographic_sil_simulation
    --lat 41.8746 --lon -87.6301 --angle 37.5
    --file ${SIL_STATIONS} --stations ${SIL_STATIONS}
    --no-horizon --output ${SIL_CAPTURE})
set_tests_properties(sil_generate PROPERTIES FIXTURES_SETUP sil_capture)

add_test(NAME golden_sil COMMAND test_golden_sil ${SIL_STATIONS} ${SIL_CAPTURE}
    41.8746 -87.6301 95.5 12.5 37.5)
set_tests_properties(golden_sil PROPERTIES FIXTURES_REQUIRED sil_capture)

# The Longley-Rice path must at least run end to end.
add_test(NAME sil_generate_longley_rice COMMAND geographic_sil_simulation
    --lat 41.8746 --lon -87.6301 --angle 37.5
    --file ${SIL_STATIONS} --stations ${SIL_STATIONS}
    --longley-rice --duration 0.02 --output ${CMAKE_BINARY_DIR}/sil_capture_lr.iq)

# Include directory for HLS headers
include_directories(hls)
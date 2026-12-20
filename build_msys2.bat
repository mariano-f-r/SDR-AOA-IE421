@echo off
cd /d C:\Users\Agast\Documents\Github\SDR-AOA-IE421\ie497_hls_sdr_aoa
if exist build rmdir /s /q build
mkdir build
cd build
set CMAKE_MAKE_PROGRAM=c:\msys64\usr\bin\make.exe
set CMAKE_C_COMPILER=c:\msys64\ucrt64\bin\gcc.exe
set CMAKE_CXX_COMPILER=c:\msys64\ucrt64\bin\g++.exe
cmake -G "MinGW Makefiles" .. 2>&1
if errorlevel 1 (
    echo "CMake failed"
    exit /b 1
)
cmake --build . 2>&1
if errorlevel 1 (
    echo "Build failed"
    exit /b 1
)
echo "Build successful"

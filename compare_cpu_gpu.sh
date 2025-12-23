#!/bin/bash
# Script to compare CPU vs GPU performance

echo "========================================"
echo "  KKR: CPU vs GPU Performance Test"
echo "========================================"
echo ""

# Check if both executables exist
if [ ! -f "kkr.x" ]; then
    echo "Building CPU version..."
    make clean
    make
fi

if [ ! -f "kkr_gpu.x" ]; then
    echo "Building GPU version..."
    make -f Makefile.gpu clean
    make -f Makefile.gpu
fi

echo "Running CPU version..."
echo "========================================"
time ./kkr.x > cpu_output.txt
CPU_TIME=$?

echo ""
echo "Running GPU version..."
echo "========================================"
time ./kkr_gpu.x > gpu_output.txt
GPU_TIME=$?

echo ""
echo "========================================"
echo "Results saved to:"
echo "  CPU: cpu_output.txt"
echo "  GPU: gpu_output.txt"
echo "========================================"
echo ""
echo "For detailed GPU profiling, run:"
echo "  nsys profile -o kkr_profile ./kkr_gpu.x"
echo "  # Then view with: nsys-ui kkr_profile.qdrep"

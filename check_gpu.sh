#!/bin/bash
# Script to check GPU and CUDA setup for KKR code

echo "========================================"
echo "  GPU Setup Check for KKR CUDA Code"
echo "========================================"
echo ""

# Check for NVIDIA GPU
echo "1. Checking for NVIDIA GPU..."
if command -v nvidia-smi &> /dev/null; then
    nvidia-smi --query-gpu=name,compute_cap,memory.total --format=csv,noheader
    echo "   ✓ NVIDIA GPU detected"
else
    echo "   ✗ nvidia-smi not found. Install NVIDIA drivers."
    exit 1
fi
echo ""

# Check CUDA version
echo "2. Checking CUDA version..."
if command -v nvcc &> /dev/null; then
    nvcc --version | grep "release"
    echo "   ✓ CUDA toolkit found"
else
    echo "   ⚠ nvcc not found (optional, but HPC SDK includes CUDA)"
fi
echo ""

# Check for nvfortran compiler
echo "3. Checking for NVIDIA HPC SDK (nvfortran)..."
if command -v nvfortran &> /dev/null; then
    nvfortran --version | head -n 2
    echo "   ✓ nvfortran compiler found"
else
    echo "   ✗ nvfortran not found."
    echo "   Install NVIDIA HPC SDK from:"
    echo "   https://developer.nvidia.com/hpc-sdk"
    exit 1
fi
echo ""

# Get GPU compute capability
echo "4. GPU Compute Capability..."
COMPUTE_CAP=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader | head -n 1)
CC_MAJOR=$(echo $COMPUTE_CAP | cut -d. -f1)
CC_MINOR=$(echo $COMPUTE_CAP | cut -d. -f2)
CC_COMBINED="${CC_MAJOR}${CC_MINOR}"

echo "   Compute Capability: $COMPUTE_CAP (cc${CC_COMBINED})"

# Recommend compiler flags
echo ""
echo "5. Recommended Makefile.gpu flags:"
echo "   FFLAGS = -O3 -Minfo=accel -gpu=cc${CC_COMBINED} -Mcuda"
echo ""

# Check memory
MEMORY=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits | head -n 1)
echo "6. GPU Memory: ${MEMORY} MB"
if [ "$MEMORY" -lt 4000 ]; then
    echo "   ⚠ Warning: Less than 4 GB memory. May limit problem size."
else
    echo "   ✓ Sufficient memory for medium-large calculations"
fi
echo ""

echo "========================================"
echo "Setup appears ready! Try:"
echo "  make -f Makefile.gpu"
echo "  ./kkr_gpu.x"
echo "========================================"

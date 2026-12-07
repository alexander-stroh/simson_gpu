# Source this file to set up the NVIDIA HPC SDK (nvfortran + OpenACC + cuFFT)
# Usage:  source env.sh
NVROOT=${NVROOT:-/opt/Nvidia/nvhpc/Linux_x86_64/25.9}    # adapt to the local installation
NVCUDA=${NVCUDA:-12.9}
export NVHPC_ROOT=$NVROOT
export PATH=$NVROOT/compilers/bin:$NVROOT/cuda/$NVCUDA/bin:$PATH
export LD_LIBRARY_PATH=$NVROOT/compilers/lib:$NVROOT/cuda/$NVCUDA/lib64:$NVROOT/math_libs/$NVCUDA/lib64:${LD_LIBRARY_PATH:-}

###############################################################################
# Compiler and NVIDIA HPC SDK settings
###############################################################################
FC = $(NVHPC_ROOT)/comm_libs/hpcx/bin/mpif90
FLAGS = -O3 -r8 -Mlarge_arrays -mp -g -traceback -cuda
DFLAGS =

NVHPC_ROOT ?= /opt/nvidia/hpc_sdk/Linux_x86_64/24.1
CUDA_TARGET = $(NVHPC_ROOT)/math_libs/12.3/targets/x86_64-linux
CUDA_LIBDIR = $(CUDA_TARGET)/lib
CUDA_RUNTIME_LIBDIR = $(NVHPC_ROOT)/cuda/12.3/targets/x86_64-linux/lib

LIBCUDA = -L$(CUDA_LIBDIR) -L$(CUDA_RUNTIME_LIBDIR) -lnvToolsExt -pgc++libs -llapack -lblas

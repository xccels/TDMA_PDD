FC      = mpif90
FLAGS   = -O3 -r8 -Mlarge_arrays -tp=host
FLAGS  += -Mcuda=ptxinfo,maxregcount:84,lineinfo
FLAGS  += -Minfo=accel

NVHPC   = /opt/nvidia/hpc_sdk
CUDAVER = 12.3
NVVER   = 24.1

CC      = $(NVHPC)/Linux_x86_64/$(NVVER)/compilers/bin/nvc

CUDA_HOME     = $(NVHPC)/Linux_x86_64/$(NVVER)/cuda/$(CUDAVER)
CUTENSOR_HOME = $(NVHPC)/Linux_x86_64/$(NVVER)/math_libs/$(CUDAVER)

CUDAINC     = -I$(CUDA_HOME)/include
CUTENSORINC = -I$(CUTENSOR_HOME)/include
CINCLUDES   = $(CUDAINC) $(CUTENSORINC)

LIBDIR   = -L$(CUTENSOR_HOME)/lib64 \
           -L$(CUDA_HOME)/lib64

LIBS     = -lcufft -lcusparse -lcudart -lnvToolsExt -pgc++libs -llapack -lblas
LIBCUDA  = $(LIBDIR) $(LIBS)

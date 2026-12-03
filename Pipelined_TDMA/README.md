# Pipelined_TDMA: A Highly Scalable Pipelined Tridiagonal Matrix Algorithm for Multi-GPU Systems

![](https://img.shields.io/badge/CUDA_Fortran-MPI-blue.svg)
![](https://img.shields.io/badge/license-BSD_3--Clause-blue.svg)

Pipelined_TDMA is a parallel TDMA for **general tridiagonal systems** on
multiple GPUs. It solves many independent tridiagonal systems distributed across GPUs under a
one-dimensional slab decomposition. It is a divide-and-conquer TDMA based on the
parallel partition (PPT) method with an even distribution of the reduced systems over all GPUs.
Batches of tridiagonal systems are pipelined so that inter-GPU communication (CUDA-aware
`MPI_Alltoall`) and low-occupancy computation are overlapped with the scalable compute stages
using separate CUDA streams. The batch size is selected by a pre-computation step.

## Variants

| Folder | Local (single-GPU) solver | Pivoting |
|---|---|---|
| [`Pipelined_TDMA_pivot`](./Pipelined_TDMA_pivot) | `cusparseDgtsvInterleavedBatch` with algorithm option 1 (p-LU in Appendix A of the paper) | Yes — for general tridiagonal systems |
| [`Pipelined_TDMA_nopivot`](./Pipelined_TDMA_nopivot) | Manually implemented parallel Thomas algorithm (p-Thomas-manual in Appendix A of the paper) | No — faster, for (weakly) diagonally dominant systems |

Both variants share the same layout:

- `src` : library source; `make` builds `libpipelined_tdma.a`
- `examples` : example driver solving a y-direction tridiagonal system with a known exact solution
- `run` : runtime input (`tdma.in`); the example executable is placed here after building
- `include`, `lib` : created during the build for module files and the static library

## Build and run

Requirements: the library can be compiled with NVIDIA HPC SDK 24.1 (nvfortran, CUDA 12.3)
and a CUDA-aware MPI. Set the paths in `Makefile.inc` for your system, then:

```
cd Pipelined_TDMA_pivot      # or Pipelined_TDMA_nopivot
make all
cd run
mpirun -np <number_of_gpus> ./<executable>
```

## Authors

Seungchan Kim, Jihoo Kim, Sanghyun Ha, Donghyun You (dhyou@postech.ac.kr) — Mechanical Engineering, POSTECH

## Citation

S. Kim, J. Kim, S. Ha, D. You, "A Highly Scalable Pipelined Tridiagonal Matrix Algorithm for GPUs and Its Application to Incompressible Navier-Stokes Solver," arXiv:2509.03933.

## License

BSD 3-Clause License. See [LICENSE](./LICENSE).

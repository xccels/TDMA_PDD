# Pipelined_PDD_TDMA: Parallel Tridiagonal Matrix Algorithm Libraries for CPUs and GPUs

![](https://img.shields.io/badge/Fortran-Fortran_90%20%7C%20CUDA_Fortran-blue.svg)
![](https://img.shields.io/badge/license-BSD_3--Clause-blue.svg)

This repository collects three multi-dimensional parallel tridiagonal matrix algorithm (TDMA)
libraries for large-scale simulations on distributed-memory systems. The PDD-based libraries target
diagonally dominant tridiagonal systems, and the PPT-based Pipelined_TDMA targets general
tridiagonal systems. Each library is self-contained in its
own folder with its own build files, example problem, README and LICENSE.

| Folder | Library | Description | Hardware | Language | Compiler / MPI |
|---|---|---|---|---|---|
| [`PDD_TDMA_CPU`](./PDD_TDMA_CPU) | PDD_TDMA (CPU) | Multi-dimensional TDMA for **diagonally dominant tridiagonal systems** using the parallel diagonal dominant (PDD) algorithm | Multi-core CPUs | Fortran 90 + MPI | MVAPICH2 2.3.6, Intel Fortran Compiler 18.0.3 |
| [`PDD_TDMA_GPU`](./PDD_TDMA_GPU) | PDD_TDMA (GPU) | Multi-dimensional TDMA for **diagonally dominant tridiagonal systems** using the PDD algorithm, with a batched Thomas kernel for the local systems | Multi-GPU | CUDA Fortran + MPI | NVIDIA HPC SDK 24.1 |
| [`Pipelined_TDMA`](./Pipelined_TDMA) | Pipelined_TDMA | Multi-dimensional TDMA for **general tridiagonal systems** using a pipelined parallel partition (PPT) divide-and-conquer method that overlaps communication with computation | Multi-GPU | CUDA Fortran + CUDA-aware MPI | NVIDIA HPC SDK 24.1 |

## Quick start

Each library is built from its own folder. For example:

```
git clone https://github.com/xccels/TDMA_PDD.git
cd TDMA_PDD/PDD_TDMA_GPU
make            # adjust Makefile.inc for your compiler / NVIDIA HPC SDK first
cd run
mpirun -np <number_of_gpus> ./tdma_v2026_PDD
```

## Requirements

- **CPU library (PDD_TDMA_CPU)** must be compiled with MVAPICH2 2.3.6 and the Intel Fortran Compiler 18.0.3.
- **GPU libraries (PDD_TDMA_GPU, Pipelined_TDMA)** must be compiled with NVIDIA HPC SDK 24.1 (nvfortran, CUDA 12.3, cuSPARSE) and its bundled MPI.

Set the compiler and library paths in each `Makefile.inc` for your system. See the README in each
folder for build options and run instructions.

## Authors

- Seungchan Kim, Mechanical Engineering, POSTECH
- Jihoo Kim, Mechanical Engineering, POSTECH
- Hojun Moon, Mechanical Engineering, POSTECH (PDD_TDMA CPU)
- Sanghyun Ha, Mechanical Engineering, POSTECH (PDD_TDMA GPU, Pipelined_TDMA)
- Donghyun You (dhyou@postech.ac.kr), Mechanical Engineering, POSTECH

## Citation

If you use these libraries, please cite the corresponding papers.

- PDD_TDMA (CPU): H. Moon, S. Hong, D. You, "Application of the parallel diagonal dominant algorithm for the incompressible Navier-Stokes equations," *J. Comput. Phys.* 423 (2020) 109795.
- PDD_TDMA (GPU): S. Ha, J. Park, D. You, "A multi-GPU method for ADI-based fractional-step integration of incompressible Navier-Stokes equations," *Comput. Phys. Commun.* 265 (2021) 107999.
- Pipelined_TDMA: S. Kim, J. Kim, S. Ha, D. You, "A Highly Scalable Pipelined Tridiagonal Matrix Algorithm for GPUs and Its Application to Incompressible Navier-Stokes Solver," arXiv:2509.03933.

## License

All libraries are distributed under the BSD 3-Clause License. See [LICENSE](./LICENSE) and the
LICENSE file in each folder.

# Pipelined_PDD_TDMA: Multi-dimensional Parallel Tridiagonal Matrix Algorithm Libraries for CPUs and GPUs

![](https://img.shields.io/badge/Fortran-Fortran_90%20%7C%20CUDA_Fortran-blue.svg)
![](https://img.shields.io/badge/license-BSD_3--Clause-blue.svg)

This repository collects three parallel tridiagonal matrix algorithm (TDMA)
libraries for large-scale simulations on distributed-memory systems. The PDD-based libraries target
diagonally dominant tridiagonal systems, and the PPT-based Pipelined_TDMA targets general
tridiagonal systems. Each library is self-contained in its
own folder with its own build files, example problem, README and LICENSE.

| Folder | Library | Description | Hardware | Language | Compiler / MPI |
|---|---|---|---|---|---|
| [`PDD_TDMA_CPU`](./PDD_TDMA_CPU) | PDD_TDMA (CPU) | For **diagonally dominant tridiagonal systems**, using the PDD algorithm | Multi-core CPUs | Fortran 90 + MPI | MVAPICH2 2.3.6, Intel Fortran Compiler 18.0.3 |
| [`PDD_TDMA_GPU`](./PDD_TDMA_GPU) | PDD_TDMA (GPU) | For **diagonally dominant tridiagonal systems**, using the PDD algorithm with a batched Thomas kernel for the local systems | Multi-GPU | CUDA Fortran + MPI | NVIDIA HPC SDK 24.1 |
| [`Pipelined_TDMA`](./Pipelined_TDMA) | Pipelined_TDMA | For **general tridiagonal systems**, using the pipelined PPT method, which overlaps communication with computation | Multi-GPU | CUDA Fortran + MPI | NVIDIA HPC SDK 24.1 |

## Algorithms: PDD and PPT

Both algorithms were proposed by Sun et al. [1] as divide-and-conquer methods for solving tridiagonal
systems on distributed-memory machines. An n×n tridiagonal matrix is partitioned into p
tridiagonal submatrices, one per processor. Each processor solves its own submatrix system
independently (divide), and the coupling between neighboring partitions is then resolved through a
small reduced tridiagonal system of size 2(p−1)×2(p−1) built from the interface values (conquer).

- **PPT — Parallel Partition LU algorithm** [1]: the reduced 2(p−1)×2(p−1) system is solved
  exactly, so the method applies to **general tridiagonal systems** and supports both pivoting and
  non-pivoting solves. Its cost and communication grow with the number of processors because the
  reduced system grows with p. Pipelined_TDMA builds on PPT: it distributes the reduced systems
  evenly over all GPUs and pipelines batches of tridiagonal systems so that communication and the
  small reduced-system solves are hidden behind the scalable computation stages [4].
- **PDD — Parallel Diagonal Dominant algorithm** [1]: for **diagonally dominant tridiagonal
  systems**, the off-diagonal entries of the reduced system decay exponentially as the number of
  rows per processor (n/p) increases. The reduced system therefore becomes block-diagonal with
  independent 2×2 blocks within machine accuracy, so each processor only exchanges data with its
  neighbor and no global gather is required. This gives a highly parallel solver whose approximate
  solution equals the exact solution within machine accuracy when n/p is sufficiently large
  [1, 2, 3].

## Quick start

Each library is built from its own folder. For example:

```
git clone https://github.com/xccels/TDMA_PDD.git
cd TDMA_PDD/PDD_TDMA_GPU
make            # adjust Makefile.inc for your compiler / NVIDIA HPC SDK first
cd run
mpirun -np <number_of_gpus> ./tdma_v2026_PDD
```

## Examples

Each library includes an example driver in `examples/`, a runtime input file in `run/`, and a
README in `run/` describing the input parameters. After `make`, the executable is placed in `run/`.

| Library | Example problem | Grid | TDMA direction | Input file | Output |
|---|---|---|---|---|---|
| PDD_TDMA_CPU | Ax = b with random diagonally dominant coefficients (a = 0.1·rand, b = 1, c = 0.1·rand) and a random exact solution x; b is built from x | nx × ny × nz, distributed over npx × npy × npz processes | x, y or z (selected by `dir` in `input.dat`; 3D process decomposition) | `run/input.dat` | Maximum absolute error |
| PDD_TDMA_GPU | y-direction systems from I − coef·d²/dy², with exact solution f(x,y,z) = x + 2y + 3z | Uniform in x and z; nonuniform (hyperbolic-tangent) in y | y (1D slab decomposition in y) | `run/tdma.in` | Maximum relative error and mean absolute error; optional timing and PDD error-bound diagnostics (`dump`) |
| Pipelined_TDMA | Af = f'' in the y-direction, with exact solution f = x·(a·y² + b·y + c)·z, where a, b, c are random in [1, 2] | Uniform in x and z; nonuniform (hyperbolic-tangent) in y | y (1D slab decomposition in y) | `run/tdma.in` | Maximum relative error; optional timing per pipeline stage (`dump`) and automatic batch-size selection (`batch_size = 0`) |

Run commands:

```
# PDD_TDMA_CPU
cd PDD_TDMA_CPU/run && mpirun -np 8 ./tdma_pdd_cpu

# PDD_TDMA_GPU  (GPU count in tdma.in must match the MPI process count)
cd PDD_TDMA_GPU/run && mpirun -np <number_of_gpus> ./tdma_v2026_PDD

# Pipelined_TDMA  (pivot: p-LU, nopivot: p-Thomas-manual)
cd Pipelined_TDMA/Pipelined_TDMA_pivot/run   && mpirun -np <number_of_gpus> ./tdma_v0201_pLU
cd Pipelined_TDMA/Pipelined_TDMA_nopivot/run && mpirun -np <number_of_gpus> ./tdma_v0201_pThomasManual
```

See the README in each folder for details.

## Requirements

- **CPU library (PDD_TDMA_CPU)** can be compiled with MVAPICH2 2.3.6 and the Intel Fortran Compiler 18.0.3.
- **GPU libraries (PDD_TDMA_GPU, Pipelined_TDMA)** can be compiled with NVIDIA HPC SDK 24.1 (nvfortran, CUDA 12.3) and its bundled MPI.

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

1. X.-H. Sun, H. Z. Sun, L. M. Ni, "Parallel algorithms for solution of tridiagonal systems on multicomputers," *Proceedings of the 3rd International Conference on Supercomputing (ICS '89)*, pp. 303–312, ACM, 1989. (PDD and PPT algorithms)
2. PDD_TDMA (CPU): H. Moon, S. Hong, D. You, "Application of the parallel diagonal dominant algorithm for the incompressible Navier-Stokes equations," *J. Comput. Phys.* 423 (2020) 109795.
3. PDD_TDMA (GPU): S. Ha, J. Park, D. You, "A multi-GPU method for ADI-based fractional-step integration of incompressible Navier-Stokes equations," *Comput. Phys. Commun.* 265 (2021) 107999.
4. Pipelined_TDMA: S. Kim, J. Kim, S. Ha, D. You, "A Highly Scalable Pipelined Tridiagonal Matrix Algorithm for GPUs and Its Application to Incompressible Navier-Stokes Solver," arXiv:2509.03933.

## License

All libraries are distributed under the BSD 3-Clause License. See [LICENSE](./LICENSE) and the
LICENSE file in each folder.

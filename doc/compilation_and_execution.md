# Compilation and execution

## Compilation

To compile any selected code (e.g. `RG_0S`) using a specific toolchain and options one can go to the code directory (e.g. `RG_0S/`) and run the `make` command with the corresponding arguments. Please look at the header of the `Makefile` in the code directory as it provides a brief explanation of the arguments.

Here are examples of how one can compile ECGPACK codes:

```bash
cd RG_0S
make release COMPILER=gfortran MACHINE=linux-generic PREC=10 LINALG=netlib EXEFILE=mybinaryfile 
```

```bash
cd RG_1P
make debug COMPILER=ifort MACHINE=linux-generic PREC=8 LINALG=mkl EXEFILE=mybinaryfile 
```

```bash
cd RG_2D
make release COMPILER=ifx PREC=16 LINALG=netlib EXEFILE=mybinaryfile 
```

```bash
cd RG_2P
make release COMPILER=nvfortran LINALG=lblas EXEFILE=mybinaryfile 
```

The four real-ECG energy codes (`RG_0S`, `RG_1P`, `RG_2D`, and `RG_2P`) also provide an opt-in OpenMP build. For example:

```bash
cd RG_0S
make release COMPILER=gfortran MACHINE=linux-generic PREC=8 LINALG=netlib OPENMP=yes EXEFILE=ecg
```

`OPENMP=no` is the default. Serial objects and executables are written under `debug/` or `release/`; OpenMP builds use `debug-omp/` or `release-omp/`. The executable name itself is not changed, so the command above produces `release-omp/ecg`.

Note that even though the option `COMPILER` here specifies a Fortran compiler name, what is actually called under the hood is the corresponding MPI wrapper (`mpif90`, `mpiifort`, etc).  

To clean the source directory of any object and module files one can run `make clean` or `make cleaner` commands.

### Precision

Each code in the ECGPACK collection can be compiled with a different working precision (real kind) specified by the user (provided there is compiler and hardware architecture support) as an argument in the `make` command:

* `PREC=8` - fp64 (double precision). This is universally supported by all Fortran compilers on pretty much any hardware.
* `PREC=10` - fp80 (extended precision). Native hardware support is available on x86 CPUs only. At present the only Fortran compiler that supports it is gfortran.
* `PREC=16` - fp128 (quadruple precision). This precision has no native hardware support on modern CPU architectures (except IBM Power) but it is supported by some compilers in the form of emulation.

Because calculations with fp128 floating-point numbers (even if compilers support them) use emulation on pretty much any modern CPU, they are very slow. As a rule of thumb, the speed of computations and memory allocation requirements of the codes in this collection on x86 CPUs scale as follows (the CPU time factors below are rough estimates; the exact scaling may vary depending on several aspects):

| Precision | CPU time (relative) | Memory amount (relative) |
| :---: | :---: | :---: |
| fp64 | x 1 | x 1 |
| fp80 | x 5 | x 2 |
| fp128 | x 100 | x 2 |

Therefore, quadruple precision (which is roughly a factor of ~100 slower than double precision) should be used only in special cases where it is absolutely necessary and feasible.

### Compilers

All ECGPACK codes are written in standard Fortran, use standard MPI calls and therefore, in principle, should be portable to any hardware and can be built with any Fortran compiler and MPI library. At present, however, they are routinely run and tested only on x86 hardware in a Linux environment. The following compilers/toolchains/precisions are currently supported and included in Makefiles:

| Toolchain kind | Compiler | MPI wrapper | MPI | Precision (real kind) | Allows MPI parallelism |
| :---: | :---: | :---: | :---: | :---: | :---: |
| GNU | gfortran | mpif90 | OpenMPI | 8  | yes |
| GNU | gfortran | mpif90 | OpenMPI | 10 | yes |
| GNU | gfortran | mpif90 | OpenMPI | 16 | no |
| Intel | ifort | mpiifort | Intel MPI | 8 | yes |
| Intel | ifort | mpiifort | Intel MPI | 16 | yes |
| Intel | ifx | mpiifx| Intel MPI | 8 | yes |
| Intel | ifx | mpiifx | Intel MPI | 16 | yes |
| Nvidia | nvfortran | mpif90 | CUDA-aware MPI (based on OpenMPI) | 8 | yes |

Note that at present the codes compiled with gfortran that use quadruple precision can only be executed in serial mode. This is a limitation of OpenMPI. A workaround is possible but has not been implemented yet.

With ifx and Intel MPI 2021.16, a quadruple precision run that uses three or more MPI processes on one node has been observed to end with a segmentation fault inside `MPI_ALLREDUCE`. The fault is in the shared-memory algorithm that this MPI library selects for collective operations on `MPI_REAL16` data, not in ECGPACK; runs with one or two processes are not affected. If it happens, select the point-to-point algorithm before starting the run:

```bash
export I_MPI_COLL_INTRANODE=pt2pt
```

To use Fortran compilers and MPI wrappers other than those listed above, the user needs to modify the Makefile accordingly.

### Linear algebra libraries

All energy codes (`CG_0S`, `PG_0S`, `PG_1P`, `RG_0S`, `RG_1P`, `RG_2D`, `RG_2P`) as an option can invoke the slow eigenvalue solver from standard LAPACK. This requires linking of these codes against some BLAS/LAPACK library. The choice of this library can be controlled with the `LINALG` argument of the `make` command:

* `LINALG=netlib` (default) - The bundled, lightly modified netlib reference BLAS/LAPACK subroutines are compiled from `src/BLAS.f` and `src/LAPACK.f`. In the real-ECG and power-Gaussian energy codes these aggregates contain the routines required by both ECGPACK and qrlinalg, so no duplicate provider is kept under `src/qrupdate/`. No external LAPACK/BLAS library is required in this case.
* `LINALG=mkl` - Intel Math Kernel Library (MKL).
* `LINALG=lblas` - An optimized BLAS/LAPACK exposed through the `-llapack -lblas` symbolic links. For example, if an NVHPC module is loaded last, this will lead to linking against BLAS/LAPACK that comes with NVIDIA HPC SDK. If an Easybuild's module `foss/2025b` is loaded last it will result in routing through FlexiBLAS, which will back-end directly into OpenBLAS.
* `LINALG=openblas` - OpenBLAS library is used through the `-lopenblas` link flag.
* `LINALG=aocl` - AMD Optimizing CPU Libraries (AOCL-BLAS and AOCL-LAPACK).

Note that an optimized BLAS/LAPACK library can be used only when `PREC=8`. For `PREC=10` and `PREC=16` only the `LINALG=netlib` option is available, because vendor-provided optimized BLAS/LAPACK libraries do not support extended or quadruple precision. In the off-diagonal matrix-element codes the `LINALG` argument is accepted for convenience in the `make` command but it has no effect because those codes do not use and do not link any BLAS/LAPACK library.

### OpenMP

OpenMP support is currently provided by the Makefiles of `RG_0S`, `RG_1P`, `RG_2D`, and `RG_2P`. The compiler flag is selected automatically (`-fopenmp` for gfortran, `-qopenmp` for ifort and ifx, and `-mp` for nvfortran). In `LINALG=netlib` builds, OpenMP parallelizes sufficiently large matrix-matrix products (`DGEMM`) of the bundled BLAS, which the LAPACK-based fresh QR factorizations of eigensolver `Q` use. Nothing else is threaded: the solves, matrix-vector products, and updates of the `Q` solver do not use OpenMP, so OpenMP shortens only the factorization at the start of a `Q` command and the occasional refactorizations. In `RG_0S` even that applies only when the LAPACK-based (serial) factorization is the one in use, that is, with one MPI process or when it is selected (see `ECG_QR_FACTOR` under Execution): with several MPI processes `RG_0S` normally factorizes with its distributed algorithm, which is parallelized over the MPI processes like the rest of its `Q` solver and contains no OpenMP. When an external BLAS/LAPACK provider is selected, its own threading configuration also applies and should be checked separately. The Makefiles of `PG_0S` and `PG_1P` accept the `OPENMP` argument as well, but OpenMP builds of these two codes are not supported.

The number of threads is selected at runtime with `OMP_NUM_THREADS`. Every MPI process may create its own OpenMP team, so the approximate CPU demand is the number of MPI ranks multiplied by the number of threads per rank. For example, two MPI ranks with four threads each may use eight CPU cores:

```bash
OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close \
  mpirun -np 2 /path/to/release-omp/ecg
```

MPI rank placement must grant each rank enough CPU cores for its thread team. The exact mapping option is MPI-implementation and cluster dependent. Avoid unintentionally enabling a second independent thread pool in an external BLAS library, since nested threading can oversubscribe the node.

### Number of particles

It is very important to keep in mind that the number of particles is hardcoded at compile-time rather than passed as a runtime argument. An executable compiled for a specific number of particles will fail to run if the input file specifies a different count. This design constraint is strictly enforced for performance optimization, ensuring the code runs at maximum efficiency.

The number of particles is hardcoded in files `src/wp_def_*.f90` (here `*` stands for precision - 8, 10, or 16) by setting the value of parameter `Glob_AllowedNumOfParticles` accordingly. The batch-compile script `build.bash` does it automatically.

### Batch compilation of multiple code variants

The easiest way to compile all or some number of selected codes (basis type, number of particles, precisions, external libraries, etc.) in **one step** on a specific machine/OS using specific toolchains is to invoke the `build.bash` script located in the root directory. This script requires arguments. **Please read its source or run it with no arguments** to see instructions regarding how to run it properly. The only required argument is `nparticles` (from 2 to 19). Each individual build is run with `make -j` on all available CPU cores; this is controlled by the variable `make_jobs` near the top of the script (set it to `1` for serial builds). When this script is run, it will automatically move all individual binaries built to directory `ecgpack/bin/<toolchainname>/<configuration>`, where `<toolchainname>` (e.g. `systemdefault`) is the name of the toolchain specified and `<configuration>` is `debug` or `release`. For the cluster machines `puma`, `ocelote`, and `elgato` the machine name is inserted into this path as well: `ecgpack/bin/<machinename>/<toolchainname>/<configuration>`. Serial and OpenMP binaries are stored side by side in the same directory. The binary files are named `<code_name>_N<particle_number>_P<precision>_<linalg>` (e.g. `RG_0S_N4_P8_netlib` for `RG_0S`, 4 particles, double precision, and bundled netlib BLAS/LAPACK). The `<linalg>` suffix identifies the selected linear algebra library (`netlib`, `mkl`, `lblas`, `openblas`, or `aocl`) and is always present. OpenMP builds carry an additional `_omp` suffix at the end of the file name (e.g. `RG_0S_N4_P8_netlib_omp`), and CUDA builds (see below) carry an additional `_gpu` suffix.

An example of executing the `build.bash` script to build production (optimized) binaries for `RG_0S` and `RG_1P` codes using double and extended precision and bundled BLAS/LAPACK source for the case of 4, 5, and 6 particles:

```bash
./build.bash machine=linux-generic toolchain=systemdefault config=release code=RG_0S,RG_1P nparticles=4,5,6 precision=8,10 linalg=netlib
```

If a requested build fails or a toolchain is unavailable, `build.bash` tries the remaining combinations and returns a nonzero exit status.

The optional `openmp` argument accepts `no` (serial, the default), `yes` (OpenMP), or a comma-separated list such as `openmp=no,yes` to build both forms. OpenMP requests are supported for the four real-ECG energy codes and are skipped explicitly for other codes. For example:

```bash
./build.bash machine=linux-generic toolchain=systemdefault config=release code=RG_0S,RG_1P nparticles=4 precision=8 linalg=netlib openmp=yes
```

This command creates `bin/systemdefault/release/RG_0S_N4_P8_netlib_omp` and `bin/systemdefault/release/RG_1P_N4_P8_netlib_omp`.

For `RG_0S`, `RG_1P`, `RG_2D`, and `RG_2P` (and `PG_0S` and `CG_0S`, see
below), `gpu=yes` builds the CUDA Fortran backend with NVHPC and double
precision. The default is `gpu=no`. CUDA binaries have a `_gpu`
suffix so they can coexist with CPU binaries; the optional `cuda_arch` argument
overrides the machine's Makefile default GPU target:

```bash
./build.bash machine=shabyt toolchain=nvhpc-25.9 config=release code=RG_0S,RG_1P,RG_2D,RG_2P nparticles=5 precision=8 linalg=netlib gpu=yes cuda_arch=sm_70
```

This creates `bin/nvhpc-25.9/release/RG_0S_N5_P8_netlib_gpu` and the analogous
binaries for the other three codes. CUDA-enabled binaries use the CPU at runtime
unless `ECG_GPU=1` selects GPU matrix assembly or `ECG_GPU_EIG=1` selects
cuSOLVER for single-eigenpair method-G solves (`ECG_GPU_EIG=1` switches on
`ECG_GPU` as well). Shabyt's V100 GPUs require
`sm_70`, which NVHPC 25.9 supports; NVHPC 26.5 does not support `sm_70`.

CUDA-enabled binaries require a visible CUDA device even with `ECG_GPU=0`:
mass and scaled-charge arrays use CUDA managed memory shared by the CPU and GPU
matrix-element routines. Use a `gpu=no` build on machines without a CUDA device;
gfortran builds retain ordinary host allocations.

The run-time switches are environment variables that MPI process 0 reads at
startup and passes to the others. A switch is on only when its value begins
with `1`: `ECG_GPU=yes` or `ECG_GPU=true` leaves it off. The program reports
the result at the top of its output:

```text
 ---------------- GPU backend ----------------
   ME on GPU=T   batch=16384   determ=F
   eig on GPU=F
   method-I solve on GPU=T   check=F
 ---------------------------------------------
 gpu_init: rank 0 (node-local 0) -> device 0 NVIDIA H100 80GB HBM3
```

Each MPI process uses the GPU numbered (its rank among the processes on its
node) modulo (the number of GPUs it sees), so with more processes than GPUs
several processes share one GPU. Within one job, give each process its own
GPU (`--gres=gpu:v100:2` with `--ntasks=2`, for example). `ECG_GPU_BATCH`
(default 16384) is the largest number of basis-function pairs sent to the GPU
in one call; lower it if the GPU runs out of memory while building the
matrices. `ECG_GPU_EIG=1` pays off for bases larger
than about 300 functions and has no effect on steps that use method `I` or `Q`.

`ECG_GPU_LA=1` moves the method-`I` eigensolve (`GSEPIIS`: the LDLᵀ update of
the factor and the inverse iterations) to the GPU as well, in `RG_0S`,
`RG_1P`, `RG_2D`, and `RG_2P` with one MPI process (it is ignored, with a
message, when more processes run). The device keeps copies of `H − λS`, `S`,
and the factor (about `24·K²` bytes for basis size `K`: 3.5 GB at
`K = 12000`), and only the rows that changed since the previous solve travel
each evaluation. In method-`I` runs at large `K` this solve, not the matrix
elements, dominates a GPU run that leaves it on one CPU core: on a V100 with
`ECG_GPU=1 ECG_GPU_LA=1`, one optimized function of `OPT_CYCLE I` took 0.8 s
for Li `K = 12000` and 2.5 s for Be `K = 10000`, against 11 s and 44 s with
`ECG_GPU=1` alone and 4.4 s and 12 s with 32 MPI processes on one EPYC 7452.
The results agree with the CPU solve to roundoff (relative energy difference
below `1e-15` per solve). `ECG_GPU_LA_CHECK=1` is for testing: it repeats
every solve on the host, verifies the device copies, and prints the
differences (`GPU-LA CHECK` lines), which makes the run much slower.

`PG_0S` accepts `gpu=yes` too, with `ECG_GPU`, `ECG_GPU_EIG`, and
`ECG_GPU_BATCH`; it has no `ECG_GPU_LA` (the program ignores it). Its GPU matrix elements
agree with the CPU (the HD sample inputs reproduce the CPU energies; with
`ECG_GPU=1` alone the basis-generation output is byte-identical), but for small
systems they are slower than the CPU: `MatrixElementsOpt` sizes its work arrays
by the run-time number of symmetry terms, which on the GPU become per-thread
device heap allocations. `ECG_GPU_HEAP` sets that heap in bytes (default 1 GiB;
CUDA's own default of 8 MB is far too small). `ECG_GPU_EIG=1` (cuSOLVER) is
independent of this.

`CG_0S` accepts `gpu=yes` too, with `ECG_GPU`, `ECG_GPU_EIG`, and
`ECG_GPU_BATCH`; it has no `ECG_GPU_LA` (the program ignores it). Its backend mirrors the
`RG_0S` one with complex arithmetic: the matrix elements and their gradients
are complex, so the kernels accumulate real and imaginary parts separately, and
`ECG_GPU_EIG=1` solves the complex Hermitian method-G problem with cuSOLVER's
`Zhegvdx` instead of `Dsygvdx`.

`CUDA_ARCH` is the target GPU's compute capability in `sm_XX` form: compute
capability 8.0 becomes `sm_80`, passed to nvfortran as `-gpu=cc80`. Find the
GPU model with `nvidia-smi` on a compute node, then look up its capability in
[NVIDIA's GPU table](https://developer.nvidia.com/cuda/gpus) (which links a
legacy GPU table). The Makefiles default to `sm_70` for Shabyt/V100 and
`sm_90` for Irgetas/H100; use `CUDA_ARCH=sm_XX` with `make` or
`cuda_arch=sm_XX` with `build.bash` to override the target. The loaded NVHPC
version must support that target. The Makefile variable `CUF_MAXREG`
(255) caps the registers per GPU thread; keep it at 255, since lower values
have produced wrong energies for 9-particle systems with NVHPC 25.9 without
any error message.

The sample inputs `gpu_basis_generation_C_1Se-01` (`ECG_GPU`, `ECG_GPU_LA`),
`gpu_method_I_Li_2Se-01` (`ECG_GPU_LA`), and `gpu_method_G_Be_1Se-01`
(`ECG_GPU_EIG`) in `RG_0S/sample_input` run in under a minute on one GPU and
include reference Slurm scripts `job.sbatch`.

Run GPU calculations inside a Slurm allocation. For Shabyt, a one-rank V100
job submitted from the directory containing `inout.txt` can use:

```bash
#!/bin/bash -l
#SBATCH --partition=NVIDIA
#SBATCH --gres=gpu:v100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=01:00:00

module load NVHPC/25.9-CUDA-12.9.1
export ECG_GPU=1
# Optional for method G: export ECG_GPU_EIG=1
# Optional for method I (one MPI process): export ECG_GPU_LA=1
mpirun --bind-to none -np 1 /absolute/path/to/RG_0S_N5_P8_netlib_gpu
```

For Irgetas/H100, the corresponding request is:

```bash
#!/bin/bash -l
#SBATCH --account=hpcnc
#SBATCH --partition=H100
#SBATCH --qos=hpcnc-h100
#SBATCH --gres=gpu:h100:1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=01:00:00

module load NVHPC/26.5-CUDA-13.2.0
export ECG_GPU=1
# Optional for method G: export ECG_GPU_EIG=1
# Optional for method I (one MPI process): export ECG_GPU_LA=1
mpirun --bind-to none -np 1 /absolute/path/to/RG_0S_N5_P8_netlib_gpu
```

Submit either script with `sbatch run.sbatch`, adjusting the account, QoS,
memory, time, and binary path for your allocation. The `-l` in the first line
makes the job start a login shell, without which the `module` command is
missing on Irgetas; `--bind-to none` is needed because the Open MPI of NVHPC
cannot bind processes to cores inside a Slurm job. The partition and `--gres`
request a GPU compute node; `CUDA_ARCH` only selects the build target and does
not reserve a GPU. Never run calculations on the login node.

Note that `systemdefault` toolchain assumes that the system's default `mpif90` wrapper is accessible out of the box without loading any environment modules - regardless of the underlying compiler or MPI implementation it wraps.

Script `build.bash` can use some common toolchains available in HPC systems/environments that are deployed with `Easybuild` - an open-source software management tool for scientific software, compilers, MPI libraries, BLAS/LAPACK libraries, and related packages. The following `Easybuild` toolchains can be invoked:

| Toolchain argument of `build.bash` | Easybuild module | Description |
| :---: | :---: | :---: |
| systemdefault  | n/a | Default compiler and MPI on a given system referenced by `mpif90` |
| foss-2025b | foss/2025b | GNU Compiler Collection based compiler toolchain |
| foss-2025a | foss/2025a | GNU Compiler Collection based compiler toolchain |
| foss-2024a | foss/2024a | GNU Compiler Collection based compiler toolchain |
| foss-2023b | foss/2023b | GNU Compiler Collection based compiler toolchain |
| intel-2025b | intel/2025b | Intel compilers and libraries |
| intel-2025a | intel/2025a | Intel compilers and libraries |
| intel-2024a | intel/2024a | Intel compilers and libraries |  
| intel-2023b | intel/2023b | Intel compilers and libraries |
| nvhpc-26.9 | NVHPC/26.9-CUDA-13.3.0 | Nvidia compilers and libraries included in NVHPC SDK |
| nvhpc-26.5 | NVHPC/26.5-CUDA-13.2.0 | Nvidia compilers and libraries included in NVHPC SDK |
| nvhpc-25.9 | NVHPC/25.9-CUDA-12.9.1 | Nvidia compilers and libraries included in NVHPC SDK |
| nvhpc-25.3 | NVHPC/25.3-CUDA-12.8.0 | Nvidia compilers and libraries included in NVHPC SDK |

These toolchains are available for the machines `linux-generic`, `ubuntu-generic`, `irgetas`, `shabyt`, and `muon`. The cluster machines `puma`, `ocelote`, and `elgato` have their own sets of toolchains, based on environment modules rather than `Easybuild` (`systemdefault`, `ohpc`, and `intel-2024.0.0` on `puma`; `systemdefault`, `ohpc`, and `intel-2020.4` on `ocelote` and `elgato`); run `build.bash` with no arguments for the complete list.

Users can certainly easily modify `build.bash` to suit their own environment.

## Execution

Any compiled binary file can be executed using multiple MPI processes in a standard way:

```bash
mpirun -np <NPROCS> <BINARYFILE>
```

For example, suppose a user has compiled all codes with a help of `build.bash` script (invoking the `systemdefault` toolchain, which on most Linux machines means `gfortran` compiler with `OpenMPI`). Then the user creates a work directory `ecgpack/jobs/test` for a test calculation of a 4-particle system with the `RG_0S` basis (states with $L=0$ angular momentum quantum number) and places a relevant input file `inout.txt` in that directory. To launch a calculation with double precision using 32 CPU cores the execution command will look as follows:

```bash
mpirun -np 32 ../../bin/systemdefault/release/RG_0S_N4_P8_netlib
```

Note that the input file `inout.txt` (as well as other relevant files, if any) should be located in the same directory where the execution of the binary file takes place.

### Runtime switch of the eigensolver `Q`

The `Q` solver of the seven energy codes has two algorithms for its fresh QR factorizations: a serial one (LAPACK on one MPI process, after which the factors are sent to the other processes) and a distributed blocked Householder factorization that runs on all MPI processes. By default the program chooses: the serial algorithm with one MPI process, otherwise the one that a short timing test at the first factorization of the run predicts to be faster for the given matrix size (for all but small matrices this is the distributed one; for 2850 basis functions in extended precision on 14 cores it takes 2.4 s instead of 40 s). The environment variable `ECG_QR_FACTOR` overrides the choice:

```bash
export ECG_QR_FACTOR=distributed   # or: serial, auto (the default behavior)
mpirun -np 14 ../../bin/systemdefault/release/RG_0S_N4_P10_netlib
```

The value is read by the first MPI process (rank zero) only, so it must be set in the environment of that process, and it is case-insensitive; any other value is ignored. The two algorithms give results that differ by round-off only. Because the automatic choice depends on a timing, set the variable when the results of two runs must agree to the last digit. The variable has no effect on the solvers `G` and `I` or on the off-diagonal matrix-element codes.

## Note on parallel scaling

In ECG calculations, two major computational bottlenecks typically consume the most time:

1. Evaluation of matrix elements
2. Solving the generalized eigenvalue problem (typically by updating the solution obtained in the previous step of the calculation)

The distribution of time between these two tasks varies significantly depending on the calculation type, basis set, number of particles (especially identical ones), basis size, and network interconnect speed.

Which task dominates largely determines the parallel scalability of the simulation:

* Task #1 (Matrix Elements): Highly parallelizable ("embarrassingly parallel"), showing excellent scaling with the number of MPI processes.
* Task #2 (Eigenvalue Problem): Scales significantly worse due to communication overhead and other factors.

Consequently, parallel efficiency is highly system-dependent:

* Poor Scaling: Systems with a small number of particles (e.g., 3) and, at the same time, very large bases (thousands of functions). Here, Task #2 either dominates or takes a significant fraction of CPU time, leading to poor MPI scaling. In this case it makes little sense to use more than a few CPU cores in calculations.
* Linear Scaling: Systems with 5, 6, or more electrons (or other identical particles) and basis sizes that are not gigantic. Here, Task #1 dominates heavily, resulting in nearly linear scaling even across hundreds of MPI processes and multiple nodes, provided a fast network interconnect is used (e.g. Infiniband).

## Note on scaling with the number of particles

The single most important factor determining the cost of a calculation is the number of particles $N$, which is fixed at compile time (see [Number of particles](#number-of-particles) above). The table below gives rough relative timings for the evaluation of one complete set of matrix elements between a pair of basis functions, that is the Hamiltonian matrix element, the overlap matrix element, and their gradients with respect to the nonlinear parameters, as these are evaluated in wave function optimization runs. Permutational symmetry is *not* taken into account here (see the remarks below the table). All values are normalized so that the cheapest case, `RG_0S` with 3 particles, is equal to 1.

| $N$ | RG_0S | RG_1P | RG_2D | RG_2P |
| :---: | :---: | :---: | :---: | :---: |
| 3 | 1.0 | 1.4 | 2.1 | 2.0 |
| 4 | 2.3 | 3.0 | 4.7 | 4.8 |
| 5 | 4.8 | 5.9 | 7.9 | 7.9 |
| 6 | 8.6 | 11 | 14 | 14 |
| 7 | 14 | 16 | 20 | 19 |
| 8 | 21 | 24 | 29 | 28 |
| 9 | 21 | 25 | 33 | 33 |

A few remarks on these numbers and how they should be read:

* The entries are a weighted mix of the two kinds of calls made by the optimizer. During a wave function optimization the minimizer requests the energy alone roughly twice as often as it requests the energy together with the gradient, so the numbers above correspond to a 2:1 ratio of such calls. Gradient evaluations are nevertheless what dominates the total time, because a call with gradients is several times more expensive than a call without them.
* The timings were measured in double precision (fp64) on a single core of one x86 node with the GNU toolchain. Timings obtained on other machines and with other compilers may deviate from these by tens of percent, but the relative pattern, both across basis types and across $N$, is quite stable.
* Bases with a higher angular momentum are more expensive: at a fixed $N$, `RG_1P` costs about 15–40% more than `RG_0S`, while `RG_2D` and `RG_2P` cost anywhere from about 40% more to about twice as much, with the largest relative penalty at small $N$. `RG_2D` and `RG_2P` are practically indistinguishable from each other in this respect, and the small differences between their columns above are well within the noise of the measurement.
* Permutational symmetry acts as an additional multiplicative factor on top of the numbers in the table. The complete matrix element is a sum over the terms retained in the symmetry projector ( $Y^\dagger Y$ operator), and each such term costs about as much as one entry of the table. The number of these terms grows very rapidly, normally as $\sim n!$ , where $n$ is the number of identical particles. For systems with many identical particles it easily exceeds the cost increase due to $N$ itself. This is the reason why calculations with 5 or more electrons are heavily dominated by the evaluation of matrix elements (see [Note on parallel scaling](#note-on-parallel-scaling) above).
* Finally, the total number of matrix elements to be evaluated grows as $K(K+1)/2$ with the basis size $K$, so the total time spent per optimization step is the product of that number, the cost from the table, and the permutational factor.


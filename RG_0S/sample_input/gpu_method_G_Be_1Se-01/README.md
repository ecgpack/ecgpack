# Description

Sample file `inout.txt` in this directory shows the method-`G` eigensolver on one NVIDIA GPU. It contains a basis of 1000 ECG functions for the ground state of Be atom ($^1 S^e$, infinite nuclear mass; 5 particles) and optimizes the first basis function with `OPT_CYCLE G`. Method `G` solves the full generalized eigenvalue problem at every energy evaluation, which costs $\mathcal{O}(K^3)$ operations; it is used, for example, to get the energy of a large basis whose `CURRENT_ENERGY` is not known (a truncated or merged basis) before continuing with method `I`.

The script `job.sbatch` is a reference Slurm script for Shabyt (V100), with the changes for Irgetas (H100) in its header. It runs one MPI process with the runtime switches

- `ECG_GPU=1`: matrix elements and their gradients on the GPU,
- `ECG_GPU_EIG=1`: the method-`G` eigensolver on the GPU (cuSOLVER instead of LAPACK `DSYGVX`).

`ECG_GPU_EIG=1` pays off only for bases larger than about 300 functions; it has no effect on steps that use method `I` or `Q`. At the top of `output.txt` the program reports `eig on GPU=T`.

Build the 5-particle GPU binary as described in `../gpu_basis_generation_C_1Se-01/README.md`, with `nparticles=5`. Then copy `inout.txt` and `job.sbatch` into a job directory such as `jobs/gpu_Be_1Se/` and run `sbatch job.sbatch` there.

The calculation takes about 10 seconds on one V100 (Shabyt) or H100 (Irgetas) GPU; with `ECG_GPU_EIG=0` (LAPACK on one CPU core) it takes about 24 seconds on Shabyt. The initial energy of the basis is -14.6673531093 and the energy after the optimization is about -14.66735311.

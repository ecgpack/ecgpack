# Description

Sample file `inout.txt` in this directory shows the method-`I` eigensolver on one NVIDIA GPU, the usual choice for production calculations. It contains a basis of 2000 ECG functions for the ground state of Li atom ($^2 S^e$, infinite nuclear mass; 4 particles) and optimizes basis functions 1 to 30 with `OPT_CYCLE I`.

Method `I` updates the solution of the generalized eigenvalue problem by inverse iteration at $\mathcal{O}(K^2)$ cost per energy evaluation (see `doc/input_file_format.md`). For an atom with few electrons and a large basis, such as this one, the matrix elements are cheap and this update takes most of the time, so the GPU pays off only if it runs the solver too.

The script `job.sbatch` is a reference Slurm script for Shabyt (V100), with the changes for Irgetas (H100) in its header. It runs one MPI process with the runtime switches

- `ECG_GPU=1`: matrix elements and their gradients on the GPU,
- `ECG_GPU_LA=1`: the method-`I` eigensolver on the GPU as well.

`ECG_GPU_LA=1` works with exactly one MPI process; with more processes the program ignores it and prints `ECG_GPU_LA ignored: it needs exactly 1 MPI process`. The GPU keeps copies of $H-\lambda S$, $S$, and the factorization, about $24K^2$ bytes (96 MB here, 3.5 GB for $K=12000$). At the top of `output.txt` the program reports `method-I solve on GPU=T`.

Build the 4-particle GPU binary as described in `../gpu_basis_generation_C_1Se-01/README.md`, with `nparticles=4`. Then copy `inout.txt` and `job.sbatch` into a job directory such as `jobs/gpu_Li_2Se/` and run `sbatch job.sbatch` there.

The calculation takes about 11 seconds on one V100 (Shabyt) or H100 (Irgetas) GPU; with `ECG_GPU_LA=0` (solver on one CPU core) it takes about 34 seconds on Shabyt, and the gap grows with the basis size. The initial energy of the basis is -7.47806031912 and the energy after the optimization is about -7.478060319130.

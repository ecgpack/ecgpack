# Description

Sample file `inout.txt` in this directory shows a basis generation on one NVIDIA GPU. It contains a basis of 200 ECG functions for the lowest $^1 S^e$ state of the C atom ($1s^2 2s^2 2p^2$, C-12 isotope; 7 particles), grows it to 205 functions with `BASIS_ENL I`, optimizes the whole basis once with `OPT_CYCLE I`, and saves the input with 205 functions in a separate file  
`inout_C_1Se-01-00205.txt`  
A production calculation repeats the same pair of steps with growing basis sizes.

The script `job.sbatch` is a reference Slurm script for Shabyt (V100), with the changes for Irgetas (H100) in its header. It runs one MPI process with the runtime switches

- `ECG_GPU=1`: matrix elements and their gradients on the GPU,
- `ECG_GPU_LA=1`: the method-`I` eigensolver on the GPU as well (with one MPI process only).

The other switches are described in `doc/compilation_and_execution.md`. The program reports at the top of `output.txt` what runs on the GPU (`ME on GPU=T`, `method-I solve on GPU=T`) and which GPU it uses (`gpu_init:`).

Build the 7-particle GPU binary from the repository root on a GPU node (the CUDA link step needs the GPU driver), e.g. on Shabyt:

```bash
sbatch -A hpcnc -p NVIDIA --gres=gpu:v100:1 -n 1 -c 8 -t 00:30:00 --wrap "bash -lc './build.bash machine=shabyt toolchain=nvhpc-25.9 config=release code=RG_0S nparticles=7 precision=8 linalg=netlib gpu=yes'"
```

(on Irgetas: `-p H100 --qos=hpcnc-h100 --gres=gpu:h100:1`, `machine=irgetas toolchain=nvhpc-26.5`). This creates `bin/nvhpc-25.9/release/RG_0S_N7_P8_netlib_gpu` (`bin/nvhpc-26.5/...` on Irgetas). Then copy `inout.txt` and `job.sbatch` into a job directory such as `jobs/gpu_C_1Se/` and run `sbatch job.sbatch` there.

`bash -lc` runs the build in a login shell, because batch jobs on some clusters (Irgetas) start without the `module` command that `build.bash` needs; for the same reason `job.sbatch` starts with `#!/bin/bash -l`.

The calculation takes about 50 seconds on one V100 GPU (Shabyt) and 30 seconds on one H100 (Irgetas). The energy goes from -37.5015817 (200 functions) to about -37.5018 (205 functions); test runs gave -37.501823 and -37.501840 (V100) and -37.501829 (H100). The `RANDOM_SEED` line fixes the random selection, but the GPU sums in a varying order, and the resulting rounding differences can change which candidate functions are accepted, so runs differ in the fifth decimal place.

To use two GPUs of a node, request `--gres=gpu:v100:2` and `--ntasks=2`, start `mpirun` with `-np 2`, and remove `ECG_GPU_LA=1` (it is ignored with more than one MPI process, so the eigensolver returns to the CPU). Each MPI process uses its own GPU (`gpu_init: rank 1 ... -> device 1`). This pays off only for heavier atoms or larger bases: for this small case two V100 GPUs took 80 seconds instead of 49. The messages `Hcol library init failed` that Open MPI may print with two processes are harmless.

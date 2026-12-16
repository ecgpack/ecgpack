#!/bin/bash -l
# Reference Slurm script: RG_0S method I on one GPU (Shabyt, V100).
# Submit it with "sbatch job.sbatch" from the job directory that holds inout.txt.
# On Irgetas (H100) use instead:
#   --partition=H100  --qos=hpcnc-h100  --gres=gpu:h100:1  --cpus-per-task=8  --mem=32G
#   module NVHPC/26.5-CUDA-13.2.0 and the binary built with toolchain nvhpc-26.5
#SBATCH --job-name=gpu_Li_2Se
#SBATCH --account=hpcnc            # your Slurm account
#SBATCH --partition=NVIDIA         # GPU nodes
#SBATCH --gres=gpu:v100:1          # one GPU
#SBATCH --nodes=1
#SBATCH --ntasks=1                 # one MPI process per GPU
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=slurm_%j.log

module load NVHPC/25.9-CUDA-12.9.1   # the toolchain the binary was built with

export ECG_GPU=1          # matrix elements and their gradients on the GPU
export ECG_GPU_LA=1       # method-I eigensolver on the GPU (only with one MPI process)
export OMP_NUM_THREADS=1

# --bind-to none: the Open MPI of NVHPC cannot bind processes inside a Slurm job
mpirun --bind-to none -np 1 ../../bin/nvhpc-25.9/release/RG_0S_N4_P8_netlib_gpu > output.txt 2>&1

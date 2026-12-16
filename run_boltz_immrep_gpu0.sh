#!/bin/bash
#SBATCH --job-name=boltz-immrep-gpu0
#SBATCH --partition=gpu0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --output=slurm-immrep-gpu0-%j.out
#SBATCH --error=slurm-immrep-gpu0-%j.err

cd $SLURM_SUBMIT_DIR

# 1. Carregamento do ambiente Conda
source ~/miniconda3/etc/profile.d/conda.sh
conda activate boltz_env

# 2. Direcionar estritamente para a GPU 0 e ativar kernels CUDA
export CUDA_VISIBLE_DEVICES=0
export BOLTZ_USE_KERNELS=1

# 3. Threads de CPU leves
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK
export MKL_NUM_THREADS=$SLURM_CPUS_PER_TASK
export OMP_DYNAMIC=FALSE

# 4. Gerenciamento de memória PyTorch
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True

echo "=== Iniciando lote de 10.000 complexos IMMREP2025 na GPU 0 em $(date) ==="
echo "Node alocado: $SLURMD_NODENAME"
nvidia-smi

# 5. Execução apontando para a pasta com os 10.000 YAMLs (alpha1/alpha2)
taskset -c 17-20 boltz predict ~/yamls_immrep2025_alpha1_alpha2/ \
    --use_msa_server \
    --accelerator gpu \
    --devices 1 \
    --num_workers 2 \
    --diffusion_samples 1 \
    --recycling_steps 1 \
    --sampling_steps 25 \
    --cache ~/.boltz \
    --override \
    --out_dir boltz_results_immrep2025

echo "=== Predição finalizada em $(date) ==="

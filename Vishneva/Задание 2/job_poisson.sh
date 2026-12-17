#!/bin/bash
#SBATCH --partition=knl
#SBATCH --reservation=knl1
#SBATCH --nodes=4
#SBATCH --ntasks-per-node=4
#SBATCH --cpus-per-task=4
#SBATCH --threads-per-core=1
#SBATCH --time=0-01:00:00
#SBATCH --job-name=poisson
#SBATCH --output=poisson-%j.out
#SBATCH --error=poisson-%j.err

PROBLEM_N=${PROBLEM_N:-560}

echo $(hostname -s)
slurmd -C ; echo

module purge
module load oneapi/2022.3.1/ALL

cd "$SLURM_SUBMIT_DIR"
EXE=./poisson_mpi_$SLURM_JOB_ID
mpicc -std=gnu11 -O3 -march=native -fopenmp -o "$EXE" poisson_mpi.c -lm || exit 1

NODES=${SLURM_JOB_NUM_NODES:-1}
NTASKS=${SLURM_NTASKS:-1}
PPN=$(( NTASKS / NODES ))
if [ "$PPN" -lt 1 ]; then PPN=1; fi
THREADS=${SLURM_CPUS_PER_TASK:-1}
echo "nodes=$NODES ntasks=$NTASKS ppn=$PPN threads=$THREADS N=$PROBLEM_N"

export OMP_NUM_THREADS=$THREADS
export OMP_PROC_BIND=close
export OMP_PLACES=cores
export I_MPI_PIN_DOMAIN=omp

mpirun -n "$NTASKS" -ppn "$PPN" "$EXE" n="$PROBLEM_N" $EXTRA_ARGS

rm -f "$EXE"
[slob_y_i@login lab2]$ cat submit_all.sh
#!/bin/bash
MODE=${MODE:-hybrid}
CORES=${CORES:-72}
NODES=${NODES:-4}
JOB=${JOB:-job_poisson.sh}
export PROBLEM_N=${PROBLEM_N:-560}

if [ "$MODE" = "scaling" ]; then
    for p in 1 2 4 8 16; do
        sbatch --nodes=1 --ntasks-per-node=$p --cpus-per-task=1 --job-name=scal_$p "$JOB"
    done
else
    if [ -n "${PPN_LIST:-}" ]; then list="$PPN_LIST"; else list=$(seq 1 "$CORES"); fi
    for ppn in $list; do
        if [ $(( CORES % ppn )) -ne 0 ]; then continue; fi
        t=$(( CORES / ppn ))
        sbatch --nodes="$NODES" --ntasks-per-node=$ppn --cpus-per-task=$t --job-name=hyb_${ppn}x${t} "$JOB"
    done
fi
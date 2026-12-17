#!/bin/bash
set -u

MODE=${MODE:-hybrid}
MPI_FLAVOR=${MPI_FLAVOR:-openmpi}
NODES=${NODES:-4}
CORES_PER_NODE=${CORES_PER_NODE:-16}
HOSTFILE=${HOSTFILE:-hosts.txt}
N=${N:-560}
EXE=${EXE:-./poisson_mpi}
OUT=${OUT:-results_${MODE}.txt}
REPEATS=${REPEATS:-3}

launch() {
    local procs=$1 threads=$2
    local per_node=$(( (procs + NODES - 1) / NODES ))
    if [ "$procs" -lt "$NODES" ]; then per_node=1; fi
    if [ "$MPI_FLAVOR" = "openmpi" ]; then
        mpirun -np "$procs" --hostfile "$HOSTFILE" \
            --map-by "ppr:${per_node}:node:PE=${threads}" --bind-to core \
            -x OMP_NUM_THREADS="$threads" -x OMP_PROC_BIND=close -x OMP_PLACES=cores \
            "$EXE" n="$N" "${@:3}"
    else
        mpiexec -n "$procs" -ppn "$per_node" -f "$HOSTFILE" \
            -genv OMP_NUM_THREADS "$threads" -genv OMP_PROC_BIND close -genv OMP_PLACES cores \
            -bind-to "core:${threads}" \
            "$EXE" n="$N" "${@:3}"
    fi
}

: > "$OUT"

if [ "$MODE" = "scaling" ]; then
    for procs in 1 2 4 8 16; do
        for r in $(seq "$REPEATS"); do
            launch "$procs" 1 | grep RESULT | tee -a "$OUT"
        done
    done
else
    total=$(( NODES * CORES_PER_NODE ))
    for procs in $(seq "$NODES" "$NODES" "$total"); do
        if [ $(( total % procs )) -ne 0 ]; then continue; fi
        threads=$(( total / procs ))
        for r in $(seq "$REPEATS"); do
            launch "$procs" "$threads" | grep RESULT | tee -a "$OUT"
        done
    done
fi
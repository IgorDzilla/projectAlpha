#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%x-%j.log
set -euo pipefail

export MPLBACKEND=Agg OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
case ${1:-submit} in
  submit)
    cd "$(dirname "$0")/../.."
    script=scripts/cluster/submit.sh
    job=$(sbatch --parsable --job-name=alpha-run "$script" run)
    job=${job%%;*}
    echo "Расчёт: $job"
    sbatch --job-name=alpha-plot --dependency=afterok:"$job" --kill-on-invalid-dep=yes "$script" plot
    ;;
  run)
    hostname
    g++ --version
    cmake --version
    python3 --version
    make run JOBS=1
    ;;
  plot)
    hostname
    make plot
    make check-table
    ;;
  *) exit 2 ;;
esac

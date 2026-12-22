#!/usr/bin/env bash
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=00:30:00
#SBATCH --output=slurm-%x-%j.log
set -euo pipefail

export ALPHA_RUN_LOG=1 PYTHONUNBUFFERED=1
# Slurm по умолчанию объединяет stdout и stderr в --output.
stage() {
  local name=$1 start=$SECONDS rc=0
  shift
  echo "BEGIN $name $(date -u +%FT%TZ)"
  "$@" || rc=$?
  echo "END $name elapsed_s=$((SECONDS-start)) exit_code=$rc"
  return "$rc"
}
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
    stage build make release JOBS=1
    stage series python3 zachet_table.py run
    stage homework python3 hw_series.py calculate
    ;;
  plot)
    hostname
    stage plot make plot
    stage check make check-table
    ;;
  *) exit 2 ;;
esac

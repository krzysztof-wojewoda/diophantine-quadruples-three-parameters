#!/bin/bash
# Submit from the directory containing the Python modules.
# See ALICE_MULTISHIFT.txt for pilot, production and resume commands.
# Keep TOTAL_SHARDS fixed when resubmitting a subset of the array.
#SBATCH --job-name=dn-multishift
#SBATCH --partition=short
#SBATCH --array=0-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=24:00:00
#SBATCH --signal=B:USR1@600
#SBATCH --output=dn-multishift-%A_%a.log
#SBATCH --open-mode=append
#SBATCH --export=NONE

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
case ${1:-} in
    production)
        (( $# >= 2 && $# <= 4 )) || exit 2
        # exec keeps the batch-shell PID for Slurm's advance warning signal.
        exec "${3:-python3}" -Bu dn_multishift_campaign.py task "$2" "$SLURM_ARRAY_TASK_ID" --max-seconds "${4:-85800}"
        ;;
    merge|merge-campaign)
        (( $# == 2 || $# == 3 )) || exit 2
        [[ "$SLURM_ARRAY_TASK_ID" == 0 ]] || exit 2
        script=dn_multishift.py
        [[ $1 != merge-campaign ]] || script=dn_multishift_campaign.py
        trap '' USR1
        exec "${3:-python3}" -Bu "$script" merge "$2"
        ;;
esac
if (( $# < 4 )); then
    echo 'See ALICE_MULTISHIFT.txt for production, pilot and merge commands.' >&2
    exit 2
fi
out=$1
shards=$2
mode=$3
shift 3
case "$mode" in
    search) (( $# >= 2 )) || exit 2; opts=(--gap-min "$1" --gap-max "$2"); shift 2 ;;
    family) opts=(--height "$1"); shift ;;
    seeds)  opts=(--file "$1"); shift ;;
    *) echo "Unknown search mode: $mode" >&2; exit 2 ;;
esac
(( $# <= 2 )) || exit 2
py=${1:-python3}
seconds=${2:-85800}
export OMP_NUM_THREADS=1
export PYTHONUNBUFFERED=1
export PYTHONDONTWRITEBYTECODE=1
"$py" -c 'import sys; sys.exit(0 if sys.version_info >= (3,9) else "Python 3.9+ required")'
# exec keeps the batch-shell PID, so the advance signal reaches Python.
exec "$py" -u dn_multishift.py "$mode" --output "$out" --shards "$shards" \
    --shard "$SLURM_ARRAY_TASK_ID" "${opts[@]}" \
    --checkpoint-seconds 300 --max-seconds "$seconds"

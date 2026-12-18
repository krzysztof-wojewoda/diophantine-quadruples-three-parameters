#!/bin/bash
# Submit from the directory containing the Python modules.
#SBATCH --job-name=dn-multishift-7d
#SBATCH --partition=medium
#SBATCH --time=7-00:00:00
#SBATCH --array=0-0
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --signal=B:USR1@600
#SBATCH --output=dn-multishift-7d-%A_%a.log
#SBATCH --open-mode=append
#SBATCH --export=NONE

set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
if (( $# != 3 )); then
    echo 'Usage: dn_multishift_7day.slurm {production|merge-campaign} OUTPUT PYTHON' >&2
    exit 2
fi

case $1 in
    production)
        # Keeping the process ID delivers Slurm's checkpoint signal to Python.
        exec "$3" -Bu dn_multishift_campaign.py --campaign 7day task "$2" "$SLURM_ARRAY_TASK_ID"
        ;;
    merge-campaign)
        [[ "$SLURM_ARRAY_TASK_ID" == 0 ]] || exit 2
        trap '' USR1
        exec "$3" -Bu dn_multishift_campaign.py --campaign 7day merge "$2"
        ;;
    *) echo "Unknown command: $1" >&2; exit 2 ;;
esac

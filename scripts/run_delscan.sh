#!/bin/bash
# Full delscan run on a Slurm cluster: scan every BAM -> merge -> genotype all x all -> collate.
#
#   bash run_delscan.sh <bams.list> <outdir> <targets_dir>
#
# <targets_dir> must contain: mask_merged.bed, genes.gff, known_RD.bed, groups.tsv
# (sample<TAB>group) and order.txt (column order).
#
# Uses the installed tool: activate the environment first, or set DELSCAN_PY to that
# environment's python. Other settings (all optional):
#   SBATCH_EXTRA   site options, e.g. SBATCH_EXTRA='-p mypartition -q myqos'
#   SAMPLE_REGEX   regex whose first group is the sample name, applied to each BAM file name
#
# Each step is a Slurm job chained on the previous one (afterok), so this script returns
# immediately after submitting. About 1 min per BAM per step at 140x.
set -euo pipefail

LIST=$(readlink -f "$1")
OUT=$(readlink -f "$2")
T=$(readlink -f "$3")
PY=${DELSCAN_PY:-python}
"$PY" -m delscan --version >/dev/null || { echo "delscan is not installed for $PY"; exit 1; }
COMMON="--mask $T/mask_merged.bed --cache $OUT/cache"
RX='${SAMPLE_REGEX:+--sample-regex "$SAMPLE_REGEX"}'   # expanded inside each job
N=$(grep -c . "$LIST")
mkdir -p "$OUT"/{scan,genotype,logs,cache}
cp "$LIST" "$OUT/bams.list"

SB="sbatch --parsable ${SBATCH_EXTRA:-} -t 0:30:00 --mem 16G -c 1 -o $OUT/logs/%x.%A_%a.log"

j1=$($SB -J ds_scan --array=1-"$N" --wrap "
  B=\$(sed -n \${SLURM_ARRAY_TASK_ID}p $OUT/bams.list)
  S=\$($PY -c 'import sys; from delscan.cli import sample_name; print(sample_name(sys.argv[1], sys.argv[2] or None))' \$B \"\${SAMPLE_REGEX:-}\")
  $PY -m delscan scan \$B -o $OUT/scan/\$S $COMMON $RX --gff $T/genes.gff --known $T/known_RD.bed")

j2=$($SB -J ds_merge --dependency=afterok:"$j1" --array=1 --wrap "
  $PY -m delscan merge $OUT/scan/*.calls.tsv -o $OUT/regions.bed")

j3=$($SB -J ds_geno --dependency=afterok:"$j2" --array=1-"$N" --wrap "
  B=\$(sed -n \${SLURM_ARRAY_TASK_ID}p $OUT/bams.list)
  $PY -m delscan genotype $OUT/regions.bed \$B -o $OUT/genotype/\$SLURM_ARRAY_TASK_ID.tsv $COMMON $RX")

j4=$($SB -J ds_collate --dependency=afterok:"$j3" --array=1 --wrap "
  $PY -m delscan collate $OUT/genotype/*.tsv -o $OUT/matrix.tsv --groups $T/groups.tsv --order $T/order.txt")

echo "scan=$j1 merge=$j2 genotype=$j3 collate=$j4"

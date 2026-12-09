#!/bin/bash
#SBATCH --job-name=callable_mask
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH --partition=main
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

# =============================================================================
# callable_mask.sh — BED of callable sites used as denominator for per-bp diversity
#                    statistics and for the ROH filter (Langerak et al. 2027)
#
# Usage:  sbatch --job-name=mask_tope    callable_mask.sh tope_hap1
#         sbatch --job-name=mask_spurdog callable_mask.sh spurdog
#
# A position is CALLABLE when, in >= 50% of the individuals, its read depth
# is between DP_FLOOR and DP_CEIL. These bounds mirror the SNP filters:
#   DP_FLOOR = 5            (genotypes with DP < 5 were set to missing in the SNP filtering)
#   DP_CEIL  = DP_UPPER / n (per-individual share of the site-level maximum depth,
#                            DP_UPPER = 2 x mean site depth used in the SNP filtering)
# Only the kept chromosomes are included (excluded ones are dropped).
#
# Requires: mosdepth, bedtools, htslib (bgzip, tabix)
# Expects (under $ELASMO_ROOT/<species>/, default ROOT = current directory):
#   bam/<sample>_rh.bam (+ index)       final per-individual BAMs used for variant calling
#   <species>_chr_lengths.txt           chromosome name and length, one per line
#
# Output: <species>/diversity_v2/<species>_callable.bed.gz (+ .tbi)
# Per-sample mosdepth files are kept in diversity_v2/mask_work/ so a re-run
# skips finished samples.
# =============================================================================

# activate the environment with mosdepth / bedtools / htslib, e.g.
#   source ~/miniconda3/etc/profile.d/conda.sh && conda activate elasmopower
set -euo pipefail

SP=${1:?"usage: sbatch callable_mask.sh <tope_hap1|spurdog>"}
ROOT=${ELASMO_ROOT:-$(pwd)}
BASE=${ROOT}/${SP}

# ---- species settings --------------------------------------------------------
case ${SP} in
  tope_hap1)
    SAMPLES=(Gg1 Gg2 Gg3 Gg5 Gg6 Gg7 Gg8 Gg9 Gg10 Gg11 Gg13 Gg14 Gg15 Gg16 Gg17 Gg18 Gg19 Gg20 Gg21 Gg22)
    EXCLUDED="chr46 chr48"
    DP_UPPER=477 ;;
  spurdog)
    SAMPLES=(Sa1 Sa2 Sa3 Sa4 Sa5 Sa6 Sa7 Sa8 Sa9 Sa10 Sa11 Sa12 Sa13 Sa14 Sa15 Sa16 Sa17 Sa18 Sa19 Sa20)
    EXCLUDED="chr25 chr27 chr28"
    DP_UPPER=512 ;;
  *) echo "unknown species ${SP}"; exit 1 ;;
esac
BAM_DIR=${BASE}/bam                 # folder with the BAMs used for variant calling
BAM_SUFFIX="_rh.bam"                # BAM name = <sample><suffix>
CHR_LENGTHS=${BASE}/${SP}_chr_lengths.txt
DP_FLOOR=5
# -----------------------------------------------------------------------------

NSAMP=${#SAMPLES[@]}
[ "${DP_UPPER}" -gt 0 ] || { echo "ERROR: set DP_UPPER for ${SP}"; exit 1; }
DP_CEIL=$(( (DP_UPPER + NSAMP - 1) / NSAMP ))      # rounded up
MINCOUNT=$(( (NSAMP + 1) / 2 ))                     # >= 50% of individuals
OUT=${BASE}/diversity_v2
W=${OUT}/mask_work
mkdir -p ${W}

echo "${SP}: ${NSAMP} samples; callable = depth ${DP_FLOOR}-${DP_CEIL} in >= ${MINCOUNT} individuals"
for S in "${SAMPLES[@]}"; do
    [ -f "${BAM_DIR}/${S}${BAM_SUFFIX}" ] || { echo "ERROR: missing ${BAM_DIR}/${S}${BAM_SUFFIX}"; exit 1; }
done

command -v bedtools >/dev/null || { echo "ERROR: bedtools not found (conda install -c bioconda bedtools)"; exit 1; }
command -v mosdepth >/dev/null || { echo "ERROR: mosdepth not found"; exit 1; }

# kept chromosomes as a BED (whole chromosomes), sorted like all other BEDs
awk -v ex=" ${EXCLUDED} " 'BEGIN{OFS="\t"} index(ex, " "$1" ")==0 {print $1, 0, $2}' \
    ${CHR_LENGTHS} | sort -k1,1 -k2,2n > ${W}/kept_chroms.bed

# ---- per-individual callable intervals (mosdepth --quantize) ---------------
for S in "${SAMPLES[@]}"; do
    if [ ! -s ${W}/${S}.callable.bed ]; then
        echo "[$(date)] mosdepth ${S}"
        MOSDEPTH_Q0=LOW MOSDEPTH_Q1=CALLABLE MOSDEPTH_Q2=HIGH \
        mosdepth -t ${SLURM_CPUS_PER_TASK:-4} -n \
            --quantize 0:${DP_FLOOR}:$((DP_CEIL + 1)): \
            ${W}/${S} ${BAM_DIR}/${S}${BAM_SUFFIX}
        zcat ${W}/${S}.quantized.bed.gz | awk 'BEGIN{OFS="\t"} $4=="CALLABLE"{print $1,$2,$3}' \
            > ${W}/${S}.callable.bed
    fi
    # bedtools needs every input sorted the same way (chrom name, then start);
    # mosdepth writes chromosomes in BAM order (chr1, chr2, ... chr10)
    if [ ! -s ${W}/${S}.callable.sorted.bed ]; then
        sort -k1,1 -k2,2n ${W}/${S}.callable.bed > ${W}/${S}.callable.sorted.bed
    fi
done

# ---- positions callable in >= MINCOUNT individuals, kept chromosomes only ----
FILES=()
for S in "${SAMPLES[@]}"; do FILES+=(${W}/${S}.callable.sorted.bed); done
bedtools multiinter -i "${FILES[@]}" \
  | awk -v m=${MINCOUNT} 'BEGIN{OFS="\t"} $4>=m {print $1,$2,$3}' \
  | bedtools intersect -a - -b ${W}/kept_chroms.bed \
  | sort -k1,1 -k2,2n | bedtools merge -i - \
  | bgzip -c > ${OUT}/${SP}_callable.bed.gz
tabix -f -p bed ${OUT}/${SP}_callable.bed.gz

CALL=$(zcat ${OUT}/${SP}_callable.bed.gz | awk '{s+=$3-$2} END{print s+0}')
[ "${CALL}" -gt 0 ] || { echo "ERROR: callable mask is empty — check the log above"; exit 1; }
TOT=$(awk '{s+=$3} END{print s}' ${W}/kept_chroms.bed)
echo "callable: ${CALL} bp of ${TOT} bp kept-chromosome length ($(awk -v a=${CALL} -v b=${TOT} 'BEGIN{printf "%.1f", 100*a/b}')%)"
cat > ${OUT}/${SP}_callable_params.txt <<EOF
species        ${SP}
dp_floor       ${DP_FLOOR}
dp_ceil        ${DP_CEIL}
min_individuals ${MINCOUNT} of ${NSAMP}
excluded_chr   ${EXCLUDED}
callable_bp    ${CALL}
kept_chr_bp    ${TOT}
EOF
echo "done: $(date)"

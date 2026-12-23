#!/bin/bash


SUM_DIR="/home/niejinyi/ldsc/sumstats"
OUTPUT_DIR="/home/niejinyi/0918_ldsc/0918_ldsc_results"
REFERENCE_LD1="eur_w_ld_chr/"
REFERENCE_LD2="1000G_Phase3_baselineLD_v2.2_ldscores/baselineLD."
WEIGHTS1="eur_w_ld_chr/"
WEIGHTS2="1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
FRQ_DIR="1000G_Phase3_frq/1000G.EUR.QC."


BASE_FILE="0918_DR"
OTHER_FILES=(
    "CD"
    "IBD"
    "UC"
    "MS"
    "PSC"
    "MCTD"
    "AOA"
    "COA"
    "PBC"
    "PSO"
    "SjS"
    "RA"
    "GD"
    "HT"
    "SSc"
)

mkdir -p "$OUTPUT_DIR"
mkdir -p "$OUTPUT_DIR/hapmap3_nointercept"
mkdir -p "$OUTPUT_DIR/hapmap3_withintercept"
mkdir -p "$OUTPUT_DIR/1000G_nointercept"
mkdir -p "$OUTPUT_DIR/1000G_withintercept"

for other_file in "${OTHER_FILES[@]}"; do
    ldsc.py \
        --rg "${SUM_DIR}/${BASE_FILE}.sumstats.gz,${SUM_DIR}/${other_file}.sumstats.gz" \
        --ref-ld-chr "$REFERENCE_LD1" \
        --w-ld-chr "$WEIGHTS1" \
        --frqfile-chr "$FRQ_DIR" \
        --chisq-max 5000.0 \
        --no-intercept \
        --out "${OUTPUT_DIR}/hapmap3_nointercept/${BASE_FILE}_${other_file}_hapmap3_nointercept"
    ldsc.py \
        --rg "${SUM_DIR}/${BASE_FILE}.sumstats.gz,${SUM_DIR}/${other_file}.sumstats.gz" \
        --ref-ld-chr "$REFERENCE_LD1" \
        --w-ld-chr "$WEIGHTS1" \
        --frqfile-chr "$FRQ_DIR" \
        --chisq-max 5000.0 \
        --out "${OUTPUT_DIR}/hapmap3_withintercept/${BASE_FILE}_${other_file}_hapmap3_withintercept"
    ldsc.py \
        --rg "${SUM_DIR}/${BASE_FILE}.sumstats.gz,${SUM_DIR}/${other_file}.sumstats.gz" \
        --ref-ld-chr "$REFERENCE_LD2" \
        --w-ld-chr "$WEIGHTS2" \
        --frqfile-chr "$FRQ_DIR" \
        --chisq-max 5000.0 \
        --no-intercept \
        --out "${OUTPUT_DIR}/1000G_nointercept/${BASE_FILE}_${other_file}_1000G_nointercept"
    ldsc.py \
        --rg "${SUM_DIR}/${BASE_FILE}.sumstats.gz,${SUM_DIR}/${other_file}.sumstats.gz" \
        --ref-ld-chr "$REFERENCE_LD2" \
        --w-ld-chr "$WEIGHTS2" \
        --frqfile-chr "$FRQ_DIR" \
        --chisq-max 5000.0 \
        --out "${OUTPUT_DIR}/1000G_withintercept/${BASE_FILE}_${other_file}_1000G_withintercept"
done

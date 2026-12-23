#!/bin/bash

DATA_DIR="/home/niejinyi/202509_processed_data"
REFERENCE_SNPLIST="/home/niejinyi/1000G_EUR_Phase3_plink/hm3_noMHC_final.snplist"
for file in "$DATA_DIR"/*.txt; do
    filename=$(basename "$file" .txt)
    munge_sumstats.py \
        --sumstats "$file" \
        --N-col N \
        --N-cas-col Ncase \
        --N-con-col Ncon \
        --out "0918_$filename" \
        --merge-alleles "$REFERENCE_SNPLIST" \
        --snp SNP \
        --a1 ALT \
        --a2 REF \
        --p P \
        --signed-sumstats BETA,0 \
        --ignore MAF \
        --chunksize 500000
done

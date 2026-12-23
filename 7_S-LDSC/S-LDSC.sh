source ldsc_env/bin/activate

SUM_DIR="/home/niejinyi/0918_ldsc/0918_sumstats"
OUTPUT_DIR="/home/niejinyi/1015_ldsc_celltype_results"
REFERENCE_DIR="/home/niejinyi/ldsc_reference_data"
BASELINE_LDSCORES="${REFERENCE_DIR}/1000G_Phase3_baseline_v1.2_ldscores/baseline."
CELL_TYPE_LDSCORES="${REFERENCE_DIR}/tissue_cell_specific_ldscores"
WEIGHTS_FILE="${REFERENCE_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."

DISEASE_FILES=(0918_DR 0918_AOA 0918_GD 0918_HT 0918_MCTD 0918_MS 0918_PSO 0918_RA 0918_UC)

CELL_TYPES=(
    "ImmGen"
    "Multi_tissue_gene_expr"
)

mkdir -p "$OUTPUT_DIR"
cd "$CELL_TYPE_LDSCORES" || exit 1
for DISEASE_FILE in "${DISEASE_FILES[@]}"; do
for cts in "${CELL_TYPES[@]}"; do
    ldsc.py \
        --h2-cts "${SUM_DIR}/${DISEASE_FILE}.sumstats.gz" \
        --ref-ld-chr "${BASELINE_LDSCORES}" \
        --ref-ld-chr-cts "${CELL_TYPE_LDSCORES}/${cts}.ldcts" \
        --w-ld-chr "${WEIGHTS_FILE}" \
        --out "${OUTPUT_DIR}/${DISEASE_FILE}_vs_${cts}"
done
done

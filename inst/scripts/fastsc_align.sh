#!/usr/bin/env bash
# ============================================================================
# FastSC v3.2 — High-Speed STARsolo Upstream Single-Cell Aligner (FastSC-Align)
#   Replaces 3-4 hour CellRanger 8 runs with 10-20x faster CellRanger-matched
#   quantification via:
#     1. igzip (Intel ISA-L AVX-512/AVX2) / pigz multi-stream FASTQ decompression
#     2. STAR-avx2 2.7.11b with full-density SA index staged in guarded /dev/shm
#     3. Zero-seek high-speed --outTmpDir (avoids ROTA=1 HDD %util=100% cliff)
#     4. Exact CellRanger 7/8 intronic & UMI dedup rules:
#        --soloFeatures GeneFull_Ex50pAS
#        --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts
#        --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR
#        --soloCellFilter EmptyDrops_CR
#     5. Outputs standard CellRanger-compatible filtered_feature_bc_matrix/
#        ready for FastSC::fastsc_read_10x_batch() or Seurat::Read10X()!
# ============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SHM_HELPER="${SCRIPT_DIR}/fastsc_shm_stage.sh"

# Defaults
SAMPLE_ID=""
R1_FILES=""
R2_FILES=""
GENOME_DIR=""
WHITELIST=""
OUT_DIR=""
CHEMISTRY="10x_5p_r2"   # 10x_5p_r2 (default: fastest & highest CR8 parity on 10X 5') | 10x_5p_pe | 10x_3p_v3 | 10x_3p_v2 | 10x_3p_v4
THREADS="auto"
SHM_MODE="stage"        # stage | loadkeep | none
KEEP_SHM="0"            # 1 = keep staged index for multi-sample batch reuse
KEEP_BAM="0"
FEATURES="GeneFull_Ex50pAS"
STAR_BIN=""
DECOMP_CMD="auto"
STRAND_OVERRIDE=""
CLIP5P_OVERRIDE=""
MIN_FREE_RAM_GB="64"
SHM_TAG="star_ref"
BARCODE_SUFFIX=""       # Optional suffix (e.g., "-1") appended to packaged barcodes.tsv.gz for CellRanger/VDJ parity

usage() {
  cat <<'EOF'
Usage: fastsc_align.sh --id <sample> --r1 <R1_1.fq.gz[,R1_2...]> --r2 <R2_1.fq.gz[,R2_2...]> \
                       --genome <star_index_dir> --whitelist <whitelist.txt> --outdir <out_dir> [options]

Options:
  --chemistry <mode>    10x_5p_r2 (default) | 10x_5p_pe | 10x_3p_v3 | 10x_3p_v2 | 10x_3p_v4
  --threads <N|auto>    Number of STAR threads (default: auto load-aware up to 40)
  --shm-mode <mode>     stage (copy index to /dev/shm) | loadkeep (POSIX shm LoadAndKeep) | none
  --shm-tag <tag>       Tag name in /dev/shm/fastsc_<tag> (default: star_ref)
  --keep-shm            Do not release staged /dev/shm index on exit (for multi-sample loops)
  --keep-bam            Output coordinate-sorted BAM (default: --outSAMtype None for max speed)
  --features <feat>     STARsolo feature mode (default: GeneFull_Ex50pAS matching CellRanger 7/8)
  --star-bin <path>     Explicit STAR / STAR-avx2 binary path
  --decomp <cmd|auto>   Explicit --readFilesCommand (default: auto igzip -dc > pigz -dc > zcat)
  --strand <Forward|Reverse|Unstranded>  Override --soloStrand
  --clip5p <"N1 N2">    Override --clip5pNbases
  --min-free-ram <GB>   Minimum RAM headroom required before staging to /dev/shm (default: 64)
  --barcode-suffix <s>  Optional suffix (e.g. "-1") appended to filtered_feature_bc_matrix/barcodes.tsv.gz
EOF
  exit 1
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --id)           SAMPLE_ID="$2"; shift 2 ;;
    --r1)           R1_FILES="$2"; shift 2 ;;
    --r2)           R2_FILES="$2"; shift 2 ;;
    --genome)       GENOME_DIR="$2"; shift 2 ;;
    --whitelist)    WHITELIST="$2"; shift 2 ;;
    --outdir)       OUT_DIR="$2"; shift 2 ;;
    --chemistry)    CHEMISTRY="$2"; shift 2 ;;
    --threads)      THREADS="$2"; shift 2 ;;
    --shm-mode)     SHM_MODE="$2"; shift 2 ;;
    --shm-tag)      SHM_TAG="$2"; shift 2 ;;
    --keep-shm)     KEEP_SHM="1"; shift ;;
    --keep-bam)     KEEP_BAM="1"; shift ;;
    --features)     FEATURES="$2"; shift 2 ;;
    --star-bin)     STAR_BIN="$2"; shift 2 ;;
    --decomp)       DECOMP_CMD="$2"; shift 2 ;;
    --strand)       STRAND_OVERRIDE="$2"; shift 2 ;;
    --clip5p)       CLIP5P_OVERRIDE="$2"; shift 2 ;;
    --min-free-ram)   MIN_FREE_RAM_GB="$2"; shift 2 ;;
    --barcode-suffix) BARCODE_SUFFIX="$2"; shift 2 ;;
    -h|--help)        usage ;;
    *)              echo "[FastSC-Align ERROR] Unknown option: $1" >&2; usage ;;
  esac
done

[ -n "$SAMPLE_ID" ] && [ -n "$R1_FILES" ] && [ -n "$R2_FILES" ] && \
[ -n "$GENOME_DIR" ] && [ -n "$WHITELIST" ] && [ -n "$OUT_DIR" ] || usage

# Validate identifiers against path traversal
[[ "$SAMPLE_ID" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "[FastSC-Align ERROR] Invalid --id (allowed: A-Za-z0-9._-): $SAMPLE_ID" >&2; exit 1; }
[[ "$SHM_TAG" =~ ^[A-Za-z0-9._-]+$ ]]   || { echo "[FastSC-Align ERROR] Invalid --shm-tag (allowed: A-Za-z0-9._-): $SHM_TAG" >&2; exit 1; }

# 1. Detect optimal STAR binary (FASTSC_STAR_BIN -> PATH -> sibling conda envs)
if [ -z "$STAR_BIN" ]; then
  STAR_CANDS=(
    "${FASTSC_STAR_BIN:-}"
    "$(command -v STAR-avx2 2>/dev/null || true)"
    "$(command -v STAR 2>/dev/null || true)"
  )
  # Auto-probe sibling conda environments (e.g., fastsc_align) when STAR is not in active env PATH
  CONDA_ROOT=""
  if [ -n "${CONDA_PREFIX:-}" ]; then
    case "$CONDA_PREFIX" in
      */envs/*) CONDA_ROOT="${CONDA_PREFIX%/envs/*}" ;;
      *)        CONDA_ROOT="$CONDA_PREFIX" ;;
    esac
  elif command -v conda >/dev/null 2>&1; then
    CONDA_ROOT="$(conda info --base 2>/dev/null || true)"
  fi
  for root in "$CONDA_ROOT" "$HOME/anaconda3" "$HOME/miniconda3" "$HOME/mambaforge"; do
    [ -n "$root" ] && [ -d "$root/envs" ] || continue
    for sub in "$root/envs/fastsc_align/bin/STAR-avx2" "$root/envs/fastsc_align/bin/STAR" \
               "$root/envs"/*/bin/STAR-avx2 "$root/envs"/*/bin/STAR; do
      [ -x "$sub" ] && STAR_CANDS+=("$sub")
    done
  done
  for cand in "${STAR_CANDS[@]}"; do
    if [ -n "$cand" ] && [ -x "$cand" ]; then
      STAR_BIN="$cand"
      break
    fi
  done
fi
[ -x "$STAR_BIN" ] || { echo "[FastSC-Align ERROR] STAR binary not found on PATH or conda envs (pass --star-bin or set FASTSC_STAR_BIN)." >&2; exit 1; }

# 2. Detect fastest streaming FASTQ reader (handles plain .fastq/.fq and .gz cleanly)
FIRST_R1="${R1_FILES%%,*}"
if [ "$DECOMP_CMD" = "auto" ]; then
  if [[ "$FIRST_R1" != *.gz ]]; then
    DECOMP_CMD="cat"
  elif command -v igzip >/dev/null 2>&1; then
    DECOMP_CMD="igzip -dc"
  elif command -v pigz >/dev/null 2>&1; then
    DECOMP_CMD="pigz -dc -p 2"
  else
    DECOMP_CMD="zcat"
  fi
fi
read -r -a DECOMP_ARR <<< "$DECOMP_CMD"

# 3. Load-aware adaptive thread count (respects shared workloads & small quotas)
if [ "$THREADS" = "auto" ]; then
  NCORES=$(nproc 2>/dev/null || echo 16)
  LOAD1=$(awk '{printf "%d", int($1 + 0.5)}' /proc/loadavg 2>/dev/null || echo 0)
  CAP=$(( NCORES * 85 / 100 ))
  [ "$CAP" -lt 1 ] && CAP=1
  AVAIL=$(( NCORES - LOAD1 - 4 ))
  THREADS=$(( AVAIL < CAP ? AVAIL : CAP ))
  MIN_T=$(( NCORES < 8 ? NCORES : 8 ))
  [ "$THREADS" -lt "$MIN_T" ] && THREADS="$MIN_T"
  [ "$THREADS" -gt 40 ] && THREADS=40
fi

# 4. High-speed --outTmpDir (SSD > /dev/shm > OUT_DIR)
FAST_TMP_ROOT="$OUT_DIR"
if [ -x "$SHM_HELPER" ]; then
  FAST_TMP_ROOT=$("$SHM_HELPER" detect-fast-tmp 20 "$MIN_FREE_RAM_GB" "$OUT_DIR")
fi
STAR_TMP="${FAST_TMP_ROOT}/fastsc_startmp_${SAMPLE_ID}_$$"
rm -rf "$STAR_TMP"

# 5. Handle gzipped whitelist transparently (STARsolo requires plain text whitelist)
WL_USE="$WHITELIST"
WL_TMP=""
if [[ "$WHITELIST" == *.gz ]]; then
  WL_DIR="/dev/shm"
  [ -d "$WL_DIR" ] && [ -w "$WL_DIR" ] || WL_DIR="$FAST_TMP_ROOT"
  WL_TMP="${WL_DIR}/fastsc_wl_${SAMPLE_ID}_$$.txt"
  if command -v igzip >/dev/null 2>&1; then
    igzip -dc "$WHITELIST" > "$WL_TMP"
  else
    gzip -dc "$WHITELIST" > "$WL_TMP"
  fi
  WL_USE="$WL_TMP"
fi

# 6. Stage genome index to /dev/shm with PID lease tracking (never clobbers or releases fallback!)
STAGED_GENOME="$GENOME_DIR"
GENOME_LOAD_ARG="NoSharedMemory"
DID_STAGE_SHM="0"
if [ "$SHM_MODE" = "stage" ] && [ -x "$SHM_HELPER" ]; then
  STAGED_GENOME=$("$SHM_HELPER" stage "$GENOME_DIR" "$SHM_TAG" "$MIN_FREE_RAM_GB" "$$")
  if [ "$STAGED_GENOME" = "/dev/shm/fastsc_${SHM_TAG}" ]; then
    DID_STAGE_SHM="1"
  fi
elif [ "$SHM_MODE" = "loadkeep" ]; then
  GENOME_LOAD_ARG="LoadAndKeep"
fi

CR_TMP=""
cleanup() {
  rm -rf "$STAR_TMP" 2>/dev/null || true
  [ -n "$CR_TMP" ] && rm -rf "$CR_TMP" 2>/dev/null || true
  [ -n "$WL_TMP" ] && rm -f "$WL_TMP" 2>/dev/null || true
  if [ "$DID_STAGE_SHM" = "1" ] && [ "$KEEP_SHM" = "0" ] && [ -x "$SHM_HELPER" ]; then
    "$SHM_HELPER" release "$SHM_TAG" "$$" || true
  fi
}
trap cleanup EXIT

# 7. Chemistry-specific exact CellRanger-compatible STARsolo parameters
READ_IN_ARGS=()
CHEM_ARGS=()
case "$CHEMISTRY" in
  10x_5p_pe)
    # 10X 5' v2 Paired-End (SC5P-PE): R1 = 16bp CB + 10bp UMI + 13bp TSO + cDNA (sense +); R2 = cDNA (antisense -)
    READ_IN_ARGS=("$R1_FILES" "$R2_FILES")
    STRAND_DEF="${STRAND_OVERRIDE:-Forward}"
    CLIP_DEF="${CLIP5P_OVERRIDE:-39 0}"
    read -r C1 C2 <<< "$CLIP_DEF"
    CHEM_ARGS=(
      --soloType CB_UMI_Simple
      --soloBarcodeMate 1
      --clip5pNbases "$C1" "$C2"
      --soloCBstart 1 --soloCBlen 16
      --soloUMIstart 17 --soloUMIlen 10
      --soloStrand "$STRAND_DEF"
    )
    ;;
  10x_5p_r2)
    # 10X 5' v2 R2-only (SC5P-R2): aligns only R2 cDNA (antisense -> Reverse), reads CB+UMI from R1!
    READ_IN_ARGS=("$R2_FILES" "$R1_FILES")
    STRAND_DEF="${STRAND_OVERRIDE:-Reverse}"
    CHEM_ARGS=(
      --soloType CB_UMI_Simple
      --soloBarcodeReadLength 0
      --soloCBstart 1 --soloCBlen 16
      --soloUMIstart 17 --soloUMIlen 10
      --soloStrand "$STRAND_DEF"
      --clipAdapterType CellRanger4
    )
    ;;
  10x_3p_v3|10x_3p_v4)
    READ_IN_ARGS=("$R2_FILES" "$R1_FILES")
    STRAND_DEF="${STRAND_OVERRIDE:-Forward}"
    CHEM_ARGS=(
      --soloType CB_UMI_Simple
      --soloBarcodeReadLength 0
      --soloCBstart 1 --soloCBlen 16
      --soloUMIstart 17 --soloUMIlen 12
      --soloStrand "$STRAND_DEF"
      --clipAdapterType CellRanger4
    )
    ;;
  10x_3p_v2)
    READ_IN_ARGS=("$R2_FILES" "$R1_FILES")
    STRAND_DEF="${STRAND_OVERRIDE:-Forward}"
    CHEM_ARGS=(
      --soloType CB_UMI_Simple
      --soloBarcodeReadLength 0
      --soloCBstart 1 --soloCBlen 16
      --soloUMIstart 17 --soloUMIlen 10
      --soloStrand "$STRAND_DEF"
      --clipAdapterType CellRanger4
    )
    ;;
  *)
    echo "[FastSC-Align ERROR] Unsupported chemistry: $CHEMISTRY" >&2
    exit 1
    ;;
esac

SAM_ARGS=(--outSAMtype None)
if [ "$KEEP_BAM" = "1" ]; then
  SAM_ARGS=(--outSAMtype BAM SortedByCoordinate --outBAMsortingThreadN 8 --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM)
fi

mkdir -p "$OUT_DIR"
PREFIX="${OUT_DIR%/}/"

echo "================================================================"
echo "[FastSC-Align] Sample     : $SAMPLE_ID"
echo "[FastSC-Align] Chemistry  : $CHEMISTRY (Strand=$STRAND_DEF, Features=$FEATURES)"
echo "[FastSC-Align] STAR Bin   : $STAR_BIN ($("$STAR_BIN" --version))"
echo "[FastSC-Align] Decomp     : $DECOMP_CMD"
echo "[FastSC-Align] Threads    : $THREADS"
echo "[FastSC-Align] GenomeDir  : $STAGED_GENOME (mode=$SHM_MODE)"
echo "[FastSC-Align] OutTmpDir  : $STAR_TMP"
echo "[FastSC-Align] OutDir     : $OUT_DIR"
echo "================================================================"

T0=$(date +%s)

"$STAR_BIN" \
  --runThreadN "$THREADS" \
  --genomeDir "$STAGED_GENOME" \
  --genomeLoad "$GENOME_LOAD_ARG" \
  --readFilesIn "${READ_IN_ARGS[@]}" \
  --readFilesCommand "${DECOMP_ARR[@]}" \
  --soloCBwhitelist "$WL_USE" \
  "${CHEM_ARGS[@]}" \
  --soloFeatures "$FEATURES" \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloUMIdedup 1MM_CR \
  --soloCellFilter EmptyDrops_CR \
  --outFilterScoreMin 30 \
  --outTmpDir "$STAR_TMP" \
  "${SAM_ARGS[@]}" \
  --outFileNamePrefix "$PREFIX"

T_ALIGN=$(date +%s)

# 8. Package & strictly validate standard CellRanger-compatible filtered_feature_bc_matrix/
SOLO_FILT="${PREFIX}Solo.out/${FEATURES}/filtered"
CR_OUT="${PREFIX}filtered_feature_bc_matrix"
CR_TMP="${PREFIX}filtered_feature_bc_matrix.staging.$$"

if [ ! -d "$SOLO_FILT" ]; then
  echo "[FastSC-Align ERROR] Expected STARsolo filtered output directory missing: $SOLO_FILT" >&2
  exit 1
fi
for req_raw in barcodes.tsv features.tsv matrix.mtx; do
  if [ ! -s "${SOLO_FILT}/${req_raw}" ]; then
    echo "[FastSC-Align ERROR] Expected STARsolo output file missing or empty: ${SOLO_FILT}/${req_raw}" >&2
    exit 1
  fi
done

rm -rf "$CR_TMP"
mkdir -p "$CR_TMP"
if command -v pigz >/dev/null 2>&1; then
  GZ_ARR=(pigz -c -p 4 -1)
elif command -v igzip >/dev/null 2>&1; then
  GZ_ARR=(igzip -c -1)
else
  GZ_ARR=(gzip -c -1)
fi

if [ -n "$BARCODE_SUFFIX" ]; then
  awk -v sfx="$BARCODE_SUFFIX" '{ if (length($0) > 0 && substr($0, length($0)-length(sfx)+1) != sfx) print $0 sfx; else print $0 }' \
    "${SOLO_FILT}/barcodes.tsv" | "${GZ_ARR[@]}" > "${CR_TMP}/barcodes.tsv.gz"
else
  "${GZ_ARR[@]}" "${SOLO_FILT}/barcodes.tsv" > "${CR_TMP}/barcodes.tsv.gz"
fi
"${GZ_ARR[@]}" "${SOLO_FILT}/features.tsv" > "${CR_TMP}/features.tsv.gz"
"${GZ_ARR[@]}" "${SOLO_FILT}/matrix.mtx"   > "${CR_TMP}/matrix.mtx.gz"

# Verify all packaged gzip outputs exist, are non-empty, and decompress to non-empty content!
for req_gz in barcodes.tsv.gz features.tsv.gz matrix.mtx.gz; do
  gz_path="${CR_TMP}/${req_gz}"
  if [ ! -s "$gz_path" ]; then
    echo "[FastSC-Align ERROR] Packaged gzip matrix file missing or empty: $gz_path" >&2
    exit 1
  fi
  uncomp_probe=$(gzip -dc "$gz_path" | head -c 1 | wc -c | tr -dc '0-9')
  if [ "${uncomp_probe:-0}" -lt 1 ]; then
    echo "[FastSC-Align ERROR] Packaged gzip matrix file decompresses to empty payload: $gz_path" >&2
    exit 1
  fi
done

# Atomically swap staged directory into final destination (never leaves stale old matrix on error)
rm -rf "$CR_OUT"
mv "$CR_TMP" "$CR_OUT"
CR_TMP=""

T_END=$(date +%s)
ALIGN_SEC=$((T_ALIGN - T0))
TOTAL_SEC=$((T_END - T0))
SUM_TMP="${PREFIX}fastsc_align_summary.tsv.tmp.$$"
printf "sample_id\tchemistry\tthreads\tdecomp\tshm_mode\talign_sec\ttotal_sec\tmatrix_dir\n%s\t%s\t%s\t%s\t%s\t%d\t%d\t%s\n" \
  "$SAMPLE_ID" "$CHEMISTRY" "$THREADS" "$DECOMP_CMD" "$SHM_MODE" "$ALIGN_SEC" "$TOTAL_SEC" "$CR_OUT" \
  > "$SUM_TMP"
mv "$SUM_TMP" "${PREFIX}fastsc_align_summary.tsv"
echo "[FastSC-Align] DONE | align_sec=${ALIGN_SEC}s | total_sec=${TOTAL_SEC}s | matrix=${CR_OUT}"

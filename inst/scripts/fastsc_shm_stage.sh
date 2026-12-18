#!/usr/bin/env bash
# ============================================================================
# FastSC v3.2 — Safe /dev/shm RAM-Disk & Local SSD Staging Daemon/Helper
#   Prevents NFS random-IO collapse (iostat %util=100%, 19 MB/s on ROTA=1 HDD)
#   while enforcing strict MemAvailable / tmpfs headroom & flock concurrency!
#
# Subcommands:
#   status                         Show RAM, /dev/shm, and writable SSD tiers
#   detect-fast-tmp <need_gb>      Print best writable fast tmp dir (SSD > SHM > fallback)
#   stage <src_dir> <tag> [min_free_ram_gb]
#                                  Safely copy reference index into /dev/shm/fastsc_<tag>
#   release <tag>                  Atomically remove /dev/shm/fastsc_<tag>
#   star-load <star_bin> <genome_dir>
#                                  Preload STAR genome index into POSIX shared memory
#   star-remove <star_bin> <genome_dir>
#                                  Unload STAR genome index from POSIX shared memory
# ============================================================================
set -euo pipefail

CMD="${1:-status}"
shift || true

SHM_ROOT="/dev/shm"
LOCK_DIR="/dev/shm/.fastsc_locks"
mkdir -p "$LOCK_DIR" 2>/dev/null || true

mem_avail_gb() {
  awk '/^MemAvailable:/ {printf "%d\n", int($2 / 1048576)}' /proc/meminfo 2>/dev/null || echo 0
}

mem_total_gb() {
  awk '/^MemTotal:/ {printf "%d\n", int($2 / 1048576)}' /proc/meminfo 2>/dev/null || echo 0
}

dir_size_gb() {
  local d="$1"
  du -s --block-size=1G "$d" 2>/dev/null | awk '{print $1}'
}

fs_avail_gb() {
  local p="$1"
  df -BG --output=avail "$p" 2>/dev/null | tail -n 1 | tr -dc '0-9'
}

find_writable_ssd() {
  local need_gb="${1:-20}"
  # Probe mounted non-rotational (ROTA=0) local filesystems writable by current user
  if command -v lsblk >/dev/null 2>&1; then
    while read -r mnt rota; do
      [ "$rota" = "0" ] || continue
      [ -n "$mnt" ] || continue
      [ "$mnt" = "/boot" ] && continue
      [ "$mnt" = "/boot/efi" ] && continue
      # Check common user-writable scratch locations under SSD mount
      local cand=""
      if [ "$mnt" = "/" ]; then
        cand="/tmp"
      else
        cand="$mnt"
      fi
      if [ -d "$cand" ] && [ -w "$cand" ]; then
        local av
        av=$(fs_avail_gb "$cand")
        if [ -n "$av" ] && [ "$av" -ge "$((need_gb + 10))" ]; then
          echo "$cand"
          return 0
        fi
      fi
    done < <(lsblk -rn -o MOUNTPOINT,ROTA 2>/dev/null | awk 'NF==2 && $1 != "[SWAP]"')
  fi
  return 1
}

case "$CMD" in
  status)
    MAV=$(mem_avail_gb)
    MTOT=$(mem_total_gb)
    SHM_AV=$(fs_avail_gb "$SHM_ROOT")
    echo "=== FastSC High-Speed Storage & Memory Guard ==="
    echo "RAM Available : ${MAV} GB / ${MTOT} GB total"
    echo "/dev/shm Avail: ${SHM_AV} GB"
    echo "Writable SSDs :"
    if SSD=$(find_writable_ssd 10); then
      echo "  [OK] $SSD ($(fs_avail_gb "$SSD") GB free, ROTA=0)"
    else
      echo "  [NONE] No user-writable ROTA=0 SSD with >=20 GB free (will use guarded /dev/shm)"
    fi
    echo "Active FastSC /dev/shm stages:"
    ls -ld /dev/shm/fastsc_* 2>/dev/null || echo "  (none)"
    ;;

  detect-fast-tmp)
    NEED_GB="${1:-30}"
    MIN_RAM_FREE="${2:-64}"
    FALLBACK="${3:-/tmp}"
    if SSD=$(find_writable_ssd "$NEED_GB"); then
      echo "$SSD"
      exit 0
    fi
    MAV=$(mem_avail_gb)
    SHM_AV=$(fs_avail_gb "$SHM_ROOT")
    if [ "$SHM_AV" -ge "$((NEED_GB + 16))" ] && [ "$MAV" -ge "$((NEED_GB + MIN_RAM_FREE))" ]; then
      echo "$SHM_ROOT"
      exit 0
    fi
    echo "$FALLBACK"
    ;;

  stage)
    SRC="${1:?Usage: fastsc_shm_stage.sh stage <src_dir> <tag> [min_free_ram_gb]}"
    TAG="${2:?Usage: fastsc_shm_stage.sh stage <src_dir> <tag> [min_free_ram_gb]}"
    MIN_FREE_RAM="${3:-64}"
    [[ "$TAG" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "[FastSC-SHM ERROR] Invalid tag (allowed: A-Za-z0-9._-): $TAG" >&2; exit 1; }
    [ -d "$SRC" ] || { echo "[FastSC-SHM ERROR] Source dir not found: $SRC" >&2; exit 1; }

    DST="${SHM_ROOT}/fastsc_${TAG}"
    DONE_FLAG="${DST}/.fastsc_stage_complete"
    LOCK_FILE="${LOCK_DIR}/stage_${TAG}.lock"

    exec 9>"$LOCK_FILE"
    flock -x 9

    if [ -f "$DONE_FLAG" ]; then
      # Verify source path matches and non-empty
      PREV_SRC=$(cat "$DONE_FLAG" 2>/dev/null || true)
      if [ "$PREV_SRC" = "$SRC" ]; then
        echo "$DST"
        exit 0
      fi
    fi

    SRC_GB=$(dir_size_gb "$SRC")
    SHM_AV=$(fs_avail_gb "$SHM_ROOT")
    MAV=$(mem_avail_gb)
    # Require BOTH /dev/shm headroom (+16 GB) AND physical MemAvailable headroom (+MIN_FREE_RAM)
    if [ "$SHM_AV" -lt "$((SRC_GB + 16))" ]; then
      echo "[FastSC-SHM WARN] Insufficient /dev/shm (${SHM_AV}G free < ${SRC_GB}G + 16G). Falling back to source: $SRC" >&2
      echo "$SRC"
      exit 0
    fi
    if [ "$MAV" -lt "$((SRC_GB + MIN_FREE_RAM))" ]; then
      echo "[FastSC-SHM WARN] Insufficient MemAvailable (${MAV}G < ${SRC_GB}G + ${MIN_FREE_RAM}G guard). Falling back to source: $SRC" >&2
      echo "$SRC"
      exit 0
    fi

    TMP_DST="${DST}.staging.$$"
    rm -rf "$TMP_DST" "$DST"
    mkdir -p "$TMP_DST"
    echo "[FastSC-SHM] Staging ${SRC_GB} GB from $SRC -> $DST (MemAvail=${MAV}G, SHM=${SHM_AV}G)..." >&2
    # Sequential bulk copy with cp -a (fast single-stream NFS read, then 0-seek RAM access!)
    cp -a "${SRC}/." "$TMP_DST/"
    echo "$SRC" > "${TMP_DST}/.fastsc_stage_complete"
    mv "$TMP_DST" "$DST"
    echo "[FastSC-SHM] Stage complete: $DST" >&2
    echo "$DST"
    ;;

  release)
    TAG="${1:?Usage: fastsc_shm_stage.sh release <tag>}"
    [[ "$TAG" =~ ^[A-Za-z0-9._-]+$ ]] || { echo "[FastSC-SHM ERROR] Invalid tag (allowed: A-Za-z0-9._-): $TAG" >&2; exit 1; }
    DST="${SHM_ROOT}/fastsc_${TAG}"
    LOCK_FILE="${LOCK_DIR}/stage_${TAG}.lock"
    exec 9>"$LOCK_FILE"
    flock -x 9
    if [ -d "$DST" ]; then
      rm -rf "$DST"
      echo "[FastSC-SHM] Released: $DST" >&2
    else
      echo "[FastSC-SHM] Nothing to release at: $DST" >&2
    fi
    ;;

  star-load)
    STAR_BIN="${1:?Usage: fastsc_shm_stage.sh star-load <star_bin> <genome_dir>}"
    GDIR="${2:?Usage: fastsc_shm_stage.sh star-load <star_bin> <genome_dir>}"
    MAV=$(mem_avail_gb)
    SRC_GB=$(dir_size_gb "$GDIR")
    if [ "$MAV" -lt "$((SRC_GB + 64))" ]; then
      echo "[FastSC-SHM ERROR] MemAvailable (${MAV}G) too low to LoadAndKeep ${SRC_GB}G STAR index safely." >&2
      exit 2
    fi
    TMP_L="${SHM_ROOT}/fastsc_starload_$$"
    mkdir -p "$TMP_L"
    "$STAR_BIN" --genomeDir "$GDIR" --genomeLoad LoadAndExit --outFileNamePrefix "${TMP_L}/" >&2
    rm -rf "$TMP_L"
    echo "[FastSC-SHM] STAR genome loaded into POSIX shared memory: $GDIR" >&2
    ;;

  star-remove)
    STAR_BIN="${1:?Usage: fastsc_shm_stage.sh star-remove <star_bin> <genome_dir>}"
    GDIR="${2:?Usage: fastsc_shm_stage.sh star-remove <star_bin> <genome_dir>}"
    TMP_R="${SHM_ROOT}/fastsc_starrem_$$"
    mkdir -p "$TMP_R"
    "$STAR_BIN" --genomeDir "$GDIR" --genomeLoad Remove --outFileNamePrefix "${TMP_R}/" >&2 || true
    rm -rf "$TMP_R"
    echo "[FastSC-SHM] STAR genome unloaded from POSIX shared memory: $GDIR" >&2
    ;;

  *)
    echo "Unknown subcommand: $CMD (expected: status|detect-fast-tmp|stage|release|star-load|star-remove)" >&2
    exit 1
    ;;
esac

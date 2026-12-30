#!/usr/bin/env bash
# Build an isolated STAR 2.7.11b + FastSC PE-mate binary (Linux x86_64 AVX2).
# Arguments: locally downloaded official release archive; fresh destination; jobs.
set -euo pipefail
umask 077
top=$(cd "$(dirname "$0")" && pwd -P)
source_file=$(realpath -e "${1:?provide STAR-2.7.11b.tar.gz}")
dest=${2:?choose a NEW build directory}
jobs=${3:-4}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]]
echo "3f65305e4112bd154c7e22b333dcdaafc681f4a895048fa30fa7ae56cac408e7  $source_file"|sha256sum -c -
grep -qw avx2 /proc/cpuinfo
for tool in make g++ gcc patch xxd;do command -v "$tool" >/dev/null;done
mkdir -m 700 "$dest"
cd "$dest"
tar -xzf "$source_file" --strip-components=1 STAR-2.7.11b/source STAR-2.7.11b/LICENSE
patch --batch --forward --fuzz=0 -p1 < "$top/star-2.7.11b-pe.patch"
cd source
export CXXFLAGS="-O3 -Wno-register -march=x86-64 -mavx2 ${CXXFLAGS:-}"
if [[ -n "${CONDA_PREFIX:-}" ]];then
 export CXXFLAGS="-idirafter $CONDA_PREFIX/include $CXXFLAGS"
 export CPPFLAGS="-idirafter $CONDA_PREFIX/include ${CPPFLAGS:-}"
 export LDFLAGS="-L$CONDA_PREFIX/lib -Wl,-rpath,$CONDA_PREFIX/lib ${LDFLAGS:-}"
fi
make -j"$jobs" STAR CXXFLAGSextra="-mavx2"
test "$(./STAR --version)" = 2.7.11b
test "$(./STAR --fastsc-pe-version)" = FastSC-PE-4.0.4
cp STAR ../STAR-2.7.11b-fastsc-pe
cd ..
sha256sum STAR-2.7.11b-fastsc-pe > STAR-2.7.11b-fastsc-pe.sha256

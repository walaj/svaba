#!/bin/bash
# Build a portable, fully static Linux x86_64 svaba binary with jemalloc linked in.
#
#   scripts/build_release.sh [GIT_REF] [OUT_DIR]
#     GIT_REF   commit / tag to build (default HEAD)
#     OUT_DIR   work + output directory (default ./release)
#
# The binary has no shared-library dependencies (glibc, libstdc++, htslib,
# zlib, lzma, bz2, libdeflate, sqlite3 and jemalloc are all linked statically),
# so it runs on any x86_64 Linux with a CPU from about 2009 on (x86-64-v2).
# htslib is built from source without libcurl / plugins: no http://, s3:// or
# gs:// input, local files only. `svaba postprocess` still needs `samtools` on
# PATH for its BAM sort.
#
# Needs: git, cmake, gcc/g++, make, curl, and the static libraries
# libz.a liblzma.a libbz2.a libdeflate.a libsqlite3.a libjemalloc.a
# (Debian: zlib1g-dev liblzma-dev libbz2-dev libdeflate-dev libsqlite3-dev
# libjemalloc-dev).
set -euo pipefail

REF=${1:-HEAD}
OUT=$(mkdir -p "${2:-release}" && cd "${2:-release}" && pwd)
REPO=$(cd "$(dirname "$0")/.." && pwd)
HTS_VER=${HTS_VER:-1.21}
MARCH=${MARCH:-x86-64-v2}
JOBS=${JOBS:-$(nproc)}
OPT="-O3 -march=$MARCH -ffp-contract=off"

SRC=$OUT/src
rm -rf "$SRC" "$OUT/build"
git clone -q "$REPO" "$SRC"
git -C "$SRC" checkout -q "$REF"
# submodules from the local checkout when present (no network needed)
git -C "$SRC" -c protocol.file.allow=always submodule update -q --init --recursive \
  --reference "$REPO/SeqLib" 2>/dev/null ||
  git -C "$SRC" submodule update -q --init --recursive
HASH=$(git -C "$SRC" rev-parse --short HEAD)
echo "building svaba ($HASH), htslib $HTS_VER, $OPT"

# --- htslib, static, no network backends ---
HTS=$OUT/htslib-$HTS_VER
if [[ ! -f $HTS/install/lib/libhts.a ]]; then
  rm -rf "$HTS"
  curl -sL "https://github.com/samtools/htslib/releases/download/$HTS_VER/htslib-$HTS_VER.tar.bz2" |
    tar -xj -C "$OUT"
  (cd "$HTS" && ./configure -q --prefix="$HTS/install" --disable-libcurl --disable-plugins \
      --disable-gcs --disable-s3 --with-libdeflate CFLAGS="$OPT -g" &&
    make -s -j "$JOBS" lib-static && make -s install >/dev/null)
  rm -f "$HTS"/install/lib/libhts.so*
fi

# --- bwa + fermi-lite (their Makefiles ignore CMake flags) ---
SUBFLAGS="-g $OPT -fno-omit-frame-pointer -Wall -Wno-unused-function"
make -s -C "$SRC/SeqLib/bwa" -j "$JOBS" CFLAGS="$SUBFLAGS" libbwa.a
make -s -C "$SRC/SeqLib/fermi-lite" -j "$JOBS" CFLAGS="$SUBFLAGS" libfml.a

# --- svaba ---
A=/usr/lib/x86_64-linux-gnu
cmake -S "$SRC" -B "$OUT/build" \
  -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_C_FLAGS_RELWITHDEBINFO="$OPT -g -DNDEBUG" \
  -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="$OPT -g -DNDEBUG" \
  -DZLIB_LIBRARY="$A/libz.a" -DLZMA_LIBRARY="$A/liblzma.a" \
  -DBZIP2_LIBRARY_RELEASE="$A/libbz2.a" -DBZIP2_LIBRARIES="$A/libbz2.a" \
  -DSQLite3_LIBRARY="$A/libsqlite3.a" \
  -DCMAKE_DISABLE_FIND_PACKAGE_PkgConfig=ON \
  -DCMAKE_DISABLE_FIND_PACKAGE_htslib=ON \
  -DHTSLIB_INCLUDE_DIR="$HTS/install/include" \
  -DHTSLIB_LIBRARY="$HTS/install/lib/libhts.a" \
  -DUSE_JEMALLOC=ON -DJEMALLOC_LIB="${JEMALLOC_A:-$A/libjemalloc.a}" \
  -DCMAKE_EXE_LINKER_FLAGS="-static" \
  -DCMAKE_CXX_STANDARD_LIBRARIES="-ldeflate -llzma -lbz2 -lz -lpthread -ldl -lm" \
  > "$OUT/cmake.log"
cmake --build "$OUT/build" --target svaba -j "$JOBS" > "$OUT/build.log" 2>&1 ||
  { tail -40 "$OUT/build.log"; exit 1; }

BIN=$OUT/build/svaba
if ldd "$BIN" 2>&1 | grep -q '=>'; then echo "ERROR: binary is not static"; ldd "$BIN"; exit 1; fi
"$BIN" --version
VER=$("$BIN" --version | awk 'NR==1{print $2}')

NAME=svaba-$VER-linux-x86_64
PKG=$OUT/$NAME
rm -rf "$PKG" && mkdir -p "$PKG"
cp "$BIN" "$PKG/svaba"
strip --strip-debug "$PKG/svaba"
cp "$SRC/LICENSE" "$SRC/README.md" "$SRC/CHANGELOG.md" "$PKG/" 2>/dev/null || true
tar -C "$OUT" -czf "$OUT/$NAME.tar.gz" "$NAME"
(cd "$OUT" && sha256sum "$NAME.tar.gz" > "$NAME.tar.gz.sha256")
ls -l "$OUT/$NAME.tar.gz"; cat "$OUT/$NAME.tar.gz.sha256"

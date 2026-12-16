#!/usr/bin/env bash
# Build static libhts.a (htslib 1.21) for self-contained CHIASM binary wheels.
set -euo pipefail

HTSLIB_VER="1.21"
HTSLIB_SHA256="84b510e735f4963641f26fd88c8abdee81ff4cb62168310ae716636aac0f1823"
PREFIX="${CHIASM_HTSLIB_DIR:-/tmp/chiasm-htslib}"

if [ -f "${PREFIX}/lib/libhts.a" ] && [ -f "${PREFIX}/include/htslib/sam.h" ]; then
    echo "Using existing static htslib at ${PREFIX}"
    exit 0
fi

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/htslib-build.XXXXXX")"
trap 'rm -rf "${WORK_DIR}"' EXIT

URL="https://github.com/samtools/htslib/releases/download/${HTSLIB_VER}/htslib-${HTSLIB_VER}.tar.bz2"
TARBALL="${WORK_DIR}/htslib-${HTSLIB_VER}.tar.bz2"

echo "Downloading htslib ${HTSLIB_VER}..."
curl -fsSL --retry 3 -o "${TARBALL}" "${URL}"

if command -v sha256sum >/dev/null 2>&1; then
    ACTUAL_SHA="$(sha256sum "${TARBALL}" | awk '{print $1}')"
else
    ACTUAL_SHA="$(shasum -a 256 "${TARBALL}" | awk '{print $1}')"
fi

if [ "${ACTUAL_SHA}" != "${HTSLIB_SHA256}" ]; then
    echo "ERROR: htslib SHA-256 mismatch: expected ${HTSLIB_SHA256}, got ${ACTUAL_SHA}" >&2
    exit 1
fi

tar -xjf "${TARBALL}" -C "${WORK_DIR}"
cd "${WORK_DIR}/htslib-${HTSLIB_VER}"

EXTRA_CFLAGS="-O3 -fPIC"
EXTRA_CPPFLAGS="${CPPFLAGS:-}"
EXTRA_LDFLAGS="${LDFLAGS:-}"
if [ -n "${CONDA_PREFIX:-}" ] && [ -d "${CONDA_PREFIX}/include" ]; then
    EXTRA_CPPFLAGS="${EXTRA_CPPFLAGS} -I${CONDA_PREFIX}/include"
    EXTRA_LDFLAGS="${EXTRA_LDFLAGS} -L${CONDA_PREFIX}/lib"
fi
if [ "$(uname -s)" = "Darwin" ] && command -v brew >/dev/null 2>&1; then
    XZ_PREFIX="$(brew --prefix xz 2>/dev/null || true)"
    if [ -n "${XZ_PREFIX}" ] && [ -d "${XZ_PREFIX}/include" ]; then
        EXTRA_CPPFLAGS="-I${XZ_PREFIX}/include"
        EXTRA_LDFLAGS="-L${XZ_PREFIX}/lib"
    fi
fi

CC_PROBE="${CC:-$(command -v gcc || command -v clang || command -v cc)}"
EXTRA_CFG=""
if ! echo '#include <bzlib.h>' | "${CC_PROBE}" -E ${EXTRA_CPPFLAGS} - >/dev/null 2>&1; then
    EXTRA_CFG="${EXTRA_CFG} --disable-bz2"
fi
if ! echo '#include <lzma.h>' | "${CC_PROBE}" -E ${EXTRA_CPPFLAGS} - >/dev/null 2>&1; then
    EXTRA_CFG="${EXTRA_CFG} --disable-lzma"
fi

./configure \
    --prefix="${PREFIX}" \
    --disable-libcurl \
    --disable-gcs \
    --disable-s3 \
    --disable-plugins \
    --without-libdeflate \
    ${EXTRA_CFG} \
    CFLAGS="${EXTRA_CFLAGS}" \
    CPPFLAGS="${EXTRA_CPPFLAGS}" \
    LDFLAGS="${EXTRA_LDFLAGS}"

LINK_LIBS="z"
grep -q '^#define HAVE_LIBBZ2 1' config.h && LINK_LIBS="${LINK_LIBS} bz2"
grep -q '^#define HAVE_LIBLZMA 1' config.h && LINK_LIBS="${LINK_LIBS} lzma"

JOBS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 4)"
make -j"${JOBS}" AR="${AR:-ar}" RANLIB="${RANLIB:-ranlib}" lib-static
mkdir -p "${PREFIX}/lib" "${PREFIX}/include/htslib"
cp libhts.a "${PREFIX}/lib/libhts.a"
cp htslib/*.h "${PREFIX}/include/htslib/"
printf '%s\n' "${LINK_LIBS}" > "${PREFIX}/htslib_libs.txt"
echo "Installed static htslib ${HTSLIB_VER} into ${PREFIX}"

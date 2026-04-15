#!/bin/sh
set -eu

REPO="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
BUILD_ROOT="${1:-$REPO/build/macos-arm64}"
BINARY_NAME="${2:-mmseqs}"
CPUS="${CPUS:-$(sysctl -n hw.ncpu)}"

require_cmd() {
    if ! command -v "$1" >/dev/null 2>&1; then
        echo "Missing required command: $1" >&2
        exit 1
    fi
}

require_cmd cmake
require_cmd make
require_cmd rustup
require_cmd cargo
require_cmd clang

if [ "$(uname -s)" != "Darwin" ]; then
    echo "This script is for macOS only." >&2
    exit 1
fi

if [ "$(uname -m)" != "arm64" ]; then
    echo "This script is intended to run on Apple Silicon (arm64)." >&2
    exit 1
fi

rustup target add aarch64-apple-darwin >/dev/null
git -C "$REPO" submodule update --init --recursive

export MACOSX_DEPLOYMENT_TARGET=11.0

rm -rf "$BUILD_ROOT"
mkdir -p "$BUILD_ROOT/build_arm64"
cd "$BUILD_ROOT/build_arm64"

cmake \
    -DCMAKE_BUILD_TYPE=Release \
    -DHAVE_TESTS=0 \
    -DHAVE_MPI=0 \
    -DREQUIRE_OPENMP=0 \
    -DHAVE_ARM8=1 \
    -DCMAKE_OSX_ARCHITECTURES=arm64 \
    -DCMAKE_C_FLAGS="-arch arm64" \
    -DCMAKE_CXX_FLAGS="-arch arm64" \
    -DCMAKE_ASM_FLAGS="-arch arm64" \
    -DBUILD_SHARED_LIBS=OFF \
    -DCMAKE_FIND_LIBRARY_SUFFIXES=".a" \
    -DRust_CARGO_TARGET=aarch64-apple-darwin \
    "$REPO"

make -j"${CPUS}"

echo
echo "Built binary:"
echo "$BUILD_ROOT/build_arm64/src/${BINARY_NAME}"

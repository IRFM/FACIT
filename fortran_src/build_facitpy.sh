#!/usr/bin/env bash
# Portable f2py build script for FACIT (works with gfortran on Linux & macOS,
# auto-detecting FlexiBLAS vs standard LAPACK/BLAS).
set -euo pipefail

cd "$(dirname "$0")"
PYTHON_BIN="${PYTHON:-python3}"

# Detect linear algebra linker flags
BLAS_FLAGS="-llapack -lblas"
if command -v gfortran >/dev/null 2>&1; then
    if echo "program t; end" | gfortran -x f95 - -lflexiblas -o /tmp/.facit_blas_$$ 2>/dev/null; then
        BLAS_FLAGS="-lflexiblas"
    fi
    rm -f /tmp/.facit_blas_$$
fi

echo "[build_facitpy.sh] Compiling facitpy with ${PYTHON_BIN} + gfortran (${BLAS_FLAGS})..."
# shellcheck disable=SC2086
SETUPTOOLS_USE_DISTUTILS=stdlib "$PYTHON_BIN" -m numpy.f2py \
    -c constants.f90 facit.f90 \
    -m facitpy \
    --fcompiler=gnu95 \
    --f90flags="-O2 -fPIC -ffree-line-length-none" \
    $BLAS_FLAGS

echo "[build_facitpy.sh] Built: $(ls -1 facitpy*.so 2>/dev/null | head -n 1)"

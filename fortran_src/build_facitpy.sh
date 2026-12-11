#!/usr/bin/env bash
# Portable f2py build script for FACIT.
# Builds BOTH:
#   - facitpy_mi*.so (PRIMARY: multi-ion facit_mi.f90 from develop branch)
#   - facitpy*.so    (legacy single-ion facit.f90 for optional comparison)
#
# Works with gfortran or ifx on Linux & macOS, auto-detecting FlexiBLAS/MKL/LAPACK
# and NumPy 2 (meson backend) vs NumPy 1 (distutils backend).
set -euo pipefail

cd "$(dirname "$0")"
PYTHON_BIN="${PYTHON:-python3}"

# Detect linear algebra linker flags
BLAS_FLAGS="${FACIT_BLAS_FLAGS:-}"
if [ -z "$BLAS_FLAGS" ]; then
    if [ -n "${MKLROOT:-}" ] && command -v ifx >/dev/null 2>&1; then
        BLAS_FLAGS="-L${MKLROOT}/lib -lmkl_rt"
    elif command -v gfortran >/dev/null 2>&1; then
        if echo "program t; end" | gfortran -x f95 - -lflexiblas -o /tmp/.facit_blas_$$ 2>/dev/null; then
            BLAS_FLAGS="-lflexiblas"
        else
            BLAS_FLAGS="-llapack -lblas"
        fi
        rm -f /tmp/.facit_blas_$$
    else
        BLAS_FLAGS="-llapack -lblas"
    fi
fi

# Detect NumPy major version (NumPy >= 2 uses meson backend; NumPy 1.x uses distutils)
NP_MAJOR="$("$PYTHON_BIN" -c 'import numpy; print(int(numpy.__version__.split(".")[0]))')"

_build_ext() {
    local mod_name="$1"
    local src_file="$2"
    echo "[build_facitpy.sh] Compiling ${mod_name} (${src_file}) with ${PYTHON_BIN} (NumPy ${NP_MAJOR}.x, ${BLAS_FLAGS})..."
    if [ "$NP_MAJOR" -ge 2 ]; then
        if [ -n "${FC:-}" ] && [[ "${FC}" == *ifx* ]]; then
            # shellcheck disable=SC2086
            FFLAGS="-O2 -fPIC" "$PYTHON_BIN" -m numpy.f2py --backend meson \
                -c constants.f90 "$src_file" -m "$mod_name" $BLAS_FLAGS
        else
            # shellcheck disable=SC2086
            FFLAGS="-O2 -fPIC -ffree-line-length-none" "$PYTHON_BIN" -m numpy.f2py --backend meson \
                -c constants.f90 "$src_file" -m "$mod_name" $BLAS_FLAGS
        fi
    else
        # shellcheck disable=SC2086
        SETUPTOOLS_USE_DISTUTILS=stdlib "$PYTHON_BIN" -m numpy.f2py \
            -c constants.f90 "$src_file" \
            -m "$mod_name" \
            --fcompiler=gnu95 \
            --f90flags="-O2 -fPIC -ffree-line-length-none" \
            $BLAS_FLAGS
    fi
}

_build_ext "facitpy_mi" "facit_mi.f90"
_build_ext "facitpy" "facit.f90"

echo "[build_facitpy.sh] Built extensions:"
ls -1 facitpy*.so 2>/dev/null || true

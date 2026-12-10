#!/usr/bin/env bash
set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

export PYTHONDONTWRITEBYTECODE=1
PYTHON_BIN="${PYTHON_BIN:-python3}"

if [[ -z "${CC:-}" ]]; then
  if command -v clang >/dev/null 2>&1; then
    CC="clang"
  elif command -v gcc >/dev/null 2>&1; then
    CC="gcc"
  else
    CC="cc"
  fi
fi

CFLAGS="-O3 -Wall -Wextra -Werror -std=c11 -D_POSIX_C_SOURCE=200809L"
BUILD_TMP="$(mktemp -d)"
cleanup_tmp() {
  rm -rf "$BUILD_TMP"
}
trap cleanup_tmp EXIT

cat > "$BUILD_TMP/probe_mpfr.c" <<'EOF'
#include <gmp.h>
#include <mpfr.h>
int main(void) {
    mpfr_t x;
    mpfr_init2(x, 192);
    mpfr_set_si(x, 1, MPFR_RNDU);
    mpfr_clear(x);
    return 0;
}
EOF

MPFR_INC_FLAG=()
MPFR_LIB_FLAG=()
mpfr_found=0

try_mpfr_flags() {
  local inc="$1"
  local lib="$2"
  local inc_args=()
  local lib_args=()
  if [[ -n "$inc" ]]; then inc_args=(-I"$inc"); fi
  if [[ -n "$lib" ]]; then lib_args=(-L"$lib"); fi
  if "$CC" $CFLAGS ${inc_args[@]+"${inc_args[@]}"} "$BUILD_TMP/probe_mpfr.c" \
       ${lib_args[@]+"${lib_args[@]}"} -lmpfr -lgmp -lm -o "$BUILD_TMP/probe_mpfr" >/dev/null 2>&1; then
    if "$BUILD_TMP/probe_mpfr" >/dev/null 2>&1; then
      MPFR_INC_FLAG=(${inc_args[@]+"${inc_args[@]}"})
      MPFR_LIB_FLAG=(${lib_args[@]+"${lib_args[@]}"})
      mpfr_found=1
      return 0
    fi
  fi
  return 1
}

if [[ -n "${INC_DIR:-}" || -n "${LIB_DIR:-}" ]]; then
  try_mpfr_flags "${INC_DIR:-}" "${LIB_DIR:-}" || true
else
  try_mpfr_flags "" "" || \
  try_mpfr_flags "/opt/homebrew/include" "/opt/homebrew/lib" || \
  try_mpfr_flags "/usr/local/include" "/usr/local/lib" || true
  if [[ "$mpfr_found" -eq 0 ]] && command -v brew >/dev/null 2>&1; then
    BREW_PREFIX="$(brew --prefix)"
    try_mpfr_flags "$BREW_PREFIX/include" "$BREW_PREFIX/lib" || true
  fi
fi

if [[ "$mpfr_found" -eq 0 ]]; then
  echo "FATAL: Could not compile/link GMP + MPFR with CC='$CC'." >&2
  echo "  Linux (Debian/Ubuntu): sudo apt-get install build-essential libmpfr-dev libgmp-dev" >&2
  echo "  Linux (Fedora/RHEL):   sudo dnf install gcc mpfr-devel gmp-devel" >&2
  echo "  macOS (Homebrew):      brew install gmp mpfr" >&2
  echo "  Custom prefix:         INC_DIR=/path/to/include LIB_DIR=/path/to/lib bash ./replay_all.sh" >&2
  exit 2
fi

if [[ -z "${LAKE_BIN:-}" ]]; then
  if command -v lake >/dev/null 2>&1; then
    LAKE_BIN="$(command -v lake)"
  elif [[ -x "$HOME/.elan/bin/lake" ]]; then
    LAKE_BIN="$HOME/.elan/bin/lake"
  else
    echo "FATAL: Lean 4 'lake' binary not found in PATH or \$HOME/.elan/bin/lake" >&2
    exit 2
  fi
fi

verify_manifest() {
  local phase="$1"
  if [[ ! -f "$ROOT_DIR/MANIFEST.sha256" ]]; then
    echo "FATAL: MANIFEST.sha256 missing in $ROOT_DIR!" >&2
    exit 2
  fi
  echo "  [MANIFEST $phase] Verifying SHA-256 lockfile..."
  if command -v sha256sum >/dev/null 2>&1; then
    sha256sum -c "$ROOT_DIR/MANIFEST.sha256" >/dev/null
  elif command -v shasum >/dev/null 2>&1; then
    shasum -a 256 -c "$ROOT_DIR/MANIFEST.sha256" >/dev/null
  else
    echo "FATAL: Neither sha256sum nor shasum found in PATH!" >&2
    exit 2
  fi
  local cnt
  cnt="$(wc -l < "$ROOT_DIR/MANIFEST.sha256" | tr -d ' ')"
  echo "  [MANIFEST $phase] ${cnt}/${cnt} OK."
}

echo "================================================================================"
echo "  3D SHARP-BOUNDARY (MRxMHD) STELLARATOR CAP — FULL 3-TRACK REPLAY KIT (v1.1)"
echo "  Track 1: Pure Exact-Q & 256-bit Dyadic-Rational Python (zero floats, 31 gates)"
echo "  Track 2: 192-bit Outward-Rounded MPFR (C11, -Wall -Wextra -Werror, 31 gates)"
echo "  Track 3: Standalone Zero-Mathlib Lean 4 (Algebraic Core + Banach Assembly)"
echo "================================================================================"
verify_manifest "PRE-REPLAY"

echo ""
echo "[TRACK 1A] Small-Amplitude Exact-Q Python Certifiers (pure fractions.Fraction, zero floats)"
"$PYTHON_BIN" -B exact_rational/probe_coercivity_3d_stellarator.py
"$PYTHON_BIN" -B exact_rational/cert_3d_stellarator_stage1.py
"$PYTHON_BIN" -B exact_rational/cert_3d_stellarator_logradial.py
"$PYTHON_BIN" -B exact_rational/cert_3d_stellarator_piola32.py

echo ""
echo "[TRACK 1B] Full-Amplitude 256-Bit Float-Free Dyadic Python Cross-Certifier (Theorems 1a, 1b, 2 + 31 Lean Q-Gates)"
"$PYTHON_BIN" -B exact_rational/cert_3d_stellarator_full_dyadic.py --selftest
"$PYTHON_BIN" -B exact_rational/cert_3d_stellarator_full_dyadic.py

echo ""
echo "[TRACK 2] 192-bit Outward-Rounded MPFR (C11, -Wall -Wextra -Werror, no -ffast-math)"
echo "  C compiler: $("$CC" --version | head -n 1)"
echo "  Compiling & running Chebyshev-Wiener and Sparse Fourier-Chebyshev unit tests..."
"$CC" $CFLAGS ${MPFR_INC_FLAG[@]+"${MPFR_INC_FLAG[@]}"} mpfr/test_cheb_iv.c ${MPFR_LIB_FLAG[@]+"${MPFR_LIB_FLAG[@]}"} -lmpfr -lgmp -lm -o "$BUILD_TMP/test_cheb_iv"
"$BUILD_TMP/test_cheb_iv"
"$CC" $CFLAGS ${MPFR_INC_FLAG[@]+"${MPFR_INC_FLAG[@]}"} mpfr/test_sf_iv.c ${MPFR_LIB_FLAG[@]+"${MPFR_LIB_FLAG[@]}"} -lmpfr -lgmp -lm -o "$BUILD_TMP/test_sf_iv"
"$BUILD_TMP/test_sf_iv"

echo "  Compiling & running global Bessel/Wronskian coercivity certifier (incl. W7-X R0=5)..."
"$CC" $CFLAGS ${MPFR_INC_FLAG[@]+"${MPFR_INC_FLAG[@]}"} mpfr/cert_3d_stellarator_mpfr.c ${MPFR_LIB_FLAG[@]+"${MPFR_LIB_FLAG[@]}"} -lmpfr -lgmp -lm -o "$BUILD_TMP/cert_3d_stellarator_mpfr"
"$BUILD_TMP/cert_3d_stellarator_mpfr"

echo "  Compiling & running 3D Newton-Kantorovich certifier (Theorems 1a, 1b, 2 + 31 Lean mpq gates)..."
"$CC" $CFLAGS ${MPFR_INC_FLAG[@]+"${MPFR_INC_FLAG[@]}"} mpfr/cert_3d_stellarator_nk_mpfr.c ${MPFR_LIB_FLAG[@]+"${MPFR_LIB_FLAG[@]}"} -lmpfr -lgmp -lm -o "$BUILD_TMP/cert_3d_stellarator_nk_mpfr"
"$BUILD_TMP/cert_3d_stellarator_nk_mpfr"

echo ""
echo "[TRACK 3] Standalone Zero-Mathlib, Zero-sorry Lean 4 Algebraic Core & Banach Assembly"
(
  cd "$ROOT_DIR/lean4"
  "$LAKE_BIN" clean
  LEAN_OUT="$("$LAKE_BIN" build 2>&1)"
  echo "$LEAN_OUT"
  if echo "$LEAN_OUT" | grep -E "sorryAx|ofReduceBool|Lean\.trustCompiler" >/dev/null; then
    echo "FATAL: Disallowed axiom detected in Lean 4 build!" >&2
    exit 2
  fi
  AX_CNT="$(echo "$LEAN_OUT" | grep -c "depends on axioms:" || true)"
  if [[ "$AX_CNT" -lt 30 ]]; then
    echo "FATAL: Expected at least 30 '#print axioms' theorem checks in Lean 4 build, got $AX_CNT!" >&2
    exit 2
  fi
  "$PYTHON_BIN" -B - <<'PY'
import pathlib, re, sys
root = pathlib.Path(".")
lean_files = sorted(list(root.glob("StellaratorProof/*.lean")) + [root / "StellaratorProof.lean"])
if len(lean_files) < 9:
    sys.stderr.write(f"FATAL: expected >= 9 Lean 4 files, found {len(lean_files)}\n")
    sys.exit(2)
for p in lean_files:
    src = p.read_text(encoding="utf-8")
    src = re.sub(r"/-.*?-/", "", src, flags=re.S)
    src = re.sub(r"--[^\n]*", "", src)
    for bad in ("sorry", "admit", "native_decide", "unsafe", "implemented_by", "extern", "initialize"):
        if re.search(rf"\b{bad}\b", src):
            sys.stderr.write(f"FATAL: disallowed token '{bad}' in {p}\n")
            sys.exit(2)
    if re.search(r"^\s*axiom\b", src, flags=re.M):
        sys.stderr.write(f"FATAL: custom 'axiom' declaration in {p}\n")
        sys.exit(2)
    if re.search(r"\bpartial\s+def\b", src):
        sys.stderr.write(f"FATAL: disallowed 'partial def' in {p}\n")
        sys.exit(2)
print(f"  Lean 4 source scan ({len(lean_files)} files, comment-stripped): 0 sorry/admit/native_decide/axiom/unsafe/extern/implemented_by/initialize/partial def.")
PY
)

echo ""
echo "[HYGIENE] Checking for accidental __pycache__ directories or leftover binaries..."
if find "$ROOT_DIR" -name "__pycache__" | grep -q .; then
  echo "FATAL: __pycache__ detected!" >&2
  exit 2
fi
verify_manifest "POST-REPLAY"

echo ""
echo "================================================================================"
echo "  ALL 3 TRACKS REPLAYED AND VERIFIED CLEANLY (EXIT 0)!"
echo "================================================================================"

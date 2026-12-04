#!/usr/bin/env bash
#
# Run terco's checks: the whole-molecule validation suite (test/validation/),
# which `ctest --test-dir build` does not run. That one runs the unit tests
# (test/unit/); test/CMakeLists.txt says which suite a test belongs to.
#
# Usage: test/validation.sh [-B BUILD_DIR] [CTEST ARGS...]
#
#   -B BUILD_DIR  the configured and built tree (default: build)
#   CTEST ARGS    passed to ctest as they are, e.g. -j 4, -R rccsd, -LE LONG
#
# The checks labelled LONG are registered DISABLED unless the tree was
# configured with -DTERCO_LONG_TESTS=ON; with it, add -LE LONG to leave them
# out (CI does that on every pull request and runs them nightly). On a GPU
# build, -j N runs N checks at once on GPU 0 (CUDA_VISIBLE_DEVICES=0): don't.
#
set -euo pipefail

build=build
if [[ $# -gt 0 && ( $1 == -h || $1 == --help ) ]]; then
  sed -n '3,15p' "$0" | sed 's/^# \{0,1\}//'
  exit 0
fi
if [[ $# -gt 1 && $1 == -B ]]; then
  build=$2
  shift 2
fi

dir=$build/test/validation
if [[ ! -f $dir/CTestTestfile.cmake ]]; then
  echo "validation.sh: no checks under $dir (configure and build with TERCO_ENABLE_TESTING=ON first)" >&2
  exit 2
fi
exec ctest --test-dir "$dir" --output-on-failure --no-tests=error "$@"

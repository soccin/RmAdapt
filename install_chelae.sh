#!/bin/bash
#
# Build chelae with cargo and install it in the shared software directory.
# No conda. Installs to <INSTALL_ROOT>/chelae/<VERSION>/bin/chelae.
#
# Usage: ./install_chelae.sh
#
# To add a version, edit VERSION below, run this script, rerun the rmAdapt
# tests and update <INSTALL_ROOT>/chelae/README.md.

set -euo pipefail

VERSION=0.3.0
INSTALL_ROOT=/usersoftware/core001/common/RHEL_8
RUST_MODULE=rust/1.95.0
RUST_BIN=/admin/software/rust/rust.1.95.0/bin
BUILD_DIR=/localscratch/soccin/rmAdapt/cargo

PREFIX=$INSTALL_ROOT/chelae/$VERSION

die() {
    echo "ERROR: $*" >&2
    exit 1
}

# These checks come before anything is created.
[[ $# -eq 0 ]] || die "this script takes no arguments; edit VERSION in $0"
[[ -d $INSTALL_ROOT ]] || die "install root does not exist: $INSTALL_ROOT"
if [[ -e $PREFIX || -L $PREFIX ]]; then
    die "already exists, nothing changed: $PREFIX"
fi

# Use the module when lmod is available, otherwise the toolchain directory.
if ! type module > /dev/null 2>&1 || ! module load "$RUST_MODULE"; then
    [[ -x $RUST_BIN/cargo ]] || die "no module $RUST_MODULE and no $RUST_BIN/cargo"
    export PATH=$RUST_BIN:$PATH
fi
command -v cargo > /dev/null || die "cargo not found after loading $RUST_MODULE"

# rustc and the linker write temporary files to TMPDIR, so set it as well.
export CARGO_HOME=$BUILD_DIR/home
export CARGO_TARGET_DIR=$BUILD_DIR/target
export TMPDIR=$BUILD_DIR/tmp
mkdir -p "$CARGO_HOME" "$CARGO_TARGET_DIR" "$TMPDIR"

echo "Host:   $(hostname -s)"
echo "Date:   $(date +%F)"
echo "cargo:  $(command -v cargo) ($(cargo --version))"
echo "Prefix: $PREFIX"

cargo install chelae --version "$VERSION" --locked --root "$PREFIX"

FOUND=$("$PREFIX/bin/chelae" --version)
if [[ $FOUND != "chelae $VERSION" ]]; then
    die "expected 'chelae $VERSION' but $PREFIX/bin/chelae reports '$FOUND'"
fi

echo "Installed: $PREFIX/bin/chelae ($FOUND)"

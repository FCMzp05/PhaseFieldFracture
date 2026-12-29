#!/usr/bin/env bash
set -euo pipefail
here=$(cd -- "$(dirname -- "$0")" && pwd -P)
system=$(uname -s)
arch=$(uname -m)

if [[ $system == Darwin ]]; then
    : "${PFF_HOME:=$HOME/Library/Application Support/PhaseFieldFracture}"
    installer=Install-macOS.command
else
    : "${PFF_HOME:=${XDG_DATA_HOME:-$HOME/.local/share}/PhaseFieldFracture}"
    installer=install-linux.sh
fi
export PFF_HOME
envdir="$PFF_HOME/gui-312"
python="$envdir/bin/python"
stage=
finish() {
    local status=$?
    if [[ -n $stage ]]; then rm -rf -- "$stage"; fi
    if (( status != 0 )); then
        printf 'Review the error above and retry %s. Manual setup is in README.md.\n' "$installer" >&2
        if [[ $system == Darwin && -t 0 ]]; then read -r -p 'Press Return to close.' || true; fi
    fi
    exit "$status"
}
trap finish EXIT

# Pinned GitHub release digests from astral-sh/uv. Only needed without Python 3.12.
uv_bootstrap() {
    local target digest archive actual
    case "$system-$arch" in
        Darwin-arm64) target=aarch64-apple-darwin; digest=9f29a3f22aff771cb5695eb5e3f77e359177e6d09ea0278b0aa3928ec6b63fb1 ;;
        Darwin-x86_64) target=x86_64-apple-darwin; digest=07fdb9ee2c47f75a690aa112499a47795d16f4d4c6003e1fb039d129a7f75f45 ;;
        Linux-x86_64) target=x86_64-unknown-linux-gnu; digest=5ef099434875a9c9178db4c6d058b829f9b0619aaf9258ee38dec848acc216b9 ;;
        *) echo "No automatic Python setup for $system $arch. Use the manual desktop setup." >&2; exit 1 ;;
    esac
    stage=$(mktemp -d "$PFF_HOME/uv.XXXXXXXX")
    archive="$stage/uv.tar.gz"
    echo "Downloading uv 0.14.0 for $target…"
    curl --proto '=https' --proto-redir '=https' -fLSs --retry 2 --connect-timeout 20 \
        "https://github.com/astral-sh/uv/releases/download/0.14.0/uv-$target.tar.gz" -o "$archive"
    if command -v sha256sum >/dev/null; then
        actual=$(sha256sum < "$archive")
    else
        actual=$(shasum -a 256 < "$archive")
    fi
    [[ ${actual%% *} == "$digest" ]] || { echo 'uv checksum mismatch. Download discarded.' >&2; exit 1; }
    tar -xzf "$archive" -C "$stage" "uv-$target/uv"
    uv="$stage/uv-$target/uv"
}

prepare_python() {
    local candidate uv
    mkdir -p -- "$PFF_HOME"
    for candidate in python3.12 /opt/homebrew/bin/python3.12 /usr/local/bin/python3.12 \
                     /Library/Frameworks/Python.framework/Versions/3.12/bin/python3.12 python3; do
        if [[ $system == Darwin && $(command -v "$candidate" || true) == /usr/bin/python3 ]]; then
            continue
        fi
        if command -v "$candidate" >/dev/null && "$candidate" -I -c \
                'import sys, venv, ensurepip; sys.exit(sys.version_info[:2] != (3, 12) or sys.maxsize <= 2**32)' 2>/dev/null; then
            "$candidate" -I -m venv "$envdir"
            return
        fi
    done
    uv=$(command -v uv || true)
    if [[ -z $uv && -x $HOME/.local/bin/uv ]]; then uv="$HOME/.local/bin/uv"; fi
    if [[ -z $uv ]]; then uv_bootstrap; fi
    UV_PYTHON_INSTALL_DIR="$PFF_HOME/python" UV_CACHE_DIR="$PFF_HOME/uv-cache" \
        UV_PYTHON_INSTALL_BIN=0 "$uv" --no-config venv --no-project --managed-python --python 3.12 \
        --seed --allow-existing "$envdir"
}

[[ $PFF_HOME == /* ]] || { echo 'PFF_HOME must be an absolute path.' >&2; exit 1; }
if [[ $1 == install ]]; then
    echo '[1/3] Checking Python 3.12…'
    if [[ $system == Linux ]] && { [[ $arch != x86_64 ]] || ! getconf GNU_LIBC_VERSION >/dev/null 2>&1; }; then
        echo 'The Linux installer targets x86-64 with glibc. Use a compatible desktop Python environment.' >&2
        exit 1
    fi
    if ! "$python" -I -c 'import sys, pip; sys.exit(sys.version_info[:2] != (3,12))' 2>/dev/null; then
        prepare_python
    fi
fi
[[ -x $python ]] || { echo "Run $installer first." >&2; exit 1; }
"$python" -I -X utf8 "$here/desktop.py" "$1"

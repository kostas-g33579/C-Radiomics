#!/usr/bin/env bash
# Data of the IBSI 2 validation phase (docs/PLAN.md, M9), about 350 MB, into data/.
# Nothing downloaded here is committed. No arguments.
#
# Images and masks: theibsi/data_sets, ibsi_validation, CC BY 3.0; cite them as
# data/ibsi_validation/README.md says.
# Team results: theibsi/ibsi_2_data_analysis, at the commit the IBSI 2 paper names.
# That repository has no licence: use the values, do not redistribute them.
set -euo pipefail

root=$(cd "$(dirname "$0")/.." && pwd)/data

# fetch <repository> <commit> <target folder> <path to check out>...
fetch() {
    local repository=$1 commit=$2 target=$3
    shift 3
    if [ -f "$target/.commit" ] && [ "$(cat "$target/.commit")" = "$commit" ]; then
        echo "already there: $target"
        return
    fi
    local work
    work=$(mktemp -d)
    git -C "$work" init -q
    git -C "$work" remote add origin "https://github.com/$repository.git"
    git -C "$work" sparse-checkout set "$@"
    git -C "$work" fetch -q --depth 1 --filter=blob:none origin "$commit"
    git -C "$work" -c core.autocrlf=false checkout -q FETCH_HEAD
    mkdir -p "$target"
    local path
    for path in "$@"; do
        rm -rf "${target:?}/$(basename "$path")"
        cp -r "$work/$path" "$target/"
    done
    echo "$commit" > "$target/.commit"
    rm -rf "$work"
    echo "fetched: $target"
}

fetch theibsi/data_sets 6da96021bc91faf4c0cb7fd7fa56a4225d2064a8 "$root/ibsi_validation" ibsi_validation/nifti
cp_readme=https://raw.githubusercontent.com/theibsi/data_sets/6da96021bc91faf4c0cb7fd7fa56a4225d2064a8/ibsi_validation/README.md
curl -fsSL "$cp_readme" -o "$root/ibsi_validation/README.md"
fetch theibsi/ibsi_2_data_analysis fde70ca61819799f673c07dca776deea065d2a7d \
    "$root/ibsi_2_data_analysis" results/phase_2 results/phase_3

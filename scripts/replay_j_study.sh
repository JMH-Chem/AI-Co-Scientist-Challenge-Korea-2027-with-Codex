#!/usr/bin/env bash
# Reconstruct the registered J prediction in a NEW external directory.
# Neither a scoring interpreter nor a reference folder is an argument.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
archives=$(realpath -e -- "${2:?directory with the registered archives}")
case "$1" in
    public) [[ $# == 3 ]] || exit 2 ;;
    check|check-variants|check-bands|check-tilt|check-inclined|check-excess|check-routed|check-branches|check-fine|check-contact|check-symprec|check-ensemble|check-replace) [[ $# == 2 ]] || exit 2 ;;
    build|all|variants|variants-compact|wyckoff|wyckoff-compact|bands|bands-compact|tilt|tilt-compact|inclined|inclined-compact|excess|excess-compact|routed|routed-compact|branches|branches-compact|fine|fine-compact|contact|contact-compact|symprec|symprec-compact|ensemble|ensemble-compact|replace|replace-compact) [[ $# == 5 ]] || { echo "Expected archive directory, input directory, new path, worker count" >&2; exit 2; } ;;
    *) exit 2 ;;
esac
check() {
    [[ $(sha256sum <"$1" | cut -c1-64) == "$2" ]] || {
        echo "Unexpected SHA-256 for $1" >&2; exit 2
    }
}
mode=$1
final=${mode%-compact}
follow=()
case "$final" in
    public) follow=(tilt symprec); final=bands ;;
    replace|check-replace) follow=(replace); final=bands ;;
    ensemble|check-ensemble) follow=(replace tilt ensemble); final=bands ;;
    symprec|check-symprec) follow=(symprec); final=bands ;;
    contact|check-contact) follow=(contact); final=bands ;;
    fine|check-fine) follow=(fine); final=bands ;;
    branches|check-branches) follow=(replace tilt ensemble fine branches); final=bands ;;
    routed|check-routed) follow=(replace tilt ensemble fine branches symprec routed); final=bands ;;
    excess|check-excess) follow=(excess); final=bands ;;
    inclined|check-inclined) follow=(inclined); final=bands ;;
    tilt|check-tilt) follow=(tilt); final=bands ;;
esac
if [[ "$mode" == public ]]; then
    dest=$(realpath -ms -- "$3")
    [[ ! -e "$dest" && ! -L "$dest" ]] || exit 2
elif [[ "$mode" != check* ]]; then
    inputs=$(realpath -e -- "$3")
    dest=$(realpath -ms -- "$4")
    workers=$5
    [[ "$workers" =~ ^[1-9][0-9]*$ && ! -e "$dest" && ! -L "$dest" ]] || exit 2
    check "$inputs/samples.json" b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7
    check "$inputs/profiles.npz" 087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09
fi
(cd "$archives" && sha256sum --check --strict "$repo/docs/j-reindex-archives.sha256")
# Compact mode releases only SQLite copies created inside this fresh workspace.
# Diffraction segments remain available to all subsequent steps.
compact=false
[[ "$mode" != *-compact && "$mode" != public ]] || compact=true
release_copy() {
    if [[ "$compact" != true ]]; then return; fi
    local folder=$1
    case "$folder" in base|proof/ndb|proof/hdb) ;; *) exit 2 ;; esac
    local path="$dest/$folder/expanded.db"
    [[ -f "$path" && "$(realpath -e -- "$path")" == "$path" && "$(stat -c %h "$path")" == 1 ]] || exit 2
    [[ "$(grep -c '  expanded[.]db$' "$dest/$folder/union.sha256")" == 1 ]] || exit 2
    (cd "$dest/$folder"; grep '  expanded[.]db$' union.sha256 | sha256sum --quiet --check -)
    echo "Releasing verified temporary SQLite copy in $folder"
    unlink -- "$path"
}
if [[ "$final" =~ ^(check-variants|check-bands|variants|wyckoff|bands)$ ]]; then
    check "$archives/pxrd-variants-templates.tar.zst" d8cf0c89fc0072f0830e8e68f2f3728a0e1b960b03a768105c46ee93b6e1d38e
    echo "pxrd-variants-templates.tar.zst: OK"
fi
if [[ "$final" =~ ^(check-bands|wyckoff|bands)$ ]]; then
    check "$archives/pxrd-wyckoff-templates.tar.zst" e3a79f3fb4dd39217236bd7c5e216e65641e35aa9bfc1a530d89dff15cec5224
    echo "pxrd-wyckoff-templates.tar.zst: OK"
fi
if [[ " ${follow[*]} " == *" excess "* || " ${follow[*]} " == *" inclined "* || " ${follow[*]} " == *" tilt "* ]]; then
    check "$archives/pxrd-monoclinic-templates.tar.zst" 46335dd590274a30a4394645670f86ef022db1acc2faeb8e40cd1c1f3bf0c2dd
    echo "pxrd-monoclinic-templates.tar.zst: OK"
fi
if [[ " ${follow[*]} " == *" symprec "* ]]; then
    check "$archives/pxrd-symprec-templates.tar.zst" 43c789b4d8026af52d6a2f81b29e784caad9367827432fba41d25fb6914f0741
    echo "pxrd-symprec-templates.tar.zst: OK"
fi
if [[ " ${follow[*]} " == *" contact "* ]]; then
    check "$archives/pxrd-contact-templates.tar.zst" be2d543fda4a146a8543e1937739b3e12221747fb30e8976d09c053a75fdd9f8
    echo "pxrd-contact-templates.tar.zst: OK"
fi
if [[ " ${follow[*]} " == *" inclined "* ]]; then
    check "$archives/pxrd-inclined-templates.tar.zst" 7a7327f6da50ef40e47dd2f52124de88edfaeba3735c476bf9d203ffad0e70f4
    echo "pxrd-inclined-templates.tar.zst: OK"
fi
if [[ "$mode" == check* ]]; then exit 0; fi
export PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1 PXRD_MAP_PARTS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -- "$dest"
cd "$dest"
dest=$PWD
export XDG_CACHE_HOME="$dest/cache" MPLCONFIGDIR="$dest/cache"
mkdir base additions proof inputs cache guard
# Limit the observation view to the two registered files.
if [[ "$mode" != public ]]; then
    cp -- "$inputs"/{samples.json,profiles.npz} inputs/
fi
cp -- "$repo/scripts/replay_observer.py" guard/sitecustomize.py
tar --zstd -xkf "$archives/pxrd-db-3983209.tar.zst" -C base
tar --zstd -xkf "$archives/pxrd-db-extensions.tar.zst" -C additions
tar --zstd -xkf "$archives/pxrd-db-j.tar.zst" -C additions
tar --zstd -xkf "$archives/pxrd-reindex-templates.tar.zst" -C proof
(cd proof && sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256")
(cd additions && sha256sum --check --quiet j-additions.sha256)
bash "$repo/scripts/replay_bank.sh" base additions "$dest/proof/ndb" n share
check proof/ndb/union.sha256 b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4
release_copy base
(
    cd additions
    root="$dest/proof"
    python -m pxrd.expand.append "$root/hdb" oqmd21 jarvis25 cod_exp --base "$root/ndb" --share-lines
    python -m pxrd.expand.integrity "$root/hdb" --base "$root/ndb"
    check "$root/hdb/union.sha256" 91a8263ccee7c78b1fd6ee21ac8c99ed079bb5cf5495d32453088e4eaf2f0609
    release_copy proof/ndb
    python -m pxrd.expand.append "$root/bank" nomad_stages nomad_xml nomad_second --base "$root/hdb" --share-lines
    python -m pxrd.expand.integrity "$root/bank" --base "$root/hdb"
)
check proof/bank/union.sha256 4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb
release_copy proof/hdb
if [[ "$1" == build ]]; then exit 0; fi
if [[ "$mode" == public ]]; then
    # Public files for future observations. Do not require development inputs.
    # Link exactly the five original dictionaries into the verified source tree.
    while read -r hash file; do
        [[ "$hash" =~ ^[a-f0-9]{64}$ && "$file" =~ ^precision/[[:alnum:].-]+$ ]] || exit 2
        ln -- "proof/$file" "additions/$file"
    done <"$repo/docs/reindex-inputs.sha256"
    for pair in variants:variants wyckoff:wyckoff monoclinic:mono symprec:symprec; do
        tar --zstd -xkf "$archives/pxrd-${pair%:*}-templates.tar.zst" -C additions "precision/${pair#*:}.json"
    done
    (cd additions && sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256")
    echo "Ready for predict_j.sh" "$dest/proof/bank" "$dest/additions"
    exit 0
fi
export PXRD_AUDIT_SCOPE="$dest"
export PXRD_AUDIT_ALLOW="$dest/base:$dest/additions:$dest/inputs:$dest/proof:$dest/cache:$dest/guard"
export PYTHONPATH="$dest/guard:${PYTHONPATH:?expected absolute directories for native modules and checkout}"
cd proof/bank
stage() {
    local log="$dest/$1.log"
    shift
    bash "$@" 2>&1 | tee "$log"
    grep -q PXRD_AUDIT_ACTIVE "$log"
    if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' "$log"; then exit 2; fi
}
stage window "$repo/scripts/replay_window.sh" "$dest/additions" "$dest/inputs" j "$dest/proof/precision/donor-mask.bin" "$workers"
stage reconsider "$repo/scripts/replay_reconsider.sh" j 2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb "$workers"
stage reindex "$repo/scripts/replay_reindex.sh" j 2b0f06a98b0bca1d4ef8ecad96bde7b9ae69cf4f1e25d69f82e810fb23442a80 "$workers"
sha256sum --quiet --check reconsider-j/replay.sha256 reindex-j/replay.sha256
check runs/jreindex.sha256 a3c374c48baf4214f71d746aaf42191d1574871af94f1e234e6edc1d4903a1ef
check jreindex.zip 3387e388546b33eb9d51a4c12096a38c1f6bc298589e10068e1609155b0858c3
sha256sum runs/jreindex.sha256 jreindex.zip
if [[ "$final" =~ ^(variants|wyckoff|bands)$ ]]; then
    tar --zstd -xkf "$archives/pxrd-variants-templates.tar.zst" -C "$dest/proof" precision/variants.json
    stage variants "$repo/scripts/replay_variants.sh" j "$workers"
    sha256sum --quiet --check variants-j/replay.sha256
fi
if [[ "$final" == wyckoff || "$final" == bands ]]; then
    tar --zstd -xkf "$archives/pxrd-wyckoff-templates.tar.zst" -C "$dest/proof" precision/wyckoff.json
    stage "$final" "$repo/scripts/replay_motifs.sh" j "$final" "$workers"
    sha256sum --quiet --check "$final-j/replay.sha256"
fi
if [[ " ${follow[*]} " == *" excess "* || " ${follow[*]} " == *" inclined "* || " ${follow[*]} " == *" tilt "* ]]; then
    tar --zstd -xkf "$archives/pxrd-monoclinic-templates.tar.zst" -C "$dest/proof" precision/mono.json
fi
if [[ " ${follow[*]} " == *" symprec "* ]]; then
    tar --zstd -xkf "$archives/pxrd-symprec-templates.tar.zst" -C "$dest/proof" precision/symprec.json
fi
if [[ " ${follow[*]} " == *" contact "* ]]; then
    tar --zstd -xkf "$archives/pxrd-contact-templates.tar.zst" -C "$dest/proof" precision/contacts.json
fi
if [[ " ${follow[*]} " == *" inclined "* ]]; then
    tar --zstd -xkf "$archives/pxrd-inclined-templates.tar.zst" -C "$dest/proof" precision/inclined.json
fi
for arm in "${follow[@]}"; do
    stage "$arm" "$repo/scripts/replay_motifs.sh" j "$arm" "$workers"
    sha256sum --quiet --check "$arm-j/replay.sha256"
done

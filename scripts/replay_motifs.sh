#!/usr/bin/env bash
# Replay an approved single-library or multi-library search after VARIANTS or BANDS.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
bank=${1:?n or j}
arm=${2:?registered search}
workers=${3:-1}
[[ $# -le 3 && "$workers" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$bank" in
    n)
        database=b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4
        prior=8122b5d13f0945c9d242b342159f0f0d7bf4bf0c99059eb6c5d2e0f978dfbd9f
        # Three generator paths upstream of VARIANTS are different in the standalone replay.
        source=2e6ead1cc4ba88688ef0079132ee3fbce1578f22c32329373e2dc72dd4ddef5a
        original=36b0f84ffeb0cfc1051b3c1dfc5323b2c5075079b1bba7a3ab53373de6e92bd3 ;;
    j)
        database=4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb
        prior=3595c02c2928c30545bc8c8c747770179b4d321579d8821c0d4ef65029eed685
        source=4de7e492b99652d2177418b2c33ad767572d24c91f751e1393520666f193c8c6
        original="$source" ;;
    *) exit 2 ;;
esac
upstream=variants
case "$arm" in
    tilt|replace|ensemble|inclined|excess|routed|branches|fine|contact|symprec) upstream=bands ;;
esac
if [[ "$upstream" == bands ]]; then
    if [[ "$bank" == j ]]; then
        prior=235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd
        source=1a119c70a2cdb668e701e6efaab5cdd9651753acbf821fbd1e8017fbb321656a
        original="$source"
    else
        prior=f83b391358caa76b528d216e3d883583f19e0a09ca40bfae7f09c39275b515f7
        source=2190d969df3f16afe30038429e06392104f8738c8833c32795e05eae3313cec3
        original=8f4c4148e98aa58a59474fdb6b02f7480f17090a5db303ad6ea85987e0ceb711
    fi
fi
tag="$bank$arm"
registered() {
replayed=
case "$1" in
    jwyckoff)
        freeze=0baba32f560d93181779640f4aed0da4fae31ed0ba35ffab8645a626977a0fcd
        result=6e6d3d7965b13988df2556a8e3cd73d712a8651f43fea8ecadb3b313d27a00d2
        zip=72abe11988f86d735ae3ff8091b4d3934f6b68390db69a109b700fb0af19829c ;;
    jbands)
        freeze=1a119c70a2cdb668e701e6efaab5cdd9651753acbf821fbd1e8017fbb321656a
        result=235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd
        zip=56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859 ;;
    nwyckoff)
        replayed=e2d14403758b71b1c8a297706df5964717a2d5c41385645f8d66c9a070371b27
        freeze=a345f48ad123e13f3f2e3490b5d5223b9c52d14206eaa56c98aeda37c2e76364
        result=93d2322395f231c2b10f2614acba3b6c4394031b40a5bcf88f1b2e2a052a79ed
        zip=fe6a1e2c295e757a6ce512f20aecc182fb67f61736dfedde1ad5047b9a3af137 ;;
    nbands)
        replayed=2190d969df3f16afe30038429e06392104f8738c8833c32795e05eae3313cec3
        freeze=8f4c4148e98aa58a59474fdb6b02f7480f17090a5db303ad6ea85987e0ceb711
        result=f83b391358caa76b528d216e3d883583f19e0a09ca40bfae7f09c39275b515f7
        zip=3a0b075cda9e747930476c2ad7d3d2569272f7b0adf3b10a930ad80b80561be4 ;;
    jreplace)
        freeze=d7a97840dce626eca7f0db7a30685351ac2e86cfa2350cbebd28a772659bdbda
        result=8d9bfc27b43df3d85f282c88b3ebbbab17611e7a5ccc548feb6bfdbc5a6fe91c
        zip=58bf83903b4146b5fecd7c9f37cd57af9dc67b4895451e73a64a571f654c6aec ;;
    nreplace)
        replayed=af2be81af36dd512f147bba855b3da6f250912a8e9cc2a79c8ea087dd84822bf
        freeze=87ad83206d93a651aa350fe05946bad5640d470fc64b12a4b7b7b2c5423533a0
        result=7d7d97c626a5609d9616d03c3dd28583272ad50ec04515ce396fb3b2602bec8c
        zip=12374d28f628abf50c09d85eec0b5081cc7c0d8d4c35983c56f38a1f3225a890 ;;
    jensemble)
        freeze=db7d5b7fcf46c1d4357db83f29650ff9b41c7252b48cec107d0c25fd8b59118d
        result=df0f7b373093950c396a393367d98e78d688a728196a961d9f29a6b06474fd1b
        zip=38f330da3ac0ed3e040c85da9f1e4798c9b5a3d96e3f28f1bbeb2d60cfc0e5a2 ;;
    nensemble)
        replayed=93eb48263382b9761d2c5139d9763282f76d5511af70f1231e4be0d4f09f366c
        freeze=edc979c7403bc8e7c26d14165b5ac9ba241f072154623c828dcf407a3a8c6417
        result=e8186614aa50ae25d304d5ce06f69b99de653abaaeedb0aa4eb3c942a242342b
        zip=a7db5f8e6dee8ba23e3294097207a3ee30b6909821bb5aad1c1d8b0a77c74ade ;;
    jsymprec)
        freeze=e3a2ec52a912afebce174ee16eee41bd5a6b322f40abab9ddf650881b20e1cdc
        result=706ef10a2b7c6a3b86655e480e05b2c8f5847aea8f12718c39ef71acfdbaed0e
        zip=f1fef26d105706739640de6d3c145c4c95d4db701a13c756763742915219fb75 ;;
    nsymprec)
        replayed=ff72b64ac45afb6f6c490f2eee7450ea81bb53674abce90b62283182da7fdf03
        freeze=5fb2a6d51942ebc2906df22722de25e0f41f8ecda281fa02b7a3ee171d98daf9
        result=c92ee9eea9d2fc7499377061c6195fa82982020d859105dac35e1185ec9d8aa4
        zip=fdb1e1ee81ed7155b3183f2d80fecf39313aeeeaae97cdd35d25a4048f7d7acd ;;
    jcontact)
        freeze=dcaee4421ce826213709c2f2540b6a2d8799339054d58735ad7e53353990ec35
        result=f565ebc6693a29b5adb39d3ce1e0b9099258f0a32b3335281de1d4ac574d86d3
        zip=56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859 ;;
    ncontact)
        replayed=76ef0ea12afe1f394ca300e6688209c0263df5892bfe39f3edc39145733a9d22
        freeze=dfefcdaa24a2cb27264af3fc3079908b62c20fca389762f0b070c5dd0bbdec6a
        result=d8259131309ff72791054796926e493ea5cc99bca7f8534b09fd1b1bc3cc2ba3
        zip=3a0b075cda9e747930476c2ad7d3d2569272f7b0adf3b10a930ad80b80561be4 ;;
    jfine)
        freeze=4dec7f94eb1f7a0855184d24abfef68864e2918d12848ccf6b608f9d82ba41cc
        result=086bda6435e7893e92bb33313f9b4b675dd345481c49af619428b8e94fe546a1
        zip=84b425da02c9503748babd719758d1f84d567dfb196eaade6de503dc6a5723d6 ;;
    nfine)
        replayed=af4ec9b59e2c83ecfdf5850b65cf4a7175cdedaba87a0bdbcd415f6ffe448dd5
        freeze=15959ec122fa76d3e4d61641426263e463069deb9a7f09d073109ef73c2cf471
        result=be62bbb415839705811146648bffc8c9b66e307df3e431c63b4d021eefe34fb4
        zip=30cc530d359b3f3130666a9863fffb5c7eaf5ac1b73953be0a8d78b1f1870f24 ;;
    jbranches)
        freeze=19d21a637a5ee989bb712ca4ed102bb65db16e54b30556d379fdeb907b128d27
        result=582eae370dcc5131855ac48ea3e7bfbc5db847556178f5d4d12a1bd7c92547a3
        zip=280bc57ed00fa3ca16ef77f42870f2eaa1a64bba79fba6eadf5e32d14d83a2e1 ;;
    nbranches)
        replayed=b63553b47533e7c6dce6d16db234a6ba1058db7851ac85729a2eb03c5dc492e9
        freeze=2511b2ad9c343013c5270ff7897785dc3793f512d1a869fc33cec226ccdbd632
        result=f501df06a74a9e293d8a5ef0a6a8c328ebb77e55ae223326dcec03714ba4cce5
        zip=7ada59fee7ef4641ee340c0f734c5ee1620b974a86a44a1a690baf46d1c4d9e8 ;;
    jrouted)
        freeze=afd91b3ebcf0b830e38538e7cc306076c307b2ca351c1b6c01f5f5bad44ce538
        result=6667b1a5820f7f25b51cbdf895d165a0de6694c694c129949def1104ccfc9567
        zip=63c17165e8b587cbca85b9861a2f422df9bab22c9eb71509d438ab376021c7f1 ;;
    nrouted)
        replayed=cd363c1c67e1676cce71fa0f8bbafa6adec57c8869345430938ac31fb5ab9da9
        freeze=72ab054f19fcb8b8a4c501b516a721d281f959a8e38c797efa3f662bebaa280a
        result=1f8861b61c7de332baf7f05b96bc6585fbe16bceb3ebcaa88038329d5d9d5d10
        zip=ff1c87128ec6e08bc427f762216c61d4db98b5d978b19c21ea17744467dc2606 ;;
    jexcess)
        freeze=fbca6ef78c6821d98b0a288d0a25b5a6c605b74cdac4d24696fcdf4272ba2b44
        result=c9d59ef3d21776718c66ec4ff477e79efd9d4cde3ff84d73d180847ede0f5cc6
        zip=46cb83807cda3f5323a2f4068bdc229172488877cfd89d923568019771669380 ;;
    nexcess)
        replayed=21f231995387ef2428cef9c0af15b24b57c80db59f1480112d3bc8b47cf044c5
        freeze=a067ec806380e64ca7c6ff8b07ec5270eb61878399ff13a891e7d2a30db5ab7c
        result=baa5ec5ef37fffcd8c24847d81bc30ac14d232a59f4d3e0ddadad74ba01d996a
        zip=79d1f7df806b079c2d8ddcf35287f3f7e3da8e322a4a43bb7b401fccecf7b5ad ;;
    jinclined)
        freeze=19673ada4b2f04d4fe41e77c8e71deda96a1c3e1332ae568c026001c31e16fc9
        result=1bf6d76d4292b87736ca9e3baaba47585fc2645bb1c363c557ee1c7934e3409b
        zip=b7894a1ac34b9f789ac4524f350b6adca88c4ca7761e6865f0489914029653f7 ;;
    ninclined)
        replayed=e5e3a82a5c5461213b82756b0fa4ab082c2bdd9e6d7d0f7e4702da5867297d93
        freeze=d98ca85d4d5171700b7ad10c436951b3b0e35cba8ef0add1b95af38c4985ad2d
        result=71b83ea1f0d830560503296d03ac324f1a2559ec97597c285c71ef02a2a3d78a
        zip=b78bc5c7fbc1bf4225abb968a45e47a034ccd52d52ffbc9cfd12615729303e20 ;;
    jtilt)
        freeze=9f114547d20e4de3ce1e3ec297e96f9b4a4cb6eae2d24659a29ef083f8828131
        result=af76e3078a5cc5e6ec905544d81d8978ec76f804487c0693d88b5fce977126dd
        zip=99c6cd19782a80f551bb403935543b2a72e29fa6675b51c76034c08b1ecfe8cb ;;
    ntilt)
        replayed=025feb7b2ea8b250f3b5d87a4bfce7e117bec1b2fe770010e2c78c2a0671a886
        freeze=55eccffbfa9bb9226c9f9f8bea5b6ed9208b4e868254378aed65d45fc657388c
        result=8944598af13131a43ecd3c1120d59808f9c888ac2578d59ee2971713fff8cfa5
        zip=76d24dd109b8d0cc80fe6ac649b230325738cba7250e1d3cd70c1bee783351d7 ;;
    *) exit 2 ;;
esac
}
registered "$tag"
before="runs/${bank}${upstream}.sha256"
out="$arm-$bank"
for item in pxrd-challenge/reference "$out" "runs/$tag" "runs/$tag.sha256" "$tag.zip" "$tag.zip.partial"; do
    if [[ -e "$item" || -L "$item" ]]; then
        echo "Unexpected file in $upstream replay: $item" >&2
        exit 2
    fi
done
printf '%s  %s\n' \
    "$database" union.sha256 "$prior" "$before" "$source" "${upstream}-$bank/frozen.sha256" \
    b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7 pxrd-challenge/inputs/samples.json \
    087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09 pxrd-challenge/inputs/profiles.npz \
    55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 ../precision/variants.json \
    ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf ../precision/wyckoff.json |
    sha256sum --quiet --check -
(cd .. && sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256")
sha256sum --quiet --check union.sha256 "$before" "${upstream}-$bank/frozen.sha256"
for file in "rm-$bank.jsonl" "${upstream}-$bank/final.jsonl" "f-$bank.jsonl" "balance-$bank.jsonl"; do
    grep -Fqx "$(sha256sum "$file")" "$before"
done
if [[ "$arm" == excess || "$arm" == inclined || "$arm" == tilt ]]; then
    echo "078c20417f5466c483f03bb987858423379db2bfd8f43b30694c35dce6becf46  ../precision/mono.json" | sha256sum --check --quiet -
fi
if [[ "$arm" == symprec ]]; then
    echo "c0fe81199537d2d2c6bbaa818ea4ebc22f9287dc042f545b1f8dfdc3f5f89302  ../precision/symprec.json" | sha256sum --check --quiet -
fi
if [[ "$arm" == contact ]]; then
    echo "926813a753d5606789c2e09d2a26da0bd3e70f61a5a3e96d93fa8ad47eac98b5  ../precision/contacts.json" | sha256sum --check --quiet -
fi
if [[ "$arm" == inclined ]]; then
    echo "39a531232a5e0b00664474f0f3ded215cac9452573962d66691b3d216d896a2e  ../precision/inclined.json" | sha256sum --check --quiet -
fi
parents=()
case "$arm" in
    branches) parents=(fine ensemble) ;;
    routed) parents=(branches symprec) ;;
    ensemble) parents=(replace tilt) ;;
esac
links=
if (( ${#parents[@]} )); then
    for parent in "${parents[@]}"; do
        registered "$bank$parent"
        file="$parent-$bank/frozen.sha256"
        printf '%s  %s\n' "${replayed:-$freeze}" "$file" "$result" "runs/$bank$parent.sha256" |
            sha256sum --quiet --check -
        links+=";${replayed:-$freeze}  $file=$freeze  $file"
    done
    registered "$tag"
    bash "$repo/scripts/ensemble_study.sh" replay "$bank" "$workers" "$arm"
elif [[ "$arm" == contact ]]; then
    bash "$repo/scripts/color_study.sh" predict "$bank" "$workers" "$arm"
else
    bash "$repo/scripts/joint_study.sh" predict "$bank" "$workers" "$arm"
fi
# Compare the replay as written. Recover the historical digest by changing
# each verified upstream digest exactly once in memory, never in a file.
printf '%s  %s\n' "${replayed:-$freeze}" "$out/frozen.sha256" "$result" "runs/$tag.sha256" | sha256sum --quiet --check -
sha256sum --quiet --check "$out/frozen.sha256"
entry="  ${upstream}-$bank/frozen.sha256"
canonical=$(awk -v mapping="$source$entry=$original$entry${links:-}" '
    BEGIN {
        n = split(mapping, row, ";")
        for (i = 1; i <= n; i++) {
            if (split(row[i], pair, "=") != 2 || pair[1] in expected) exit 2
            expected[pair[1]] = pair[2]
        }
    }
    $0 in expected { print expected[$0]; seen[$0]++; next }
    { print }
    END { for (value in expected) if (seen[value] != 1) exit 2 }
' "$out/frozen.sha256" | sha256sum | cut -c1-64)
[[ "$canonical" == "$freeze" ]] || exit 2
python -m pxrd.refit.bundle "runs/$tag" "runs/$tag.sha256" "$tag.zip"
printf '%s  %s\n' "$zip" "$tag.zip" | sha256sum --quiet --check -
record="$out/replay.sha256"
sha256sum union.sha256 "$before" "$out/frozen.sha256" "runs/$tag.sha256" "$tag.zip" > "$record"
sha256sum --quiet --check "$record"
sha256sum "$record" "runs/$tag.sha256" "$tag.zip"

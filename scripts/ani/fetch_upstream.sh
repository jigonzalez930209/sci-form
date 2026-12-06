#!/usr/bin/env bash
# Download the ANI-2x (8-model) NeuroChem files from aiqm/ani-model-zoo (MIT)
# at a pinned commit. Usage: fetch_upstream.sh <commit> <dest-dir>
# Writes <dest>/ani-2x_8x/... ; files already present are kept.
set -euo pipefail
commit="${1:?commit sha}"
dest="${2:?destination directory}"
base="https://raw.githubusercontent.com/aiqm/ani-model-zoo/${commit}/resources"
root="${dest}/ani-2x_8x"
mkdir -p "${root}"
get() { # relative path under resources/
  local out="${dest}/$1"
  [ -s "${out}" ] && return 0
  mkdir -p "$(dirname "${out}")"
  curl -fsSL --retry 3 -o "${out}.part" "${base}/$1"
  mv "${out}.part" "${out}"
}
get "ani-2x_8x.info"
get "ani-2x_8x/rHCNOSFCl-5.1R_16-3.5A_a8-4.params"
get "ani-2x_8x/sae_linfit.dat"
for k in 0 1 2 3 4 5 6 7; do
  for el in H C N O S F Cl; do
    net="ani-2x_8x/train${k}/networks/ANN-${el}.nnf"
    get "${net}"
    for l in 1 2 3 4; do
      get "${net}-l${l}.wparam"
      get "${net}-l${l}.bparam"
    done
  done
done
curl -fsSL --retry 3 -o "${dest}/LICENSE" \
  "https://raw.githubusercontent.com/aiqm/ani-model-zoo/${commit}/LICENSE"
# TorchANI's licence (MIT), for the attribution notice; pinned commit.
curl -fsSL --retry 3 -o "${dest}/TORCHANI_LICENSE" \
  "https://raw.githubusercontent.com/aiqm/torchani/fe83550e47828095f52f93e7550e76728078dfef/LICENSE"
echo "${commit}" > "${dest}/COMMIT"

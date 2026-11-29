#!/bin/bash
# Compose a ROCm "Issue Report" form body from NN-*/issue/body.md and (optionally) post it.
#   ./file_issue.sh 05              preview only: writes NN-*/issue/gh_body.md and prints the command
#   ./file_issue.sh 05 --submit     gh issue create -R ROCm/llvm-project   (records the number)
#   ./file_issue.sh 05 --comment    post NN-*/issue/comment.md on the recorded issue
# <06>/<07> in comments become #<number> of that bug's recorded issue; file both before commenting.
set -euo pipefail
cd "$(dirname "$(readlink -f "$0")")"
REPO=ROCm/llvm-project
nn=$1; mode=${2:---preview}
d=$(echo $nn-*); [[ -d $d/issue ]] || { echo "no bug $nn" >&2; exit 1; }
[[ -f sysinfo.env ]] || { echo "run ./sysinfo.sh on Frontier first" >&2; exit 1; }
source sysinfo.env
title="[Issue]: $(cat $d/issue/title.txt)"
num() { cat "$(echo $1-*)/issue/.number" 2>/dev/null || true; }

if [[ $mode == --comment ]]; then
  n=$(num $nn); [[ -n $n ]] || { echo "bug $nn has no recorded issue number" >&2; exit 1; }
  c=$(cat $d/issue/comment.md)
  for ref in $(grep -o '<0[1-7]>' <<<"$c" | tr -d '<>' | sort -u); do
    m=$(num $ref); [[ -n $m ]] || { echo "bug $ref is not filed yet" >&2; exit 1; }
    c=${c//<$ref>/#$m}
  done
  gh issue comment "$n" -R $REPO --body "$c"; exit
fi

b=$d/issue/gh_body.md
cat > $b <<BODY
### Problem Description

$(cat $d/issue/body.md)

### Operating System

$SI_OS

### CPU

$SI_CPU

### GPU

$SI_GPU

### ROCm Version

AMD AFAR drop 24.4.0 (ROCm 10.3.0), \`therock-afar-24.4.0-multiarch-10.3.0-a71da8f\`

### Installation Method

Tarball

### Installed ROCm Packages / Versions

<details>
<summary>Installed ROCm packages / versions</summary>

Only the AFAR tarball is used (no system ROCm module loaded):

\`\`\`
wget https://repo.radeon.com/rocm/misc/flang/therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2
tar -xf therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2
\`\`\`

</details>

### ROCm Component

flang

### Steps to Reproduce

The commands are in the Problem Description above.

### (Optional for Linux users) Output of rocminfo --support

_No response_

### Additional Information

_No response_
BODY
if grep -n '<PASTE' $b; then echo "placeholder left in $b" >&2; exit 1; fi
if [[ $mode == --submit ]]; then
  [[ -z $(num $nn) ]] || { echo "bug $nn already filed as #$(num $nn)" >&2; exit 1; }
  url=$(gh issue create -R $REPO --title "$title" --body-file $b)
  echo "$url"; basename "$url" > $d/issue/.number
else
  echo "preview: $b"; echo "would run: gh issue create -R $REPO --title '$title' --body-file $b"
fi

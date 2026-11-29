#!/bin/bash
# Run on a Frontier compute (or login) node. Writes sysinfo.env next to this script, using the
# commands the ROCm issue form suggests. Check the three lines before filing.
cd "$(dirname "$(readlink -f "$0")")"; source ../afar_env.sh 2>/dev/null
os=$(. /etc/os-release; echo "$PRETTY_NAME")
cpu=$(grep -m1 'model name' /proc/cpuinfo | sed 's/.*: //')
gpu=$( (command -v rocminfo >/dev/null && rocminfo 2>/dev/null | grep -m1 'Marketing Name' | sed 's/.*: *//') || true)
{ printf 'SI_OS=%q\n' "$os"; printf 'SI_CPU=%q\n' "$cpu"; printf 'SI_GPU=%q\n' "${gpu:-AMD Instinct MI250X (gfx90a)}"; } > sysinfo.env
cat sysinfo.env

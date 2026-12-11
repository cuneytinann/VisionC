#!/usr/bin/env bash
# JARVIS3'ü (cobilab, GPLv3, üçüncü taraf) sabit sürümüyle indirip derler.
#
# Kullanım:  bash kod/jarvis3_kur.sh [klasör]      (varsayılan: ./araclar/jarvis3)
# Çıktı:     derlenen programın yolu (…/src/JARVIS3)
set -euo pipefail
D="${1:-araclar/jarvis3}"
COMMIT=519b431095a70219bfb4c474628bc7398f666fd0   # 2026-03-14, JARVIS3 v3.8
if [ ! -d "$D/.git" ]; then
  git init -q "$D"
  git -C "$D" remote add origin https://github.com/cobilab/jarvis3.git
fi
git -C "$D" fetch -q --depth 1 origin "$COMMIT"
git -C "$D" checkout -q -f FETCH_HEAD
make -C "$D/src" -j2 > "$D/derleme.log" 2>&1
echo "$(cd "$D/src" && pwd)/JARVIS3"

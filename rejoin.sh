#!/usr/bin/env bash
# Rejoin the F30a zip parts and verify every zip against SHA256SUMS-zips.txt
set -euo pipefail
for z in $(awk '{print $2}' SHA256SUMS-zips.txt); do
  cat "$z".part?? > "$z"
done
sha256sum -c SHA256SUMS-zips.txt

#!/usr/bin/env bash
# Install MitoCoverage into the BioGen Galaxy (same scheme as MitoWeave: copy to /export/local_tools via galaxy_storage).
# After running, add to local_tool_conf.xml (Mitochondria section):
#   <tool file="/export/local_tools/mitocoverage/mitocoverage.xml" />
set -euo pipefail
repo="$(cd "$(dirname "$0")/.." && pwd)"
dest="${1:-/home/doctor/galaxy_storage/local_tools/mitocoverage}"
mkdir -p "$dest"
rm -rf "$dest/mitocoverage" "$dest/mitocoverage.xml"
cp -RL "$repo/galaxy/mitocoverage.xml" "$repo/mitocoverage" "$dest/"
find "$dest" -type d -name '__pycache__' -prune -exec rm -rf {} +
chmod -R a+rX "$dest"
echo "deployed $(grep -o 'version="[^"]*"' "$dest/mitocoverage.xml" | head -1) to $dest"

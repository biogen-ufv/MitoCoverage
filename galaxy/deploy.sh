#!/usr/bin/env bash
# Instala o MitoCoverage no Galaxy BioGen (mesmo esquema do MitoWeave: copia para /export/local_tools via galaxy_storage).
# Depois de rodar, acrescente no local_tool_conf.xml (seção Mitochondria):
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

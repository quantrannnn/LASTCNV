#!/usr/bin/env bash
set -euo pipefail

# LASTCNV installation script

INSTALL_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BIN_DIR="$INSTALL_DIR/bin"

echo "========================================"
echo "Installing LASTCNV"
echo "========================================"

# Check executables
for tool in LASTCNV-discover LASTCNV-genotype LASTCNV-QC; do

    if [[ ! -f "$BIN_DIR/$tool" ]]; then
        echo "ERROR: Missing executable: $BIN_DIR/$tool" >&2
        exit 1
    fi

    chmod +x "$BIN_DIR/$tool"

done

# Add LASTCNV to PATH
if [[ ":$PATH:" != *":$BIN_DIR:"* ]]; then
    export PATH="$BIN_DIR:$PATH"
fi

# Add permanently to ~/.bashrc
PATH_LINE="export PATH=\"$BIN_DIR:\$PATH\""

if ! grep -Fqx "$PATH_LINE" "$HOME/.bashrc" 2>/dev/null; then
    echo "$PATH_LINE" >> "$HOME/.bashrc"
fi

echo
echo "LASTCNV installation completed."
echo
echo "Run:"
echo "  source ~/.bashrc"
echo
echo "Available commands:"
echo "  LASTCNV-discover"
echo "  LASTCNV-genotype"
echo "  LASTCNV-QC"

#!/usr/bin/env bash
# Installs the two programs that conda cannot provide:
#   vina   AutoDock Vina 1.2.5 command-line program   (needed for docking)
#   gnina  CNN rescoring program, ~300 MB             (optional, Linux x86_64 only)
#
# Usage:   bash scripts/install_binaries.sh            # installs vina
#          bash scripts/install_binaries.sh vina gnina # installs both
#          GNINA_FILE=/path/to/gnina bash scripts/install_binaries.sh gnina   # use a file you downloaded
#          GNINA_URL=https://... bash scripts/install_binaries.sh gnina       # custom mirror
#          GNINA_VERSION=v1.3 bash scripts/install_binaries.sh gnina   # newer gnina (1.3 GB download)
#
# Files go into the active conda environment's bin/ folder, so they are on PATH whenever the
# environment is active. Without an active environment they go to ~/.local/bin.
set -euo pipefail

TARGETS=("$@"); [ ${#TARGETS[@]} -eq 0 ] && TARGETS=(vina)
DEST="${CONDA_PREFIX:+$CONDA_PREFIX/bin}"; DEST="${DEST:-$HOME/.local/bin}"
mkdir -p "$DEST"

dl() {  # dl URL OUTFILE
  if command -v curl >/dev/null; then curl -fL --retry 3 -o "$2" "$1"
  elif command -v wget >/dev/null; then wget -O "$2" "$1"
  else echo "ERROR: need curl or wget"; exit 1; fi
}

for t in "${TARGETS[@]}"; do
  case "$t" in
    vina)
      OS=$(uname -s); ARCH=$(uname -m)
      case "$OS-$ARCH" in
        Linux-x86_64)  F=vina_1.2.5_linux_x86_64 ;;
        Darwin-x86_64|Darwin-arm64) F=vina_1.2.5_mac_x86_64 ;;
        *) echo "No prebuilt Vina for $OS-$ARCH. Use: conda install -c conda-forge -c bioconda autodock-vina"; exit 1 ;;
      esac
      echo "Downloading AutoDock Vina 1.2.5 ($F) ..."
      dl "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/v1.2.5/$F" "$DEST/vina.tmp"
      chmod +x "$DEST/vina.tmp"; mv -f "$DEST/vina.tmp" "$DEST/vina"
      "$DEST/vina" --version | head -1 ;;
    gnina)
      [ "$(uname -s)-$(uname -m)" = "Linux-x86_64" ] || { echo "gnina binary is Linux x86_64 only (use WSL2 on Windows)"; exit 1; }
      V="${GNINA_VERSION:-v1.1}"
      TMP="$DEST/gnina.tmp"
      ok=0
      if [ -n "${GNINA_FILE:-}" ]; then            # a gnina file you downloaded yourself
        [ -f "$GNINA_FILE" ] || { echo "ERROR: GNINA_FILE=$GNINA_FILE not found"; exit 1; }
        cp "$GNINA_FILE" "$TMP"; ok=1
      else
        URLS=()
        [ -n "${GNINA_URL:-}" ] && URLS+=("$GNINA_URL")
        URLS+=("https://github.com/gnina/gnina/releases/download/$V/gnina"
               "https://github.com/gnina/gnina/releases/latest/download/gnina")
        for u in "${URLS[@]}"; do
          echo "Downloading gnina from $u (large file; an interrupted download is resumed) ..."
          for try in 1 2 3; do
            if command -v curl >/dev/null; then curl -fL -C - --connect-timeout 30 -o "$TMP" "$u" && break
            elif command -v wget >/dev/null; then wget -c -O "$TMP" "$u" && break
            else echo "ERROR: need curl or wget"; exit 1; fi
            echo "  attempt $try failed, retrying ..."; sleep 3
          done
          SIZE=$(stat -c %s "$TMP" 2>/dev/null || echo 0)
          if [ "$SIZE" -gt 50000000 ]; then ok=1; break; fi
          echo "  not usable ($SIZE bytes), trying next source"; rm -f "$TMP"
        done
      fi
      if [ "$ok" != 1 ]; then
        cat <<MSG
ERROR: could not download gnina automatically.
Download it in a browser from  https://github.com/gnina/gnina/releases  (file named "gnina", v1.1),
then install it with:
    GNINA_FILE=/path/to/gnina bash scripts/install_binaries.sh gnina
MSG
        exit 1
      fi
      chmod +x "$TMP"; mv -f "$TMP" "$DEST/gnina"
      "$DEST/gnina" --version 2>&1 | head -2 || echo "(gnina installed; --version needs extra libraries, see README)" ;;
    *) echo "Unknown target '$t' (use: vina gnina)"; exit 1 ;;
  esac
done
echo "Installed into $DEST"
case ":$PATH:" in *":$DEST:"*) ;; *) echo "NOTE: $DEST is not on your PATH. Add:  export PATH=\"$DEST:\$PATH\"" ;; esac

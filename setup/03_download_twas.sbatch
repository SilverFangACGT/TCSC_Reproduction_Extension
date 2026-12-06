#!/bin/bash
# Setup 3: download ALL released TWAS statistics (5,681 files, 0.12 GB; 166 MB on disk) from the public bucket of the
# Price lab into <twas_dir>, using the URL list data/manifest/twas_urls.txt. Submitted by  bash tcsc.sh setup.
# Resumable: a file that is already complete (size in data/manifest/twas_sumstats.tsv) is skipped; at most 4 downloads
# run in parallel. Files keep the relative path they have in the bucket below TCSC/TWAS_sumstats/.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
DEST=$TCSC_TWAS; MAN=$TCSC_HOME/data/manifest/twas_sumstats.tsv
FAILED=$(mktemp)
mkdir -p "$DEST"
echo "host: $(hostname)  date: $(date)  target: $DEST"
echo "files in the manifest: $(($(wc -l < "$MAN") - 1))"; df -h "$DEST" | tail -n 1
dl_one() {   # one manifest line: relative_path <tab> bytes <tab> sha256 <tab> url
  IFS=$'\t' read -r rel size sha url <<< "$1"; out="$DEST/$rel"
  [[ -f "$out" && "$(stat -L -c %s "$out")" == "$size" ]] && return 0
  mkdir -p "$(dirname "$out")"
  for attempt in 1 2 3; do
    wget -q --tries=3 --timeout=60 -O "$out" "$url" && return 0
    sleep 3
  done
  echo "FAILED $url" >> "$FAILED"; return 1
}
export -f dl_one; export DEST FAILED
tail -n +2 "$MAN" | xargs -d '\n' -P 4 -I{} bash -c 'dl_one "$1"' _ {}
nfail=$(wc -l < "$FAILED")
echo "failed downloads: $nfail"; head -n 5 "$FAILED"; rm -f "$FAILED"
echo "files on disk: $(find -L "$DEST" -type f -name '*.txt.gz' | wc -l)"
du -shL "$DEST"; echo "done: $(date)"
[[ $nfail -eq 0 ]]

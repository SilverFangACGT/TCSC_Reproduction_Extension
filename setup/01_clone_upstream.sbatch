#!/bin/bash
# Setup 1: clone the authors' TCSC repository into <upstream_dir> and pin it to the commit used for every result here.
# Submitted by  bash tcsc.sh setup.  About 4.5 GB on disk (2.1 GB working tree plus history). Needs outbound HTTPS.
# Nothing inside the clone is ever modified by this repository.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
echo "host: $(hostname)  date: $(date)  target: $TCSC_UPSTREAM"
code=$(curl -s -o /dev/null -I --max-time 20 -w '%{http_code}' https://github.com); rc=$?
echo "github.com: curl exit code $rc, HTTP status $code"
[[ $rc -eq 0 && $code == 2* ]] || { echo "github.com is not reachable from this node; nothing cloned"; exit 1; }
mkdir -p "$(dirname "$TCSC_UPSTREAM")"
[[ -d "$TCSC_UPSTREAM/.git" ]] || git clone https://github.com/TiffanyAmariuta/TCSC "$TCSC_UPSTREAM" || exit 1
git -C "$TCSC_UPSTREAM" checkout --quiet "$TCSC_COMMIT" || { echo "cannot check out $TCSC_COMMIT"; exit 1; }
head=$(git -C "$TCSC_UPSTREAM" rev-parse HEAD)
echo "commit: $head   (expected $TCSC_COMMIT)"
[[ "$head" == "$TCSC_COMMIT" ]] || exit 1
du -sh "$TCSC_UPSTREAM"; echo "done: $(date)"

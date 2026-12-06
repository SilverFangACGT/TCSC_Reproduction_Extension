#!/bin/bash
# Setup 4: completeness and integrity of the inputs. Submitted by  bash tcsc.sh setup  and  bash tcsc.sh check-inputs.
#  1. every file of data/manifest/twas_sumstats.tsv exists in <twas_dir> with the listed byte size
#  2. gzip -t on every TWAS file
#  3. SHA-256 of every TWAS file (data/manifest/twas_sumstats.sha256)
#  4. the authors' repository is at the pinned commit, and the files our runs read have the SHA-256 of
#     data/manifest/upstream_files.sha256
#  5. the three files copied from the authors' repository into reproduction_fig3/reference/ equal the originals
#  6. the R environment loads the packages, with their versions
# Last line: INPUT CHECK: PASS or FAIL. Problems are listed in logs/setup/input_problems.txt.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
MAN=$TCSC_HOME/data/manifest; mkdir -p "$TCSC_HOME/logs/setup"; BAD=$TCSC_HOME/logs/setup/input_problems.txt; : > "$BAD"
echo "host: $(hostname)  date: $(date)"
echo "=== 1. TWAS files: existence and size ($TCSC_TWAS)"
n=0
while IFS=$'\t' read -r rel size sha url; do
  [[ "$rel" == "relative_path" ]] && continue
  n=$((n+1)); f="$TCSC_TWAS/$rel"
  if [[ ! -f "$f" ]]; then echo "MISSING	$rel" >> "$BAD"
  elif [[ "$(stat -L -c %s "$f")" != "$size" ]]; then echo "SIZE_MISMATCH	$rel	expected=$size	got=$(stat -L -c %s "$f")" >> "$BAD"
  fi
done < "$MAN/twas_sumstats.tsv"
echo "expected files: $n   missing or wrong size: $(wc -l < "$BAD")"
echo "=== 2. gzip -t"
find -L "$TCSC_TWAS" -type f -name '*.gz' -print0 | xargs -0 -n 200 -P 2 sh -c 'for f; do gzip -t "$f" 2>/dev/null || echo "GZIP_FAIL	$f"; done' _ >> "$BAD"
echo "problems so far: $(wc -l < "$BAD")"
echo "=== 3. SHA-256 of the TWAS files"
( cd "$TCSC_TWAS" && sha256sum --quiet -c "$MAN/twas_sumstats.sha256" 2>&1 | grep -v "^sha256sum: WARNING" | sed 's/^/SHA256	/' ) >> "$BAD"
echo "problems so far: $(wc -l < "$BAD")"
echo "=== 4. authors' repository ($TCSC_UPSTREAM)"
head_commit=$(git -C "$TCSC_UPSTREAM" rev-parse HEAD 2>/dev/null)
echo "commit: ${head_commit:-none}"
[[ "$head_commit" == "$TCSC_COMMIT" ]] || echo "COMMIT	authors' repository is at '${head_commit:-none}', expected $TCSC_COMMIT" >> "$BAD"
( cd "$TCSC_UPSTREAM" && sha256sum --quiet -c "$MAN/upstream_files.sha256" 2>&1 | grep -v "^sha256sum: WARNING" | sed 's/^/SHA256	/' ) >> "$BAD"
echo "problems so far: $(wc -l < "$BAD")"
echo "=== 5. bundled reference files"
R=$TCSC_HOME/reproduction_fig3/reference
cmp "$R/alltraits.txt" "$TCSC_UPSTREAM/sumstats/alltraits.txt" || echo "REFERENCE	alltraits.txt" >> "$BAD"
cmp "$R/SingleTraitTCSC_March2023_Primaryanalysis.txt" "$TCSC_UPSTREAM/results/SingleTraitTCSC_March2023_Primaryanalysis.txt" || echo "REFERENCE	Primaryanalysis" >> "$BAD"
cmp "$R/TissueGroups.txt" "$TCSC_UPSTREAM/analysis/TissueGroups.txt" || echo "REFERENCE	TissueGroups.txt" >> "$BAD"
echo "problems so far: $(wc -l < "$BAD")"
echo "=== 6. R environment ($TCSC_CONDA_ENV)"
if activate_env; then
  R --version | head -n 1
  Rscript -e 'for (p in c("data.table","Hmisc","R.utils","ggplot2","gridExtra")) { suppressPackageStartupMessages(library(p, character.only=TRUE)); cat(p, as.character(packageVersion(p)), "\n") }' 2>&1 | noRwarn || echo "RENV	a package failed to load" >> "$BAD"
  [[ "$(Rscript -e 'cat(as.character(getRversion()))' 2>/dev/null)" == "3.6.1" ]] || echo "RENV	R is not 3.6.1" >> "$BAD"
else echo "RENV	cannot activate $TCSC_CONDA_ENV" >> "$BAD"; fi
echo; echo "problems: $(wc -l < "$BAD")"; head -n 20 "$BAD"
if [[ -s "$BAD" ]]; then echo "INPUT CHECK: FAIL"; exit 1; else echo "INPUT CHECK: PASS"; fi

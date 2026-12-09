#!/usr/bin/env bash
# SourceTracker2 (bioconda sourcetracker 2.0.1, `sourcetracker2 gibbs`) for one analysis and one seeded run of the
# source_tracking target. Writes the same long table as source_tracking_feast.R (analysis, run, sample, source,
# proportion), for source_tracking_summary.R.
#   sink: each sink against the sources sharing its design id ("all" when no id_column is set); one gibbs call per id
#   loo : each source sample, marked as the sink, against all other source samples (id ignored); one gibbs call per sample
# The leave-one-out check does not use `gibbs --loo`, which fails in 2.0.1: with rarefaction it subtracts the raw sample
# from the rarefied collapsed source ("probabilities are not non-negative"); without, the subtraction fails on int vs
# float arrays. Marking the sample as the sink is the same comparison, with the same rarefaction as the sink analysis.
# 2.0.1 has no seed option: all gibbs calls of a job run in one Python process, after numpy.random.seed(run); its
# rarefaction and Gibbs sampler draw from that global RNG.
set -euo pipefail

usage() {
  echo "Usage: $0 -i table.tsv -g design.tsv -a sink|loo -n run -r depth -o out.tsv [-x 'more sourcetracker2 gibbs options']" >&2
  exit 2
}
table="" design="" analysis="" run="" depth="" out="" extra=""
while getopts "i:g:a:n:r:o:x:" opt; do
  case $opt in
    i) table=$OPTARG ;;
    g) design=$OPTARG ;;
    a) analysis=$OPTARG ;;
    n) run=$OPTARG ;;
    r) depth=$OPTARG ;;
    o) out=$OPTARG ;;
    x) extra=$OPTARG ;;
    *) usage ;;
  esac
done
[[ -n $table && -n $design && -n $run && -n $depth && -n $out ]] || usage
[[ $analysis == sink || $analysis == loo ]] || usage
read -r -a extra_args <<< "$extra"

# The design (source_tracking_design.R) is a valid sourcetracker2 mapping file: #SampleID SourceSink Env id depth
rows() { tail -n +2 "$design"; }
low=""
while IFS=$'\t' read -r sid role env id reads; do
  if (( reads < depth )); then low="$low $sid ($reads)"; fi
done < <(rows)
if [[ -n $low ]]; then
  echo "Samples with fewer reads than rarefaction_depth $depth (config key source_tracking: rarefaction_depth):$low." \
       "Lower rarefaction_depth or leave these samples out of the source/sink column." >&2
  exit 1
fi

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
biom convert -i "$table" -o "$work/table.biom" --to-hdf5 --table-type="OTU table"

calls=()   # gibbs argument lists, separated by "::"
outs=()
add_call() {  # $1 mapping file; output in $1.out
  if (( ${#calls[@]} )); then calls+=("::"); fi
  calls+=(-i "$work/table.biom" -m "$1" -o "$1.out" --jobs 1 --source_rarefaction_depth "$depth" --sink_rarefaction_depth "$depth"
          --source_sink_column SourceSink --source_column_value source --sink_column_value sink --source_category_column Env
          ${extra_args[@]+"${extra_args[@]}"})
  outs+=("$1.out/mixing_proportions.txt")
}

i=0
if [[ $analysis == sink ]]; then
  ids=$(rows | while IFS=$'\t' read -r sid role env id reads; do if [[ $role == sink ]]; then printf '%s\n' "$id"; fi; done | sort -u)
  while IFS= read -r g; do
    i=$((i + 1))
    head -n 1 "$design" > "$work/map_$i"
    rows | while IFS=$'\t' read -r sid role env id reads; do
      if [[ $id == "$g" ]]; then printf '%s\t%s\t%s\t%s\t%s\n' "$sid" "$role" "$env" "$id" "$reads"; fi
    done >> "$work/map_$i"
    add_call "$work/map_$i"
  done <<< "$ids"
else
  sources=$(rows | while IFS=$'\t' read -r sid role env id reads; do if [[ $role == source ]]; then printf '%s\n' "$sid"; fi; done)
  while IFS= read -r left_out; do
    i=$((i + 1))
    head -n 1 "$design" > "$work/map_$i"
    rows | while IFS=$'\t' read -r sid role env id reads; do
      if [[ $role == source ]]; then
        if [[ $sid == "$left_out" ]]; then role=sink; fi
        printf '%s\t%s\t%s\t%s\t%s\n' "$sid" "$role" "$env" "$id" "$reads"
      fi
    done >> "$work/map_$i"
    add_call "$work/map_$i"
  done <<< "$sources"
fi
echo "sourcetracker2 gibbs, $analysis, run $run: $i call(s)"

python - "$run" "${calls[@]}" <<'PY'
import sys
import numpy as np
np.random.seed(int(sys.argv[1]))
from sourcetracker._cli import cli
calls = [[]]
for arg in sys.argv[2:]:
    if arg == "::":
        calls.append([])
    else:
        calls[-1].append(arg)
for args in calls:
    cli(["gibbs"] + args, prog_name="sourcetracker2", standalone_mode=False)
PY

# mixing_proportions.txt (SampleID, one column per source environment, Unknown) -> long rows
python - "$analysis" "$run" "${outs[@]}" > "$work/long.tsv" <<'PY'
import sys
analysis, run = sys.argv[1:3]
print("analysis", "run", "sample", "source", "proportion", sep="\t")
for path in sys.argv[3:]:
    with open(path) as f:
        rows = [line.rstrip("\n").split("\t") for line in f if line.strip()]
    for row in rows[1:]:
        for source, share in zip(rows[0][1:], row[1:]):
            print(analysis, run, row[0], source, share, sep="\t")
PY
mv "$work/long.tsv" "$out"

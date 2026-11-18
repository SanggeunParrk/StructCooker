#!/bin/bash
# Build the attached form of every RFD4-Proteina set (docs/rfd4-sets.md): fasta -> rfd4 seq_id_map -> 40 % clusters -> rfd4/<set>_attached.
# Submits each stage with --depends-on on the stages it needs, so the whole chain is in the queue at once. Run from the repo root on the login node
# (it only submits). Waits until the partition accepts jobs.
set -uo pipefail
cd "$(dirname "$0")/../.."
source scripts/cluster/cssb.env
SETS="tcr_distill na_complex antibody_distill rna_monomer synthetic_ncaa ncaa_scaffolds omol"
export DATACOOKER_ADMISSION_START=${DATACOOKER_ADMISSION_START:-32}
until scontrol show partition "$DATACOOKER_PARTITION" | grep -q "State=UP"; do sleep 120; done
submit() {  # stage [depends-on ids]  -> prints the id to wait for
  local out id
  if [ -n "${2:-}" ]; then out=$(pixi run structcooker build "$1" --depends-on "$2" 2>&1); else out=$(pixi run structcooker build "$1" 2>&1); fi
  id=$(echo "$out" | grep -oE 'PIPELINE_TERMINAL_JOB=[0-9]+|job [0-9]+' | tail -1 | grep -oE '[0-9]+')
  [ -n "$id" ] || { echo "SUBMIT FAILED $1: $out" >&2; exit 1; }
  echo "$1 -> $id" >&2; echo "$id"
}
fa=()
for s in $SETS; do fa+=("$(submit metadata/rfd4_${s}_fasta)"); done
map=$(submit metadata/rfd4_seq_id_map "$(IFS=,; echo "${fa[*]}")")
for s in $SETS; do
  cl=$(submit metadata/rfd4_${s}_seq_cluster40 "$map")
  submit rfd4/${s}_attached "$cl,$map" > /dev/null
done
echo "all submitted"

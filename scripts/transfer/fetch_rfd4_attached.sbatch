#!/bin/bash
#SBATCH -J fetch_rfd4_attached
#SBATCH -p cpu-long
#SBATCH --qos=cpu-long-q
#SBATCH -c 4
#SBATCH --mem=8g
#SBATCH --exclude=node01,node04,node07
#SBATCH -t 2-00:00:00
#SBATCH -o logs/fetch_rfd4_attached_%j.out
# usage (repo root): sbatch scripts/transfer/fetch_rfd4_attached.sbatch
# Brings rfd4/<set>_attached (built on cssb-master, docs/rfd4-sets.md) and the id tables its seq_id / cluster_id come from into the release,
# compares them with the source (sizes; md5 of files up to 200 MB; 8 random 64 MiB regions of larger ones) and only then rebuilds the
# psk_design_db view, so that rfd4_proteina points at the attached DBs.
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
REL=/data/shared/cssb_data/BioMol_clean
RM=psk6950@147.47.218.30
SRC=/public_data02/rfd4_build
SSH="ssh -o BatchMode=yes -p 7994 -i $HOME/.ssh/id_ed25519"
SETS="tcr_distill na_complex antibody_distill rna_monomer synthetic_ncaa ncaa_scaffolds omol"
TABLES="metadata/rfd4_seq_id_map.tsv $(echo metadata/seq_cluster40_{TCD,NAC,ABD,RNM,SNC,NSC,OML}.tsv)"
PATHS="$(for s in $SETS; do printf 'lmdb/rfd4/%s/cif_attached ' $s; done) $TABLES $(for s in $SETS; do printf 'materials/intermediate/fasta/rfd4_%s.fasta ' $s; done)"
# on cssb-master lmdb/rfd4 is a link into its psk_design_db: -L and find -L follow it
ok=0
for try in 1 2 3 4 5; do
  rsync -aLR --inplace --partial -e "$SSH" $(for p in $PATHS; do printf '%s:%s/./%s ' $RM $SRC $p; done) $REL/ && { ok=1; break; }
  echo "try $try failed"; sleep 60
done
[ $ok = 1 ] || { echo "FETCH FAILED"; exit 1; }
bad=0
LIST="find -L $PATHS -type f -printf '%p %s\n' | LC_ALL=C sort"
a=$($SSH -n $RM "cd $SRC && $LIST"); b=$(cd $REL && eval "$LIST")
[ -n "$a" ] && [ "$a" = "$b" ] || { echo "SIZE DIFFERENCE"; diff <(echo "$a") <(echo "$b"); bad=1; }
while read -r f sz; do
  if [ $sz -le 209715200 ]; then
    l=$(md5sum "$REL/$f" | cut -c1-32); r=$($SSH -n $RM "md5sum '$SRC/$f'" | cut -c1-32)
    [ "$l" = "$r" ] || { echo "MD5 MISMATCH $f"; bad=1; }
  else
    for i in 1 2 3 4 5 6 7 8; do
      off=$(( (RANDOM * 32768 + RANDOM) % ((sz - 67108864) / 1048576) ))
      l=$(dd if="$REL/$f" bs=1M skip=$off count=64 2>/dev/null | md5sum | cut -c1-32)
      r=$($SSH -n $RM "dd if='$SRC/$f' bs=1M skip=$off count=64 2>/dev/null | md5sum" | cut -c1-32)
      [ "$l" = "$r" ] || { echo "REGION MISMATCH $f @${off}MiB"; bad=1; }
    done
  fi
done <<< "$a"
[ $bad = 0 ] || { echo "NOT OK; psk_design_db left as it is"; exit 1; }
pixi run python scripts/transfer/make_psk_design_db.py && echo "main: ALL OK"

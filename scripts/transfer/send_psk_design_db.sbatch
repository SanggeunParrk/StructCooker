#!/bin/bash
#SBATCH -J psk_design_db
#SBATCH -p cpu-long
#SBATCH --qos=cpu-long-q
#SBATCH -c 4
#SBATCH --mem=8g
#SBATCH --exclude=node01,node04,node07
#SBATCH -t 5-00:00:00
# usage (repo root): sbatch scripts/transfer/send_psk_design_db.sbatch h100|cssb
# Puts psk_design_db on a server (docs/psk-design-db.md, "Transfer plan"):
#   1. what the server already holds in BioMolDB_20261014 (cif_attached DBs, ccd) is copied there, remote-side, with rsync -a --inplace (a real copy; a rerun resumes);
#   2. what it lacks (unit_pdb, reglyco, rfd4_proteina) is sent from here with rsync -aL --inplace --partial (a rerun resumes);
#   3. both are checked: every file's size, md5 of every meta.json / index.tsv, md5 of 8 random 64 MiB regions of each larger data file; README/MANIFEST last.
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
T=$1
KEY=$HOME/.ssh/id_ed25519
case $T in
  h100) RM=psk6950@147.47.135.34; P=7777; B=data/BioMolDB_20261014; D=data/psk_design_db; CIPHER="-c aes128-gcm@openssh.com";;
  cssb) RM=psk6950@147.47.218.30; P=7994; B=/public_data02/BioMolDB_20261014; D=/public_data02/psk_design_db; CIPHER="";;
  *) echo "unknown target $T"; exit 2;;
esac
SRC=/data/shared/cssb_data/psk_design_db
REL=/data/shared/cssb_data/BioMol_clean
SSH_E="ssh -o BatchMode=yes -p $P -i $KEY $CIPHER"
EXC="--exclude=.*.build --exclude=.before_bridge_fix"   # scratch build dirs and old backups are not part of a DB
SSH="ssh -n -o BatchMode=yes -p $P -i $KEY $CIPHER"
# dataset -> release subdirectory of its cif_attached DBs (step 1)
COPY="afdb_multimer:afdb_multimer teddymer:teddymer ofd_short:distillation_short ofd_rna:distillation_rna ofd_disordered:distillation_disordered ofd_long:distillation_long"
SEND="unit_pdb reglyco rfd4_proteina"

need_send=$(for d in $SEND; do du -sbL --apparent-size $SRC/$d; done | awk '{s+=$1} END{print s}')
need_copy=$(du -sbL --apparent-size $REL/lmdb/{afdb_multimer,teddymer,distillation_short,distillation_rna,distillation_disordered,distillation_long}/cif_attached $REL/lmdb/ccd | awk '{s+=$1} END{print s}')
free=$($SSH $RM "df -B1 --output=avail \$(dirname \$(readlink -f $B)) | tail -1")
echo "$T: send $((need_send/1073741824)) GB + copy $((need_copy/1073741824)) GB, free $((free/1073741824)) GB"
[ "$free" -gt "$(( (need_send + need_copy) * 11 / 10 ))" ] || { echo "NOT ENOUGH SPACE"; exit 3; }
$SSH $RM "mkdir -p $D" || exit 4

# 1. remote-side copy (background on the remote, polled), 2. send from here -- in parallel
copy_remote() {
  local ds rel line cmds=""
  for line in $COPY; do
    ds=${line%%:*}; rel=${line##*:}
    cmds+="mkdir -p $D/$ds/lmdb/cif_attached && rsync -a --inplace $EXC $B/lmdb/$rel/cif_attached/ $D/$ds/lmdb/cif_attached/ || echo COPYFAIL $ds; "
  done
  cmds+="mkdir -p $D/ccd/lmdb && rsync -a --inplace $EXC $B/lmdb/ccd/ $D/ccd/lmdb/ || echo COPYFAIL ccd; echo COPYDONE"
  $SSH $RM "$cmds"
}
copy_remote > logs/psk_design_db_${T}_copy.log 2>&1 &
CP=$!
fail=0
for d in $SEND; do
  for try in 1 2 3 4 5; do
    rsync -aL --inplace --partial $EXC -e "$SSH_E" $SRC/$d $RM:$D/ && break
    echo "send $d try $try failed"; sleep 30
  done || fail=1
done
wait $CP
grep -q COPYFAIL logs/psk_design_db_${T}_copy.log && { echo "COPY FAILED"; cat logs/psk_design_db_${T}_copy.log; fail=1; }
grep -q COPYDONE logs/psk_design_db_${T}_copy.log || { echo "COPY DID NOT FINISH"; fail=1; }

# 3. verification
bad=0
for f in $(cd $SRC && find -L . -type f ! -path '*/.*' \( -name '*.meta.json' -o -name '*.index.tsv' \) | LC_ALL=C sort); do
  # a dataset that is copied remotely has no precontact DB on h100 by design
  l=$(md5sum "$SRC/$f" | cut -c1-32); r=$($SSH $RM "md5sum '$D/$f' 2>/dev/null" | cut -c1-32)
  [ "$l" = "$r" ] || { case $f in *precontact*) [ $T = h100 ] && continue;; esac; echo "MD5 MISMATCH $f"; bad=1; }
done
# size of every file of the sent datasets, and of the copies
for d in $SEND; do
  (cd $SRC && find -L $d -type f ! -path '*/.*' -printf '%p %s\n' | LC_ALL=C sort) > /tmp/psk_local_$T.txt
  $SSH $RM "cd $D && find -L $d -type f ! -path '*/.*' -printf '%p %s\n' | LC_ALL=C sort" > /tmp/psk_remote_$T.txt
  diff -q /tmp/psk_local_$T.txt /tmp/psk_remote_$T.txt >/dev/null || { echo "SIZE DIFFERENCE in $d"; bad=1; }
done
# 8 random 64 MiB regions of every big data file of the sent datasets
for f in $(cd $SRC && find -L $SEND -type f ! -path '*/.*' -size +200M | LC_ALL=C sort); do
  sz=$(stat -L -c %s "$SRC/$f")
  for i in 1 2 3 4 5 6 7 8; do
    off=$(( (RANDOM * 32768 + RANDOM) % (sz > 67108864 ? sz - 67108864 : 1) / 1048576 ))
    l=$(dd if="$SRC/$f" bs=1M skip=$off count=64 2>/dev/null | md5sum | cut -c1-32)
    r=$($SSH $RM "dd if='$D/$f' bs=1M skip=$off count=64 2>/dev/null | md5sum" | cut -c1-32)
    [ "$l" = "$r" ] || { echo "REGION MISMATCH $f @${off}MiB"; bad=1; }
  done
done
# copies: size of every file against the release DB on the server
for line in $COPY; do
  ds=${line%%:*}; rel=${line##*:}
  a=$($SSH $RM "cd $B/lmdb/$rel/cif_attached && find . -type f ! -path '*/.*' -printf '%p %s\n' | LC_ALL=C sort | md5sum")
  b=$($SSH $RM "cd $D/$ds/lmdb/cif_attached && find . -type f ! -path '*/.*' -printf '%p %s\n' | LC_ALL=C sort | md5sum")
  [ "$a" = "$b" ] || { echo "COPY SIZE DIFFERENCE $ds"; bad=1; }
done
if [ $fail = 0 ] && [ $bad = 0 ]; then
  rsync -aL -e "$SSH_E" $SRC/README.md $SRC/MANIFEST.tsv $RM:$D/ && echo "$T: ALL OK"
else
  echo "$T: NOT OK (fail=$fail bad=$bad); README/MANIFEST not written"; exit 1
fi

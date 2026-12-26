#!/bin/bash
#SBATCH -J unit_xfer
#SBATCH -p cpu
#SBATCH -q long
#SBATCH -c 4
#SBATCH -o logs/unit/transfer_%j.out
# lmdb/unit/pdb (the unit DB) -> a mirror that keeps BioMol_clean's relative paths. One rsync stream: the small
# files first, then unit_pdb.lmdb/data.mdb, which is one ~327 GB file (the DB is not sharded). Rerun to resume
# (rsync --partial). Verifies by size for every file and by md5 for all of them, data.mdb included.
# Override with REMOTE=... DEST=... SRC=... PORT=... in the environment.
#   REMOTE=psk6950@147.47.218.30 PORT=7994 DEST=/public_data02/BioMolDB_20261014   (cssb)
#   REMOTE=psk6950@147.47.135.34 PORT=7777 DEST=/home/psk6950/data/BioMolDB_20261014   (H100)
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:?submit from the repository root}"
SRC=${SRC:-/data/shared/cssb_data/BioMol_clean}
DEST=${DEST:-/public_data02/BioMolDB_20261014}
REMOTE=${REMOTE:-psk6950@147.47.218.30}
PORT=${PORT:-7994}
SSH="ssh -o BatchMode=yes -p $PORT -i $HOME/.ssh/id_ed25519 -c aes128-gcm@openssh.com"
P=lmdb/unit/pdb
cd "$SRC"
$SSH "$REMOTE" "test -d $DEST && mkdir -p $DEST/$P/unit_pdb.lmdb"
echo "== small files $(date +%T)"
rsync -aR --partial --exclude=lock.mdb --exclude=data.mdb -e "$SSH" ./$P/ "$REMOTE:$DEST/"
echo "== data.mdb $(du -h $P/unit_pdb.lmdb/data.mdb | cut -f1) $(date +%T)"
rsync -aR -W --partial --progress -e "$SSH" ./$P/unit_pdb.lmdb/data.mdb "$REMOTE:$DEST/" | tail -2
echo "== verify: every file, same size on both ends $(date +%T)"
find $P -type f ! -name lock.mdb -printf '%p %s\n' | LC_ALL=C sort > /tmp/unit_local.$SLURM_JOB_ID
$SSH "$REMOTE" "cd $DEST && find $P -type f ! -name lock.mdb -printf '%p %s\n' | LC_ALL=C sort" > /tmp/unit_remote.$SLURM_JOB_ID
diff /tmp/unit_local.$SLURM_JOB_ID /tmp/unit_remote.$SLURM_JOB_ID \
  && echo "SIZES OK: $(wc -l < /tmp/unit_local.$SLURM_JOB_ID) files, $(awk '{s+=$2}END{printf "%.1f GB", s/1e9}' /tmp/unit_local.$SLURM_JOB_ID)"
echo "== md5 $(date +%T)"
for f in manifest.tsv manifest_full.tsv split.tsv report.md split_summary.md unit_pdb.lmdb.meta.json unit_pdb.lmdb.index.tsv unit_pdb.lmdb/data.mdb; do
  l=$(md5sum $P/$f | cut -d' ' -f1); r=$($SSH "$REMOTE" "md5sum $DEST/$P/$f" | cut -d' ' -f1)
  [ "$l" = "$r" ] && echo "md5 ok $f" || { echo "MD5 MISMATCH $f"; exit 1; }
done
echo "VERIFY OK $(date +%T)"
$SSH "$REMOTE" "du -sh $DEST/$P; df -h $DEST | tail -1"

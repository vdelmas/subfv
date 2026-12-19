#!/bin/bash
#SBATCH -p imb,imb-resources
#SBATCH -n 64
#SBATCH --mincpus=4
#SBATCH --mem-per-cpu=3G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=bigmem01,n[024,035,054,076,095,098-099,103-104,112,158,166-167,181-183,231-235,284,286,290,292]
# Suite NS finale (maillage .cgns) : --export=OLD (dossier du run precedent), N (numero de la suite). Se re-enchaine tant que pas de NaN et pas de STOP.
set -u
module purge; module load gcc/11.2.0 lapack mpi blas hdf5/1.14.4/openmpi_5.0.2/gcc_11.2.0
ulimit -s unlimited
BASE=${OLD%_r[0-9]*}; R=${BASE}_r$N
[ -e $BASE.STOP ] && { echo "STOP present"; exit 0; }
NAN=$(grep -aci nan $OLD/log.txt)
[ "$NAN" -gt 0 ] && { echo "NaN dans $OLD ($NAN lignes) : pas de suite"; exit 1; }
# derniere sortie complete : 64 rangs, chaque fichier termine par </VTKFile>
KS=$(cd $OLD; ls | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p" | sort -n | while read k; do [ $(ls [0-9]*_output_$k.vtu 2>/dev/null | wc -l) -ge 64 ] && [ $(for f in [0-9]*_output_$k.vtu; do tail -c 20 $f | grep -c VTKFile; done | grep -c 1) -ge 64 ] && echo $k; done)
K=$(echo "$KS" | tail -1)
[ -z "$K" ] && { echo "aucune sortie complete dans $OLD"; exit 1; }
mkdir -p $R && cd $R || exit 1
B=$(awk '{print $2}' $OLD/bin.md5); md5sum $B > bin.md5
ln -sf $(readlink -f $OLD/*.cgns) .
for i in $(seq 0 63); do cp $OLD/${i}_output_$K.vtu ${i}_output_-1.vtu; done
sed -e "s/^  restart_file=.*/  restart_file='output_-1.vtu',/" -e "s/^  init_uniform=.*/  init_uniform=.false.,/" -e "s/^  init_restart=.*/  init_restart=.true.,/" $OLD/input_data.f > input_data.f
echo "$(date) suite de $OLD sortie $K -> $R" | tee -a $BASE.chain
# successeur pre-soumis (couvre la limite de temps)
# relais soumis depuis le login (soumis depuis un job : NumNodes=-1, limite 1 jour)
# env -i HOME=$HOME USER=$USER bash -lc "sbatch -J $SLURM_JOB_NAME -o ${BASE}_r$((N+1)).out --dependency=afterany:$SLURM_JOB_ID --export=ALL,OLD=$R,N=$((N+1)) /scratch/vdelmas/ns_final/cont.sbatch"
( while :; do sleep 1800; ls | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p" | sort -n | head -n -4 | while read k; do rm -f *_output_$k.vtu output_$k.pvtu; done; done ) &
export LD_LIBRARY_PATH=/gpfs/home/vdelmas/opt/openblas/lib:/gpfs/home/vdelmas/opt/cgns/lib:$LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1
mpirun --bind-to none -np 64 -x LD_LIBRARY_PATH -x OPENBLAS_NUM_THREADS $B input_data.f > log.txt 2>&1; echo "$(date) rc=$?"

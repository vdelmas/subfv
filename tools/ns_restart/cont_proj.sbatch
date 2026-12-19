#!/bin/bash
#SBATCH -p imb,imb-resources
#SBATCH -n 32
#SBATCH --mincpus=4
#SBATCH --mem-per-cpu=3G
#SBATCH -t 1-00:00:00
#SBATCH --exclude=bigmem01,n[024,035,054,076,095,098-099,103-104,112,158,166-167,181-183,231-235,284,286,290,292]
# Suite NS robuste au decoupage : passage a 0 it + projection au centre le plus proche (tools/proj.py) dans la meme allocation, puis NS.
set -u
module purge; module load gcc/11.2.0 lapack mpi blas hdf5/1.14.4/openmpi_5.0.2/gcc_11.2.0
ulimit -s unlimited
F=/scratch/vdelmas/ns_final
BASE=${OLD%_r[0-9]*}; R=${BASE}_r$N
[ -e $BASE.STOP ] && { echo "STOP present"; exit 0; }
NAN=$(grep -aci nan $OLD/log.txt)
[ "$NAN" -gt 0 ] && { echo "NaN dans $OLD ($NAN lignes) : pas de suite"; exit 1; }
KS=$(cd $OLD; ls | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p" | sort -n | while read k; do [ $(ls [0-9]*_output_$k.vtu 2>/dev/null | wc -l) -ge 32 ] && [ $(for f in [0-9]*_output_$k.vtu; do tail -c 20 $f | grep -c VTKFile; done | grep -c 1) -ge 32 ] && echo $k; done)
K=$(echo "$KS" | tail -1)
[ -z "$K" ] && { echo "aucune sortie complete dans $OLD"; exit 1; }
mkdir -p $R/src $R/tgt && cd $R || exit 1
B=$(awk '{print $2}' $OLD/bin.md5); md5sum $B > bin.md5
export LD_LIBRARY_PATH=/gpfs/home/vdelmas/opt/openblas/lib:/gpfs/home/vdelmas/opt/cgns/lib:$LD_LIBRARY_PATH OPENBLAS_NUM_THREADS=1
for i in $(seq 0 31); do ln -sf $OLD/${i}_output_$K.vtu src/${i}_output_-1.vtu; done
# 1) ordre cible des mailles pour CETTE allocation
cd tgt; ln -sf $(readlink -f $OLD/*.cgns) .
sed -e "s/^  n_max_iter=.*/  n_max_iter=0/" -e "s/^  init_uniform=.*/  init_uniform=.true.,/" -e "s/^  init_restart=.*/  init_restart=.false.,/" $OLD/input_data.f > input_data.f
mpirun --bind-to none -np 32 -x LD_LIBRARY_PATH -x OPENBLAS_NUM_THREADS $B input_data.f > log.txt 2>&1
n=$(ls [0-9]*_output_-1.vtu 2>/dev/null | wc -l); [ "$n" -ne 32 ] && { echo "cible : $n fichiers au lieu de 32"; exit 1; }
cd $R; module load python/3.12
python3 $F/tools/proj.py $R/src $R/tgt $R > proj.log 2>&1 || { echo "projection echouee"; cat proj.log; exit 1; }
cat proj.log; module unload python/3.12
grep -q "max 0.00 ;" proj.log || { echo "projection non exacte (centres differents) : arret"; exit 1; }
n=$(ls [0-9]*_proj_wobl.vtu | wc -l); [ "$n" -ne 32 ] && { echo "projection : $n fichiers au lieu de 32"; exit 1; }
rm -f tgt/[0-9]*_output_*.vtu tgt/[0-9]*_coeffs_*.vtu
# 2) NS depuis la projection
ln -sf $(readlink -f $OLD/*.cgns) .
sed -e "s/^  restart_file=.*/  restart_file='proj_wobl.vtu',/" -e "s/^  init_uniform=.*/  init_uniform=.false.,/" -e "s/^  init_restart=.*/  init_restart=.true.,/" $OLD/input_data.f > input_data.f
echo "$(date) suite (projection) de $OLD sortie $K -> $R" | tee -a $BASE.chain
( while :; do sleep 1800; ls | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p" | sort -n | head -n -4 | while read k; do rm -f *_output_$k.vtu output_$k.pvtu; done; done ) &
mpirun --bind-to none -np 32 -x LD_LIBRARY_PATH -x OPENBLAS_NUM_THREADS $B input_data.f > log.txt 2>&1; echo "$(date) rc=$?"

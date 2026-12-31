#!/bin/bash
# une passe : soumet recirc pour chaque sortie complete (64 coeffs + 64 output) de run_r7.. pas encore traitee ; it = base du relais + 200 k
# base du relais : lien src/0_output_-1.vtu (reprise projetee) sinon ligne "suite de" de run.chain ; arret net si aucune des deux
cd /scratch/vdelmas/ns_final/PREX2/recirc; touch done.txt; P=/scratch/vdelmas/ns_final/PREX2; base=2000; n=7
while [ -d $P/run_r$n ]; do R=$P/run_r$n
  if [ $n -gt 7 ]; then
    L=$(readlink $R/src/0_output_-1.vtu 2>/dev/null)
    if [ -n "$L" ]; then prev=$(dirname $L); K=$(basename $L | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p")
    else L=$(grep -a "suite de .* -> $R\$" $P/run.chain | tail -1); prev=$(echo "$L" | awk '{print $9}'); K=$(echo "$L" | awk '{print $11}'); fi
    [ "$prev" = "$P/run_r$((n-1))" ] && [ -n "$K" ] || { echo "ERREUR base de $R inconnue (prev=$prev K=$K) : arret"; exit 1; }
    base=$((base+200*K))
  fi
  for k in $(ls $R | sed -n "s/^0_output_\([0-9]*\)\.vtu$/\1/p" | sort -n); do
    [ $k -ge 1 ] || continue; it=$((base+200*k)); grep -qx "$it" done.txt && continue
    [ $(ls $R/*_coeffs_$k.vtu 2>/dev/null | wc -l) -ge 64 ] && [ $(for f in $R/*_output_$k.vtu; do tail -c 20 $f | grep -c VTKFile; done | grep -c 1) -ge 64 ] || continue
    sbatch -Q --export=ALL,D=$R,K=$k,T=it$it recirc.sbatch && echo $it >> done.txt && echo "soumis it$it ($R sortie $k)"
  done
  n=$((n+1))
done

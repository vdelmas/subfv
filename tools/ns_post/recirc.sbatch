#!/bin/bash
#SBATCH -p imb,imb-resources
#SBATCH -n 1 -c 16 --mem=64G -t 01:00:00 -J recirc
#SBATCH --exclude=n341
# usage : sbatch --export=ALL,D=<run>,K=<k>,T=<tag> recirc.sbatch
cd /scratch/vdelmas/ns_final/PREX2/recirc
$HOME/ParaView-6.1.0-MPI-Linux-Python3.12-x86_64/bin/pvpython recirc.py $D $K $T 2>&1 | grep -a -v -i warn | tee -a recirc_hist.txt

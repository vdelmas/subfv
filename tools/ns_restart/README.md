# Reprises et contrôles des calculs NS sur Curta

Copies des outils de `/scratch/vdelmas/ns_final/` (Curta), utilisés pour les calculs ARD2, PRE-X2 et DE (décembre 2026).
Chemins `/scratch/vdelmas/...` codés en dur : à adapter.

## Reprise
- `proj.py <src_dir> <tgt_dir> <out_dir>` : injection au centre de maille le plus proche d'une sortie (fichiers `<r>_output_-1.vtu` de `src_dir`)
  vers l'ordre des mailles d'un passage à 0 itération (`tgt_dir`) ; écrit `<r>_proj_wobl.vtu` lus par `restart_from_vtu_file`.
  Sur le même maillage l'injection est exacte (`distance au centre ... max 0.00`).
- `cont_proj.sbatch` / `cont_proj64.sbatch` (32 / 64 rangs) : relais robuste au découpage. Dans une même allocation :
  passage à 0 it, `proj.py`, contrôle bloquant de l'exactitude, puis NS. Usage :
  `sbatch --export=ALL,OLD=<run précédent>,N=<numéro du relais> cont_proj.sbatch`.
  Nécessaire car la reprise classique relit chaque fichier dans l'ordre local des mailles et suppose le même découpage ParMETIS.
- `cont.sbatch` / `cont64.sbatch` : ancien relais (reprise classique), gardé pour référence.
- `proj_p1.py`, `proj_p1_cgns.py`, `proj_p1_chunk.py` : projection P1 d'une solution sur un AUTRE maillage (paroi : u=0, T=Tw),
  géométrie source lue dans le `.cgns` (découpage en tétraèdres conforme).

## Contrôles
- `h1.py` : hauteur de la première maille sur chaque face de paroi.
- `firstlayer.py`, `firstlayer_prep.py` : T-Tw et gradient pariétal des mailles de première couche.
- `slice_y0.py` : coupe y=0 (p, T, Mach) d'une sortie multi-rangs.

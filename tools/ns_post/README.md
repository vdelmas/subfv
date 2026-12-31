# Extractions de paroi et de volume des calculs NS (pvbatch / pvpython)

Copies de `/scratch/vdelmas/ard/surf/` et `/scratch/vdelmas/ns_final/PREX2/recirc/` (Curta). Chemins codés en dur : à adapter.

- `surfcut.py <coeffs.pvtu> <ARD|PREX> <tag> <rhoinf> <vinf> [nomap]` : coupes de paroi Cp / q (ARD : y=0, abscisse s ; PREX : y=0 et y=0,3 m).
- `surfmap.py`, `surfzoom.py` : cartes de paroi Cp / q (palette inferno, `QMAX` en W/m2), zoom sur les volets du PRE-X.
- `decut_ns.py <coeffs.pvtu> <out.dat>` : coupe y=0 du double ellipsoïde (x z Cp q) et statistiques de paroi.
- `qmoy.py`, `qneg.py` : flux moyen par zone, localisation des faces à q<0.
- `recirc.py`, `recirc.sbatch`, `recirc_pass.sh` : recherche de recirculation à la charnière des volets du PRE-X, une passe par sortie
  complète ; `recirc_pass.sh` lit la base de chaque relais dans le lien `src/0_output_-1.vtu` (reprise projetée) ou dans `run.chain`.
- `de_sep2.py <output.pvtu> <coeffs.pvtu>` : décollement à la jonction canopée–fuselage du double ellipsoïde (plan y=0, distance exacte à la paroi).

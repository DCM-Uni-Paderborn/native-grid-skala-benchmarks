# Molecular-crystal basis, counterpoise and timing controls

Run `python3 -B scripts/crystal_controls.py` from the repository root to regenerate
[results.json](results.json) from converged single-point outputs. Energies are
in kJ/mol per molecule (per dimer for S22), except for water total energies in
hartree. The table reproduction script also exports the revised Table 3.

| Comparison | Cases and definition |
| --- | --- |
| Table 3 and ESI Table S8 | Six `*-ccgrb-q-*` inputs and outputs, one crystal and one gas calculation per substance. The TZV2P-GTH baseline is already in `benchmarks/X23-mini/results/validated/gapwxc-gth`. All use the same GTH potentials. The lattice energy is the crystal energy per molecule minus the gas energy. The signed error is this value minus DMC. Each basis shift is ccGRB-Q minus TZV2P-GTH, not an error against DMC. |
| Additional CO2 bases | `co2-tz-*` and `co2-qz-*` are the CPU controls with TZV2P-GTH and QZV3P-GTH. For the warm start, run `co2-qz-pbe-seed` before `co2-qz-molecule-from-pbe`. |
| ESI Sec. S6, S22 water dimer | `dimer-*`: five legs for each AE basis, plus one distant-ghost check. The frozen-monomer energies use either their own basis or the full dimer basis. The S22B reference is -4.989 kcal/mol. |
| ESI Sec. S6, ice | `ice-*-5z`: Ih, VII and the isolated water reference with [cc-pV5Z on H and O](BASIS_cc-pV5Z_HO). The two smaller bases and all thirteen phases are in `benchmarks/DMC-ICE13/basis-controls`. VII minus Ih cancels the gas reference. |
| ESI Table S14 | Two `timing-*` runs per functional on four CPU cores. Reported time is the arithmetic mean of the two total CP2K wall times, not just SCF time. HSE06 uses resolution of the identity with the large auxiliary basis. |

For reruns use the CP2K revision printed in each output, its data files and
the native model file `skala-1.1-rev1.fun` selected with `GAUXC_SKALA_MODEL`.
The [literature extract](ice-literature.json) supplies the three ICE13
comparators from Table II of [Della Pia et al.](https://doi.org/10.1063/5.0102645).
Run from each case
directory to preserve relative input paths. The [counterpoise patch](counterpoise.patch)
applies to CP2K revision `37aedacbb3`: it keeps the ghost basis functions but
excludes the ghost centres from the native Skala grid and atomic descriptors.
The archived fragment output records the number of physical centres and grid rows.
Cluster paths, account and host banners were omitted from the new logs.

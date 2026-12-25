# Changelog

History: versions 1.5 to 1.9 (April 2026) are kept in `old/`. All of them use the
same MTA equations as 2.0.

| Version | Main change |
|---------|-------------|
| 1.5 to 1.7 | All thresholds, donors and acceptors are set in `INPUT.cfg`; several Gaussian jobs at a time (`njob`); options `chk` and `frq`; dipole moments; atom labels follow the `.gjf` order |
| 1.8 to 1.9 | Code rewritten with clearer names and comments; monomer pairs are always written in the same order (`M1M2`, not `M2M1`) |
| 2.0 | Current version, described below |

## 2.0

The code was reorganised. Energies, tables and file names are unchanged from
v1.8, and logs from v1.7 and v1.8 can be read with `mode = cal`.

Fixed:

- CCSD and CCSD(T) logs stopped the program with a conversion error.
- Double-hybrid functionals: the energy now includes the PT2 part.
- Clusters of two monomers stopped the program, because the overlap fragment
  has no atoms.
- Atom labels of the monomers in the coordinate section now follow the `.gjf`
  order, as in the hydrogen bond table.
- Fragment inputs are rewritten in `gen` and `run` mode. Old files with a
  different level of theory were kept before.
- An unknown `mode` is an error. It was treated as `gen` before.
- Thresholds set to 0 are no longer replaced by the default value.
- The MTA sum and error are shown as pending until all energies are available.
- Citation of New J. Chem. 2022, 46, 2368: S. P. Shrivastava was missing from the
  authors.

Added:

- Warning, also in the summary, when a log has another geometry than the `.xyz` file.
- Warning when a log was run at another level of theory than `INPUT.cfg`.
- Warning when `neigh_H_cutoff` is shorter than `hb_distance_max`.
- Note in the summary when several hydrogen bonds connect the same two monomers.
- `xyz_file` accepts paths such as `structures/F1O2.xyz`.
- Examples F1N2 and O2S2 in `example/`.
- `--version` option and tests.
- User manual (`manual/iHBEQuant_manual.pdf`).
- All MTA papers in the citation list, new logo and workflow figure.

Changed:

- `cal` mode no longer writes input files.
- The F1O2 example is in `example/`, the logo and workflow figure in `figures/`.

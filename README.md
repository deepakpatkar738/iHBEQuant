<p align="center">
  <img src="figures/iHBEQuant_logo.png" alt="iHBEQuant, Individual Hydrogen Bond Energy Quantifier" width="360"/>
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Version-2.0-orange" alt="Version 2.0">
  <a href="https://www.python.org/"><img src="https://img.shields.io/badge/Python-3.6%2B-blue" alt="Python 3.6+"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-yellow" alt="License: MIT"></a>
</p>

iHBEQuant calculates the energy of each individual hydrogen bond in a molecular cluster with the molecular tailoring approach (MTA). From one optimized geometry it finds the molecules and the hydrogen bonds, writes the Gaussian 16 inputs, runs them if you wish, and combines the energies.

For every hydrogen bond it gives, in kcal/mol:

| Energy | Symbol | Meaning |
|--------|--------|---------|
| MTA | $E_\text{HB}^\text{MTA}$ | strength of the bond when the hydrogen bond network is present |
| Dimer | $E_\text{HB}^\text{Dimer}$ | strength of the same bond when the network is not present, only its two molecules |
| Cooperativity | $E_\text{HB}^\text{Coop}$ | the difference: what the network adds to the bond, or takes from it |

**Contents:** [Installation](#installation) · [Your own cluster](#your-own-cluster) · [Workflow](#workflow) · [Method](#method) · [Input file](#input-file) · [Output](#output) · [Before you trust the numbers](#before-you-trust-the-numbers) · [Citations](#citations)

The [user manual](manual/iHBEQuant_manual.pdf) (PDF, 7 pages) has the algorithm chart, a worked example and a list of messages.

## Installation

You need Python 3.6 or newer; no other packages are used. Gaussian 16 (`g16`) is needed only to run the calculations.

```bash
git clone https://github.com/deepakpatkar738/iHBEQuant.git
cd iHBEQuant/example
python ../iHBEQuant.py
```

This runs the F1O2 example (two water molecules and one HF) from finished Gaussian logs, so Gaussian is not needed. The table should show:

| | D–H···A | MTA | Dimer | Coop |
|---|---|---:|---:|---:|
| HB1 | O1–H3···F7 | 6.309 | 3.418 | 2.891 |
| HB2 | O4–H5···O1 | 7.623 | 4.732 | 2.891 |
| HB3 | F7–H8···O4 | 11.740 | 8.850 | 2.890 |

Two more finished examples are in the same folder:

| Example | Cluster | What it shows | Command |
|---------|---------|---------------|---------|
| F1N2 | ring of one HF and two NH<sub>3</sub> | a strong F–H···N bond (16.292) beside weak N–H···F (5.048) and N–H···N (5.258) bonds | `python ../iHBEQuant.py -c F1N2.cfg` |
| O2S2 | ring of two H<sub>2</sub>O and two H<sub>2</sub>S | four different bonds, O–H···O, O–H···S, S–H···O and S–H···S, each with its own cooperativity; the longer bonds to sulfur need `hb_distance_max = 3.0` | `python ../iHBEQuant.py -c O2S2.cfg` |

Energies are MTA energies in kcal/mol.

## Your own cluster

1. Put the optimized geometry, for example `cluster.xyz`, and `INPUT.cfg` in one folder.
2. In `INPUT.cfg`, set `xyz_file`, `method`, `basis`, `charge` and `multiplicity`.
3. Choose the `mode`:

   | Mode | What it does |
   |------|--------------|
   | `gen` | writes the Gaussian inputs and stops; no job is started |
   | `run` | writes the inputs, runs the jobs that have no finished log, and computes the energies |
   | `cal` | reads finished logs and computes the energies; writes no inputs and starts no jobs |

4. Run the program from that folder:

   ```bash
   python /path/to/iHBEQuant.py
   ```

5. Check that the number of monomers and hydrogen bonds is what you expect.
6. After `gen`, submit the `.gjf` files through your queue and keep the `.log` files beside them. Then set `mode = cal` and run the program again.

The results are in `cluster/cluster_summary.txt`.

Options: `-c FILE` uses another configuration file, `-v` also prints the energies as they are computed, and `--version` prints the version.

## Workflow

Shown for the F1O2 example at MP2/aug-cc-pVTZ:

<p align="center">
  <img src="figures/iHBEQuant_workflow.svg" alt="The seven steps of iHBEQuant, from the xyz file to the summary" width="800"/>
</p>

A cluster of $N > 2$ molecules with $P$ hydrogen-bonded pairs needs $1 + 2N + 2P$ single points.

## Method

For a hydrogen bond between monomers M<sub>i</sub> and M<sub>j</sub> of the parent cluster M:

$$E_\text{HB}^\text{MTA} = E_{\text{frag},i} + E_{\text{frag},j} - E_{\text{frag},ij} - E_\text{M}$$

$$E_\text{HB}^\text{Dimer} = E_{\text{mono},i} + E_{\text{mono},j} - E_{\text{dimer},ij}$$

$$E_\text{HB}^\text{Coop} = E_\text{HB}^\text{MTA} - E_\text{HB}^\text{Dimer}$$

| Symbol | File for M1 and M2 | Structure |
|--------|------|-----------|
| $E_\text{M}$ | `cluster_M.gjf` | parent cluster |
| $E_{\text{mono},i}$ | `cluster_mono_M1.gjf` | one monomer |
| $E_{\text{frag},i}$ | `cluster_frag_M1.gjf` | parent cluster without M<sub>i</sub> |
| $E_{\text{frag},ij}$ | `cluster_frag_M1M2.gjf` | parent cluster without M<sub>i</sub> and M<sub>j</sub> |
| $E_{\text{dimer},ij}$ | `cluster_dimer_M1M2.gjf` | dimer (pair) of M<sub>i</sub> and M<sub>j</sub> |

The dimer energy is the usual supramolecular approach. A positive cooperativity means that the network strengthens the bond, and a negative value that it weakens it. All molecules keep their cluster geometry, and no counterpoise correction is made.

The binding energy (BE) of the parent cluster is compared with the sum of the MTA energies:

$$E_\text{BE} = \left\lvert E_\text{M} - \sum_k E_{\text{mono},k} \right\rvert \qquad \text{MTA error} = \left\lvert E_\text{BE} - \sum E_\text{HB}^\text{MTA} \right\rvert$$

The method was introduced for water clusters by Ahirwar, Gadre and Deshmukh, *J. Phys. Chem. A* **2020**, *124*, 6699–6706 ([DOI](https://doi.org/10.1021/acs.jpca.0c05631)).

## Input file

Everything after a `#` in `INPUT.cfg` is a comment.

| Section | Key | Meaning | If missing |
|---------|-----|---------|------------|
| `[SYSTEM]` | `xyz_file` | one file, or a list such as `[a.xyz b.xyz]` | error |
| | `nproc`, `mem` | processors and memory for each Gaussian job | 8, 4GB |
| | `chk` | `Y`: make `.fchk` files for all jobs; `N`: only for the parent cluster | N |
| `[THEORY]` | `method`, `basis` | in Gaussian notation | B3LYP, 6-311+G(d,p) |
| | `keywords` | extra words for the route line, such as `scf=tight` | none |
| | `frq` | `Y`: add `freq` for the parent cluster | N |
| | `charge`, `multiplicity` | used for every job | 0, 1 |
| `[THRESHOLDS]` | `covtol_cutoff` | tolerance for a covalent bond, in Å | 0.5 |
| | `HB_acceptor` | elements allowed as acceptor | F, O, N, S |
| | `HB_donor` | elements allowed as donor | F, O, N, S, C, Cl |
| | `neigh_H_cutoff` | search radius around H, in Å | 2.5 |
| | `hb_distance_min`, `hb_distance_max` | limits for the H···A distance, in Å | 1.2, 2.5 |
| | `hb_angle_min`, `hb_angle_max` | limits for the D–H···A angle, in degrees | 100, 180 |
| `[RUN]` | `mode` | `gen`, `run` or `cal` | gen |
| | `njob` | Gaussian jobs at the same time, for `run` | 1 |

A `run` uses up to `nproc` × `njob` processors.

If the monomers or hydrogen bonds are not what you expect:

| Problem | What to change |
|---------|----------------|
| Two molecules are counted as one | decrease `covtol_cutoff`, for example to 0.3 for short, strong bonds |
| One molecule is split into two | increase `covtol_cutoff` |
| A hydrogen bond is missing | increase `hb_distance_max` or decrease `hb_angle_min` |
| A contact beyond 2.5 Å is missing | increase `neigh_H_cutoff` as well |
| Too many weak contacts | decrease `hb_distance_max` or increase `hb_angle_min` |

## Output

All files go to a folder named after the `.xyz` file. `*_summary.txt` contains:

1. the settings, the binding energy, the sum of the MTA energies and the MTA error
2. one line for each hydrogen bond, with its geometry and the three energies
3. the energies in hartree behind each hydrogen bond
4. the coordinates and dipole moments of all structures

Atom labels such as O4 follow the atom order of the `.gjf` files, which can differ from the order in your `.xyz` file. Energies that still need a log are shown as `pending`.

## Before you trust the numbers

**Finished logs are reused.** If a log has another geometry, method or basis than your input, the program prints a warning but still uses its energy. Delete that log and run the job again. Changes of `keywords`, `charge` or `multiplicity` are not detected; after such a change, use a new file name or delete the old logs.

**Do not start `run` while the same jobs are still running.** An unfinished log counts as missing, so the job would be started again and its log overwritten.

**`gen` and `run` rewrite the `.gjf` files.** Inputs that you corrected by hand are lost; use `cal` after such changes.

**Ions and radicals.** Charge and multiplicity are the same for every job. Such clusters need inputs corrected by hand.

**Two hydrogen bonds between the same two molecules** cannot be separated. Both get the energy of the whole pair, which then enters the MTA sum twice. The summary prints a note.

**Intramolecular hydrogen bonds** are not considered.

**The MTA error is not zero in a cooperative cluster,** because the same many-body energy is part of several bonds. For F1O2 it is 5.781 kcal/mol, twice the three-body energy.

**Energies** are read for HF and DFT, double hybrids, MP2, CCSD and CCSD(T). For any other method, compare one energy in the summary with its log.

**Covalent radii** are included for H, C, N, O, F, Si, P, S and Cl; other elements get 0.90 Å. Check the monomers carefully if your cluster has other elements.

## Tests

From the main folder, without Gaussian:

```bash
python -m unittest discover tests
```

Changes between versions are listed in the [changelog](CHANGELOG.md).

## Citations

If you use iHBEQuant in published work, please cite:

1. Ahirwar, M. B.; Patkar, D.; Yadav, I.; Deshmukh, M. M. Appraisal of individual hydrogen bond strengths and cooperativity in ammonia clusters via molecular tailoring approach. *Phys. Chem. Chem. Phys.* **2021**, *23*, 17224–17231. [DOI](https://doi.org/10.1039/D1CP02839A)
2. Patkar, D.; Ahirwar, M. B.; Gadre, S. R.; Deshmukh, M. M. Unusually large hydrogen-bond cooperativity in hydrogen fluoride clusters, (HF)<sub>n</sub>, n = 3 to 8, revealed by the molecular tailoring approach. *J. Phys. Chem. A* **2021**, *125*, 8836–8845. [DOI](https://doi.org/10.1021/acs.jpca.1c06478)
3. Patkar, D.; Ahirwar, M. B.; Shrivastava, S. P.; Deshmukh, M. M. Assessment of hydrogen bond strengths and cooperativity in self- and cross-associating cyclic (HF)<sub>m</sub>(H<sub>2</sub>O)<sub>n</sub> (m + n = 2 to 8) clusters. *New J. Chem.* **2022**, *46*, 2368–2379. [DOI](https://doi.org/10.1039/D1NJ05431G)
4. Patkar, D.; Ahirwar, M. B.; Deshmukh, M. M. Energetic ordering of hydrogen bond strengths in methanol–water clusters: insights via molecular tailoring approach. *ChemPhysChem* **2022**, *23*, e202200143. [DOI](https://doi.org/10.1002/cphc.202200143)
5. Patkar, D.; Ahirwar, M. B.; Deshmukh, M. M. A tug of war between the self- and cross-associating hydrogen bonds in neutral ammonia–water clusters: energetic insights by molecular tailoring approach. *ChemPhysChem* **2022**, *23*, e202200476. [DOI](https://doi.org/10.1002/cphc.202200476)
6. Ismail, T. M.; Patkar, D.; Sajith, P. K.; Deshmukh, M. M. Interplay of hydrogen, pnicogen, and chalcogen bonding in X(H<sub>2</sub>O)<sub>n=1–5</sub> (X = NO, NO<sup>+</sup>, and NO<sup>−</sup>) complexes: energetics insights via molecular tailoring approach. *J. Phys. Chem. A* **2023**, *127*, 10360–10374. [DOI](https://doi.org/10.1021/acs.jpca.3c04181)
7. Ismail, T. M.; Patkar, D.; Sajith, P. K.; Deshmukh, M. M. Hydrogen bond strengths in microhydrated clusters of HNO and HONO: energetic insights via molecular tailoring approach. *New J. Chem.* **2024**, *48*, 11591–11605. [DOI](https://doi.org/10.1039/D4NJ02163K)
8. Patkar, D. From weak to functional: network cooperativity effects in cyclic neutral (HF)<sub>m</sub>(NH<sub>3</sub>)<sub>n</sub> hydrogen-bonded clusters. *Phys. Chem. Chem. Phys.* **2026**, *28*, 25990–26000. [DOI](https://doi.org/10.1039/d6cp02870e)

Preprints:

9. Patkar, D. How water content and branching shape the cooperativity of individual hydrogen bonds: from pure H<sub>2</sub>S to mixed H<sub>2</sub>O–H<sub>2</sub>S clusters. *ChemRxiv* **2026**. [DOI](https://doi.org/10.26434/chemrxiv-2025-gwdd6/v2)
10. Patkar, D. HF···H<sub>2</sub>S hydrogen-bonded clusters as a model for probing subtle cooperative effects. *ChemRxiv* **2026**. [DOI](https://doi.org/10.26434/chemrxiv.15010862/v1)
11. Patkar, D. Donor and acceptor branching suppresses hydrogen-bond cooperativity in mixed (NH<sub>3</sub>)<sub>m</sub>(H<sub>2</sub>S)<sub>n</sub> clusters. *ChemRxiv* **2026**. [DOI](https://doi.org/10.26434/chemrxiv.15012364/v1)

## Author and license

Deepak Patkar. For questions and bug reports, please open a [GitHub issue](https://github.com/deepakpatkar738/iHBEQuant/issues).

Distributed under the [MIT License](LICENSE).

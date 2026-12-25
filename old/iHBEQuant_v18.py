#!/usr/bin/env python3
"""
iHBEQuant.py - Individual Hydrogen Bond Energy Quantifier
Version: 1.5
Author : Deepak Patkar

MTA fragmentation (inclusion-exclusion principle):
  E_HB^MTA   = [E(Fi) + E(Fj) - E(Fij)] - E(M)
  E_HB^Dimer = E(Mi) + E(Mj) - E(Mi...Mj)
  E_HB^Coop  = E_HB^MTA - E_HB^Dimer

All thresholds are read from INPUT.cfg:
  covtol_cutoff, HB_acceptor, HB_donor, neigh_H_cutoff,
  hb_distance_min, hb_distance_max, hb_angle_min, hb_angle_max
"""

import os, sys, math, shutil, configparser, argparse, re, subprocess
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed

G16    = "g16"
H2KCAL = 627.5094740631

LOGO = r"""
+---------------------------------------------------------------------------------------+
|                                                                                       |
|        _   ____  ____  ______   ________    ___                              _        |
|       (_) |_   ||   _||_   _ \ |_   __  | .'   `.                           / |_      |
|       __    | |__| |    | |_) |  | |_ \_|/  .-.  \  __   _   ,--.   _ .--. `| |-'     |
|      [  |   |  __  |    |  __'.  |  _| _ | |   | | [  | | | `'_\ : [ `.-. | | |       |
|       | |  _| |  | |_  _| |__) |_| |__/ |\  `-'  \_ | \_/ |,// | |, | | | | | |,      |
|      [___]|____||____||_______/|________| `.___.\__|'.__.'_/\'-;__/[___||__]\__/      |
|                                                                                       |
|      iHBEQuant : Individual Hydrogen Bond Energy Quantifier | version 1.7             |
|      Author    : Deepak Patkar                              | last update 2026        |
+---------------------------------------------------------------------------------------+
|  Cite us:                                                                             |
|  1. Patkar D; Ahirwar MB; Deshmukh MM ChemPhysChem 2022, 23, e202200476.              |
|  2. Patkar D; Ahirwar MB; Deshmukh MM ChemPhysChem 2022, 23, e202200143.              |
|  3. Patkar D; Ahirwar MB; Deshmukh MM New J. Chem. 2022, 46, 2368-2379.               |
+---------------------------------------------------------------------------------------+
"""

# ============================================================
# Config loader
# ============================================================
def load_config(path):
    if not os.path.isfile(path):
        sys.exit(f"ERROR: config '{path}' not found.")

    with open(path, encoding="latin-1") as f:
        raw_lines = f.readlines()

    # Strip inline comments
    clean_lines = []
    for line in raw_lines:
        line = re.sub(r'\s*#.*', '', line).rstrip()
        if line:
            clean_lines.append(line)

    # Parse xyz_file list (supports bracket / multi-line syntax)
    xyz_list = []
    in_system = in_xyz = False
    bracket_depth = 0
    xyz_buffer = []

    for line in clean_lines:
        if line.startswith('[') and line.endswith(']'):
            in_system = (line.lower() == '[system]')
            in_xyz = False
            bracket_depth = 0
            continue
        if not in_system:
            continue
        if not in_xyz and line.startswith('xyz_file'):
            parts = line.split('=', 1)
            if len(parts) == 2:
                val = parts[1].strip()
                if val.startswith('['):
                    bracket_depth += 1
                    in_xyz = True
                    xyz_buffer = [val]
                else:
                    xyz_list = re.findall(r'[\w.-]+\.xyz', val)
                    break
        elif in_xyz:
            xyz_buffer.append(line)
            bracket_depth += line.count('[') - line.count(']')
            if bracket_depth == 0:
                xyz_list = re.findall(r'[\w.-]+\.xyz', ' '.join(xyz_buffer))
                break

    # Fallback: single-line without brackets
    if not xyz_list:
        for line in clean_lines:
            if line.startswith('xyz_file'):
                parts = line.split('=', 1)
                if len(parts) == 2:
                    xyz_list = re.findall(r'[\w.-]+\.xyz', parts[1])
                break

    # Replace xyz_file with dummy so configparser doesn't choke on it
    config_str = "\n".join(
        'xyz_file = dummy.xyz' if line.startswith('xyz_file') else line
        for line in clean_lines
    )
    c = configparser.ConfigParser()
    c.read_string(config_str)

    MODE_MAP = {"gen": "generate", "generate": "generate",
                "run": "run",      "submit":   "run",
                "cal": "calc",     "calc":     "calc"}

    # Threshold keys with old-name fallbacks for backward compatibility
    covtol = (c.getfloat("THRESHOLDS", "covtol_cutoff", fallback=None) or
              c.getfloat("THRESHOLDS", "cov_tol",       fallback=0.5))
    d_min  = (c.getfloat("THRESHOLDS", "hb_distance_min", fallback=None) or
              c.getfloat("THRESHOLDS", "hb_min_dist",     fallback=1.2))
    d_max  = (c.getfloat("THRESHOLDS", "hb_distance_max", fallback=None) or
              c.getfloat("THRESHOLDS", "hb_max_dist",     fallback=2.5))
    a_min  = (c.getfloat("THRESHOLDS", "hb_angle_min", fallback=None) or
              c.getfloat("THRESHOLDS", "hb_min_angle",  fallback=100.0))
    a_max  = (c.getfloat("THRESHOLDS", "hb_angle_max", fallback=None) or
              c.getfloat("THRESHOLDS", "hb_max_angle",  fallback=180.0))

    acceptor_str = c.get("THRESHOLDS", "HB_acceptor", fallback="F,O,N,S")
    donor_str    = c.get("THRESHOLDS", "HB_donor",    fallback="F,O,N,S,C,Cl")

    return {
        "xyz_list"      : xyz_list,
        "nproc"         : c.getint("SYSTEM", "nproc", fallback=8),
        "mem"           : c.get("SYSTEM", "mem",      fallback="4GB").strip(),
        "chk"           : c.get("SYSTEM", "chk",      fallback="N").strip().upper(),
        "method"        : c.get("THEORY", "method",   fallback="B3LYP").strip(),
        "basis"         : c.get("THEORY", "basis",    fallback="6-311+G(d,p)").strip(),
        "keywords"      : c.get("THEORY", "keywords", fallback="").strip(),
        "frq"           : c.get("THEORY", "frq",      fallback="N").strip().upper(),
        "charge"        : c.getint("THEORY", "charge",       fallback=0),
        "mult"          : c.getint("THEORY", "multiplicity", fallback=1),
        "covtol_cutoff" : covtol,
        "HB_acceptor"   : set(re.split(r'[,\s]+', acceptor_str.strip().upper())),
        "HB_donor"      : set(re.split(r'[,\s]+', donor_str.strip().upper())),
        "neigh_H_cutoff": c.getfloat("THRESHOLDS", "neigh_H_cutoff", fallback=2.5),
        "d_min"         : d_min,
        "d_max"         : d_max,
        "a_min"         : a_min,
        "a_max"         : a_max,
        "mode"          : MODE_MAP.get(c.get("RUN", "mode", fallback="gen").strip().lower(), "generate"),
        "njob"          : c.getint("RUN", "njob", fallback=1),
    }

# ============================================================
# Geometry helpers
# ============================================================
def load_xyz(path):
    """Read .xyz file and return list of atom dicts."""
    raw = open(path, encoding="utf-8").readlines()

    def parse_atom_lines(lines):
        atoms = []
        for line in lines:
            parts = line.split()
            if len(parts) < 4 or parts[0].lstrip("+-").replace(".", "").isdigit():
                continue
            try:
                x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
            except ValueError:
                continue
            sym = parts[0]
            atoms.append({"s": sym, "x": x, "y": y, "z": z,
                           "gjf": f"{sym:<4}{x:>14.8f}{y:>14.8f}{z:>14.8f}\n"})
        return atoms

    try:
        n = int(raw[0].strip())
        return parse_atom_lines(raw[2:2+n])
    except (ValueError, IndexError):
        return parse_atom_lines(raw)


def load_gjf_atoms(gjf_path):
    """Read atom coordinates from a Gaussian .gjf file."""
    if not os.path.isfile(gjf_path):
        sys.exit(f"ERROR: cannot read gjf '{gjf_path}' - file missing.")
    atoms = []
    blank_count = 0
    charge_mult_seen = False
    with open(gjf_path, encoding="utf-8") as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith('%') or stripped.startswith('#'):
                continue
            if stripped == '':
                blank_count += 1
                continue
            if blank_count >= 2 and not charge_mult_seen:
                parts = stripped.split()
                if len(parts) == 2 and all(p.lstrip('-').isdigit() for p in parts):
                    charge_mult_seen = True
                    continue
            if charge_mult_seen:
                parts = stripped.split()
                if len(parts) < 4:
                    break
                try:
                    x, y, z = float(parts[1]), float(parts[2]), float(parts[3])
                except ValueError:
                    break
                sym = parts[0]
                atoms.append({"s": sym, "x": x, "y": y, "z": z,
                              "gjf": f"{sym:<4}{x:>14.8f}{y:>14.8f}{z:>14.8f}\n"})
    if not atoms:
        sys.exit(f"ERROR: no atoms parsed from '{gjf_path}'.")
    return atoms


def atom_distance(a, b):
    return math.sqrt((a["x"]-b["x"])**2 + (a["y"]-b["y"])**2 + (a["z"]-b["z"])**2)


def atom_label(atom_idx, atoms):
    """Return label like 'N3' using 1-based index."""
    return f"{atoms[atom_idx]['s']}{atom_idx+1}"


def monomer_atom_label(monomer_idx, monomers, atoms):
    """Return dash-joined atom labels for all atoms in a monomer."""
    return "-".join(atom_label(a, atoms) for a in monomers[monomer_idx])


def are_covalently_bonded(atom_a, atom_b, cfg):
    """Return True if two atoms are within covalent bonding distance."""
    COV_RADII = {"H":0.23, "C":0.77, "N":0.75, "O":0.70, "F":0.71,
                 "S":1.05, "P":1.06, "CL":0.99, "SI":1.11}
    r_cov = sum(COV_RADII.get(a["s"].upper(), 0.90) for a in (atom_a, atom_b))
    return abs(atom_distance(atom_a, atom_b) - r_cov) <= cfg["covtol_cutoff"]


def compute_dha_angle(donor_atom, h_atom, acceptor_atom):
    """Return D-H...A angle in degrees."""
    v1 = [donor_atom["x"]-h_atom["x"], donor_atom["y"]-h_atom["y"], donor_atom["z"]-h_atom["z"]]
    v2 = [acceptor_atom["x"]-h_atom["x"], acceptor_atom["y"]-h_atom["y"], acceptor_atom["z"]-h_atom["z"]]
    dot = sum(a*b for a, b in zip(v1, v2))
    norm = lambda u: math.sqrt(sum(i*i for i in u))
    cos_angle = max(-1.0, min(1.0, dot / (norm(v1) * norm(v2) + 1e-12)))
    return math.degrees(math.acos(cos_angle))

# ============================================================
# Monomer and HB detection
# ============================================================
def find_monomers(atoms, cfg):
    """Detect covalently bonded monomers via flood-fill."""
    visited = set()
    monomers = []

    def collect_monomer(start):
        stack, monomer = [start], []
        while stack:
            i = stack.pop()
            if i in visited:
                continue
            visited.add(i)
            monomer.append(i)
            for j in range(len(atoms)):
                if j not in visited and are_covalently_bonded(atoms[i], atoms[j], cfg):
                    stack.append(j)
        return sorted(monomer)

    for i in range(len(atoms)):
        if i not in visited:
            monomers.append(collect_monomer(i))
    return monomers


def find_hbonds(atoms, monomers, cfg):
    """
    Detect all intermolecular hydrogen bonds D-H...A.
    Returns list of dicts with donor/H/acceptor indices, monomer indices, geometry.
    """
    atom_to_monomer = {atom_idx: mi for mi, m in enumerate(monomers) for atom_idx in m}
    acceptor_elements = cfg["HB_acceptor"]
    donor_elements    = cfg["HB_donor"]
    hbonds = []

    for h_idx in range(len(atoms)):
        if atoms[h_idx]["s"].upper() != "H":
            continue

        # Find heavy-atom donor covalently bonded to this H
        donor_idx = None
        for d in range(len(atoms)):
            if (d != h_idx
                    and atoms[d]["s"].upper() != "H"
                    and atoms[d]["s"].upper() in donor_elements
                    and are_covalently_bonded(atoms[h_idx], atoms[d], cfg)):
                donor_idx = d
                break
        if donor_idx is None:
            continue

        # Search for acceptor atoms on a different monomer
        for acc_idx in range(len(atoms)):
            if acc_idx in (h_idx, donor_idx):
                continue
            if atoms[acc_idx]["s"].upper() not in acceptor_elements:
                continue
            if atom_to_monomer[acc_idx] == atom_to_monomer[h_idx]:
                continue  # must be intermolecular

            ha_dist = atom_distance(atoms[h_idx], atoms[acc_idx])
            if ha_dist > cfg["neigh_H_cutoff"]:
                continue
            if not (cfg["d_min"] < ha_dist < cfg["d_max"]):
                continue

            angle = compute_dha_angle(atoms[donor_idx], atoms[h_idx], atoms[acc_idx])
            if not (cfg["a_min"] <= angle <= cfg["a_max"]):
                continue

            hbonds.append({
                "donor_idx"   : donor_idx,
                "h_idx"       : h_idx,
                "acceptor_idx": acc_idx,
                "donor_mono"  : atom_to_monomer[donor_idx],
                "acceptor_mono": atom_to_monomer[acc_idx],
                "dh_dist"     : round(atom_distance(atoms[donor_idx], atoms[h_idx]), 3),
                "ha_dist"     : round(ha_dist, 3),
                "angle"       : round(angle, 3),
                "da_dist"     : round(atom_distance(atoms[donor_idx], atoms[acc_idx]), 3),
            })
    return hbonds

# ============================================================
# Gaussian file naming  (gjf filenames are NOT changed)
# ============================================================
def parent_gjf(out_dir, prefix):
    return f"{out_dir}/{prefix}_M.gjf"

def mono_gjf(out_dir, prefix, mi):
    return f"{out_dir}/{prefix}_mono_M{mi+1}.gjf"

def frag_gjf(out_dir, prefix, mi):
    return f"{out_dir}/{prefix}_frag_M{mi+1}.gjf"

def overlap_gjf(out_dir, prefix, mi, mj):
    i, j = sorted([mi+1, mj+1])
    return f"{out_dir}/{prefix}_frag_M{i}M{j}.gjf"

def dimer_gjf(out_dir, prefix, mi, mj):
    i, j = sorted([mi+1, mj+1])
    return f"{out_dir}/{prefix}_dimer_M{i}M{j}.gjf"

def log_path(gjf):
    return gjf.replace(".gjf", ".log")

# ============================================================
# Gaussian input writers
# ============================================================
def build_route_line(cfg, freq=False):
    kw = f" {cfg['keywords'].strip()}" if cfg.get("keywords", "").strip() else ""
    return f"#P {cfg['method']}/{cfg['basis']} SP nosymm{' freq' if freq else ''}{kw}"


def write_gjf(path, atom_indices, atoms, cfg, title, freq=False):
    """Write a Gaussian input file from a list of atom indices into the atoms list."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"%chk={os.path.splitext(path)[0]}.chk\n")
        f.write(f"%nproc={cfg['nproc']}\n%mem={cfg['mem']}\n")
        f.write(f"{build_route_line(cfg, freq)}\n\n{title}\n\n{cfg['charge']} {cfg['mult']}\n")
        for i in atom_indices:
            f.write(atoms[i]["gjf"])
        f.write("\n\n")


def write_gjf_from_parent(path, parent_atoms, parent_indices, cfg, title, freq=False):
    """Write a Gaussian input file selecting atoms by index from the parent _M.gjf atom list."""
    with open(path, "w", encoding="utf-8") as f:
        f.write(f"%chk={os.path.splitext(path)[0]}.chk\n")
        f.write(f"%nproc={cfg['nproc']}\n%mem={cfg['mem']}\n")
        f.write(f"{build_route_line(cfg, freq)}\n\n{title}\n\n{cfg['charge']} {cfg['mult']}\n")
        for i in parent_indices:
            f.write(parent_atoms[i]["gjf"])
        f.write("\n\n")

# ============================================================
# Fragment generators
# ============================================================
def generate_monomers(prefix, out_dir, parent_atoms, monomers, cfg, atoms):
    """Write isolated monomer gjf files (Mi at cluster geometry)."""
    all_xyz_idx   = [i for m in monomers for i in m]
    xyz_to_parent = {xyz_i: k for k, xyz_i in enumerate(all_xyz_idx)}
    mono_gjf_paths = []
    for mi, monomer in enumerate(monomers):
        gjf_path    = mono_gjf(out_dir, prefix, mi)
        parent_idxs = [xyz_to_parent[i] for i in monomer]
        write_gjf_from_parent(gjf_path, parent_atoms, parent_idxs, cfg,
                              f"{prefix} monomer M{mi+1} | {monomer_atom_label(mi, monomers, atoms)}")
        mono_gjf_paths.append(gjf_path)
    return mono_gjf_paths


def generate_primary_fragments(prefix, out_dir, parent_atoms, monomers, cfg, atoms):
    """
    Write primary fragment gjf files.
    Fi = parent cluster with monomer Mi removed.
    """
    all_xyz_idx   = [i for m in monomers for i in m]
    xyz_to_parent = {xyz_i: k for k, xyz_i in enumerate(all_xyz_idx)}
    frag_gjf_paths = {}
    for mi, _ in enumerate(monomers):
        gjf_path    = frag_gjf(out_dir, prefix, mi)
        # All atoms except those in monomer mi
        frag_atoms  = [i for mj, m in enumerate(monomers) for i in m if mj != mi]
        parent_idxs = [xyz_to_parent[i] for i in frag_atoms]
        if not os.path.isfile(gjf_path):
            write_gjf_from_parent(gjf_path, parent_atoms, parent_idxs, cfg,
                                  f"{prefix} primary frag | removed M{mi+1} ({monomer_atom_label(mi, monomers, atoms)})")
        frag_gjf_paths[mi] = gjf_path
    return frag_gjf_paths


def generate_pair_fragments(prefix, out_dir, parent_atoms, monomers, cfg, pair_set, atoms):
    """
    For each (Mi, Mj) pair write:
      - overlap fragment Fij = cluster minus Mi and Mj
      - dimer Mi...Mj at cluster geometry
    Keys in returned dicts use the original (mi, mj) pair as given in pair_set.
    """
    all_xyz_idx   = [i for m in monomers for i in m]
    xyz_to_parent = {xyz_i: k for k, xyz_i in enumerate(all_xyz_idx)}
    overlap_gjf_paths = {}
    dimer_gjf_paths   = {}

    for mi, mj in pair_set:
        # Overlap fragment: remove both Mi and Mj
        ov_path     = overlap_gjf(out_dir, prefix, mi, mj)
        ov_atoms    = [i for mk, m in enumerate(monomers) for i in m if mk not in (mi, mj)]
        ov_parent   = [xyz_to_parent[i] for i in ov_atoms]
        if not os.path.isfile(ov_path):
            write_gjf_from_parent(ov_path, parent_atoms, ov_parent, cfg,
                                  f"{prefix} overlap frag | removed M{mi+1} and M{mj+1}")
        overlap_gjf_paths[(mi, mj)] = ov_path

        # Dimer: keep only Mi and Mj
        dim_path    = dimer_gjf(out_dir, prefix, mi, mj)
        dim_atoms   = monomers[mi] + monomers[mj]
        dim_parent  = [xyz_to_parent[i] for i in dim_atoms]
        if not os.path.isfile(dim_path):
            write_gjf_from_parent(dim_path, parent_atoms, dim_parent, cfg,
                                  f"{prefix} dimer M{mi+1}M{mj+1}")
        dimer_gjf_paths[(mi, mj)] = dim_path

    return overlap_gjf_paths, dimer_gjf_paths

# ============================================================
# Gaussian energy / log parsing
# ============================================================
def gaussian_job_completed(log):
    return os.path.isfile(log) and any("Normal termination" in l
                                       for l in open(log, encoding="utf-8"))


def parse_energy_from_log(log):
    """Extract final SCF/MP2/CCSD(T) energy (Hartree) from a Gaussian log file."""
    energy = None
    for line in open(log, encoding="utf-8"):
        if "SCF Done"  in line: energy = float(line.split()[4])
        if "EUMP2"     in line: energy = float(line.split()[5].replace("D", "E"))
        if "E(Corr)="  in line: energy = float(line.split()[4])
        if "CCSD(T)= " in line: energy = float(line.split()[1].replace("D", "E"))
    return energy


def parse_dipole_from_log(log):
    """Extract total dipole moment (Debye) from a Gaussian log file."""
    if not os.path.isfile(log):
        return None
    try:
        lines = open(log, encoding="utf-8").readlines()
        for i, line in enumerate(lines):
            if "Dipole moment (field-independent basis, Debye)" in line:
                m = re.search(r'Tot=\s*([-\d.]+)', lines[i+1])
                if m:
                    return float(m.group(1))
    except Exception:
        pass
    return None


def fetch_gaussian_energy(gjf_path, mode, pending_jobs=None):
    """
    Return energy (Hartree) for a gjf file depending on run mode:
      generate -> None (no log yet)
      run      -> parse if log exists, else add to pending_jobs list
      calc     -> parse log, warn if missing
    """
    if mode == "generate":
        return None
    lp = log_path(gjf_path)
    if mode == "run":
        if gaussian_job_completed(lp):
            return parse_energy_from_log(lp)
        if pending_jobs is not None:
            pending_jobs.append(gjf_path)
        return None
    # mode == "calc"
    if gaussian_job_completed(lp):
        return parse_energy_from_log(lp)
    print(f"  WARNING: abnormal/missing log - {gjf_path}")
    return None


def run_single_gaussian_job(gjf_path):
    if gaussian_job_completed(log_path(gjf_path)):
        return True
    print(f"  Running g16: {os.path.basename(gjf_path)}")
    ret = subprocess.run([G16, gjf_path], capture_output=False)
    return ret.returncode == 0


def run_gaussian_jobs_parallel(gjf_list, max_concurrent):
    if not gjf_list:
        return
    print(f"\n  Running {len(gjf_list)} Gaussian jobs with concurrency = {max_concurrent} ...")
    with ThreadPoolExecutor(max_workers=max_concurrent) as executor:
        futures = {executor.submit(run_single_gaussian_job, gjf): gjf for gjf in gjf_list}
        for future in as_completed(futures):
            gjf = futures[future]
            try:
                if not future.result():
                    print(f"  WARNING: g16 non-zero exit for {gjf}")
            except Exception as e:
                print(f"  ERROR running {gjf}: {e}")


def convert_chk_to_fchk(gjf_path):
    chk  = gjf_path.replace(".gjf", ".chk")
    fchk = gjf_path.replace(".gjf", ".fchk")
    if os.path.isfile(chk) and not os.path.isfile(fchk):
        print(f"  Creating .fchk: {os.path.basename(fchk)}")
        subprocess.run(["formchk", chk, fchk], capture_output=True)

# ============================================================
# MTA energy computation
# ============================================================
def compute_mta_dimer_coop_energies(hb, parent_cluster_energy,
                                    monomer_energies,
                                    primary_fragment_energies,
                                    overlap_fragment_energies,
                                    dimer_energies):
    """
    Compute MTA, Dimer, and Cooperativity HB energies (kcal/mol).

    MTA formula (inclusion-exclusion):
      E_HB^MTA = [E(Fi) + E(Fj) - E(Fij)] - E(M)

    Dimer formula:
      E_HB^Dimer = E(Mi) + E(Mj) - E(Mi...Mj)

    Cooperativity:
      E_HB^Coop = E_HB^MTA - E_HB^Dimer
    """
    donor_mono    = hb["donor_mono"]
    acceptor_mono = hb["acceptor_mono"]
    # Pair key is always stored sorted in the energy dicts
    pair_key = tuple(sorted([donor_mono, acceptor_mono]))

    # MTA energy
    fi_e   = primary_fragment_energies.get(donor_mono)
    fj_e   = primary_fragment_energies.get(acceptor_mono)
    fij_e  = overlap_fragment_energies.get(pair_key)
    if None not in (fi_e, fj_e, fij_e, parent_cluster_energy):
        hb_energy_mta_kcal = round((fi_e + fj_e - fij_e - parent_cluster_energy) * H2KCAL, 3)
    else:
        hb_energy_mta_kcal = None

    # Dimer energy
    mi_e      = monomer_energies[donor_mono]    if donor_mono    < len(monomer_energies) else None
    mj_e      = monomer_energies[acceptor_mono] if acceptor_mono < len(monomer_energies) else None
    mimj_e    = dimer_energies.get(pair_key)
    if None not in (mi_e, mj_e, mimj_e):
        hb_energy_dimer_kcal = round((mi_e + mj_e - mimj_e) * H2KCAL, 3)
    else:
        hb_energy_dimer_kcal = None

    # Cooperativity
    if None not in (hb_energy_mta_kcal, hb_energy_dimer_kcal):
        hb_energy_coop_kcal = round(hb_energy_mta_kcal - hb_energy_dimer_kcal, 3)
    else:
        hb_energy_coop_kcal = None

    return hb_energy_mta_kcal, hb_energy_dimer_kcal, hb_energy_coop_kcal

# ============================================================
# Summary output helpers
# ============================================================
def format_energy(value, decimals=3):
    """Format energy value or return 'pending' if None."""
    return f"{value:.{decimals}f}" if value is not None else "pending"


def get_dipole_tag(gjf_path):
    d = parse_dipole_from_log(log_path(gjf_path))
    return f"[Dipole]  {d:.4f} Debye" if d is not None else "[Dipole]  pending"


def xyz_block_from_gjf(gjf_path):
    """Return an xyz-format block (as string) from a gjf file."""
    if not os.path.isfile(gjf_path):
        return f"  [file not found: {gjf_path}]\n"
    gjf_atoms = load_gjf_atoms(gjf_path)
    # Read title line from gjf
    title = os.path.basename(gjf_path)
    blank_count = 0
    with open(gjf_path, encoding="utf-8") as f:
        for line in f:
            stripped = line.strip()
            if stripped.startswith('%') or stripped.startswith('#'):
                continue
            if stripped == '':
                blank_count += 1
                continue
            if blank_count == 1:
                title = stripped
                break
    lines = [str(len(gjf_atoms)), title]
    for a in gjf_atoms:
        lines.append(f"{a['s']:<4}{a['x']:>14.8f}{a['y']:>14.8f}{a['z']:>14.8f}")
    lines.append("")
    return "\n".join(lines)

# ============================================================
# Summary writer
# ============================================================
def write_summary(summary_path, records, atoms, monomers,
                  monomer_energies, parent_cluster_energy,
                  cfg, xyz_file, mode, run_time, prefix, out_dir):

    n_hb   = len(records)
    n_mono = len(monomers)

    # Map original xyz atom index -> 1-based position in parent _M.gjf
    all_idx   = [i for m in monomers for i in m]
    gjf_order = {orig: pos for pos, orig in enumerate(all_idx)}

    def gjf_atom_label(orig_idx):
        """Label atom by its 1-based position in the parent _M.gjf file."""
        return f"{atoms[orig_idx]['s']}{gjf_order[orig_idx]+1}"

    # Overall binding energy = E(cluster) - sum(E(monomers))
    if None not in ([parent_cluster_energy] + monomer_energies) and mode in ("run", "calc"):
        total_binding_energy_kcal = (parent_cluster_energy - sum(monomer_energies)) * H2KCAL
        avg_binding_per_hb        = total_binding_energy_kcal / n_hb if n_hb else None
    else:
        total_binding_energy_kcal = avg_binding_per_hb = None

    hbe_vals  = [r["res"]["hbe"] for r in records if r["res"]["hbe"] is not None]
    sum_mta   = round(sum(hbe_vals), 3) if hbe_vals else None
    avg_mta   = round(sum_mta / n_hb, 3) if (sum_mta is not None and n_hb) else None

    if None not in (total_binding_energy_kcal, sum_mta):
        total_mta_error   = round(abs(abs(total_binding_energy_kcal) - sum_mta), 3)
        per_hb_mta_error  = round(total_mta_error / n_hb, 3) if n_hb else None
    else:
        total_mta_error = per_hb_mta_error = None

    level_of_theory = f"{cfg['method']}/{cfg['basis']}"
    if cfg.get("keywords", "").strip():
        level_of_theory += f"  {cfg['keywords'].strip()}"

    def left_right_row(left_label, left_val, right_label="", right_val=""):
        left  = f"  {left_label:<18}: {str(left_val)}"
        right = f"  {right_label:<20}: {str(right_val)}" if right_label else ""
        return left.ljust(52) + right

    lines = [LOGO,
        left_right_row("Run Time",        run_time,  "No. of monomers",    n_mono),
        left_right_row("File",            xyz_file,  "No. of HB",          n_hb),
        left_right_row("Mode",            mode,      "Binding energy",
                       format_energy(abs(total_binding_energy_kcal) if total_binding_energy_kcal is not None else None)),
        left_right_row("Level of Theory", level_of_theory, "Avg per HB",
                       format_energy(abs(avg_binding_per_hb) if avg_binding_per_hb is not None else None)),
        left_right_row("covtol_cutoff",   cfg["covtol_cutoff"],  "MTA_HBEs Sum",    format_energy(sum_mta)),
        left_right_row("HB_acceptor",     ", ".join(sorted(cfg["HB_acceptor"])), "Avg per MTA_HB", format_energy(avg_mta)),
        left_right_row("HB_donor",        ", ".join(sorted(cfg["HB_donor"])),    "Total MTA error",format_energy(total_mta_error)),
        left_right_row("neigh_H_cutoff",  cfg["neigh_H_cutoff"], "Per-HB error",    format_energy(per_hb_mta_error)),
        left_right_row("hb_distance",     f"{cfg['d_min']} - {cfg['d_max']}",
                       "# All energies in kcal/mol", ""),
        left_right_row("hb_angle",        f"{cfg['a_min']} - {cfg['a_max']}"),
        ""]

    # --- HB summary table ---
    table_rows = []
    for r in records:
        hb, res = r["hb"], r["res"]
        hb_label   = (f"HB{r['n']} [{gjf_atom_label(hb['donor_idx'])}"
                      f"-{gjf_atom_label(hb['h_idx'])}"
                      f"...{gjf_atom_label(hb['acceptor_idx'])}]")
        donor_lbl  = f"M{hb['donor_mono']+1} [{' '.join(gjf_atom_label(i) for i in monomers[hb['donor_mono']])}]"
        acc_lbl    = f"M{hb['acceptor_mono']+1} [{' '.join(gjf_atom_label(i) for i in monomers[hb['acceptor_mono']])}]"
        table_rows.append({
            "HB Type"   : hb_label,
            "Donor"     : donor_lbl,
            "Acceptor"  : acc_lbl,
            "r(D-H)"    : format_energy(hb['dh_dist'], 3),
            "r(H...A)"  : format_energy(hb['ha_dist'], 3),
            "r(D...A)"  : format_energy(hb['da_dist'], 3),
            "a(D-H...A)": format_energy(hb['angle'],   2),
            "HB_MTA"    : format_energy(res['hbe'],    3),
            "HB_Dimer"  : format_energy(res['dimer'],  3),
            "HB_Coop"   : format_energy(res['coop'],   3),
        })

    if table_rows:
        col_names = list(table_rows[0].keys())
        col_width = {col: max(len(col), max(len(str(row[col])) for row in table_rows)) + 2
                     for col in col_names}
        lines.append("  ".join(f"{col:<{col_width[col]}}" for col in col_names))
        for row in table_rows:
            lines.append("  ".join(f"{str(row[col]):<{col_width[col]}}" for col in col_names))
        lines.append("")

    # --- Per-HB calculation details ---
    lines += ["  CALCULATION DETAILS", "",
              f"  {xyz_file:<24} No of Atoms: {len(atoms):<8} "
              f"No of Monomers: {n_mono:<8} HB detected: {n_hb}", ""]

    separator = "-" * 95

    for r in records:
        hb  = r["hb"]
        res = r["res"]
        donor_mono    = hb["donor_mono"]
        acceptor_mono = hb["acceptor_mono"]
        pair_key      = tuple(sorted([donor_mono, acceptor_mono]))
        hb_tag        = f"HB{r['n']}"
        hb_atom_label = (f"{gjf_atom_label(hb['donor_idx'])}"
                         f"-{gjf_atom_label(hb['h_idx'])}"
                         f"...{gjf_atom_label(hb['acceptor_idx'])}")

        lines += [f"  {hb_tag}: {hb_atom_label}", separator]

        # Resolve gjf paths for this HB pair
        parent_gjf_path  = parent_gjf(out_dir, prefix)
        frag_donor_path  = frag_gjf(out_dir, prefix, donor_mono)
        frag_acc_path    = frag_gjf(out_dir, prefix, acceptor_mono)
        overlap_gjf_path = overlap_gjf(out_dir, prefix, *pair_key)
        dimer_gjf_path   = dimer_gjf(out_dir, prefix, *pair_key)
        mono_donor_path  = mono_gjf(out_dir, prefix, donor_mono)
        mono_acc_path    = mono_gjf(out_dir, prefix, acceptor_mono)

        # Read energies from logs (calc mode); None in generate mode
        def read_energy_from_log(gjf_path):
            if mode == "generate":
                return None
            return fetch_gaussian_energy(gjf_path, "calc")

        parent_e  = read_energy_from_log(parent_gjf_path)
        frag_di_e = read_energy_from_log(frag_donor_path)
        frag_ai_e = read_energy_from_log(frag_acc_path)
        overlap_e = read_energy_from_log(overlap_gjf_path)
        dimer_e   = read_energy_from_log(dimer_gjf_path)
        mono_di_e = read_energy_from_log(mono_donor_path)
        mono_ai_e = read_energy_from_log(mono_acc_path)

        # Derive label for overlap and dimer from actual filenames (always sorted)
        overlap_label = os.path.splitext(os.path.basename(overlap_gjf_path))[0].replace(f"{prefix}_", "")
        dimer_label   = os.path.splitext(os.path.basename(dimer_gjf_path))[0].replace(f"{prefix}_", "")

        def append_energy_row(left_label, left_val, right_label=None, right_val=None):
            left  = f"    {left_label:<12}  {format_energy(left_val, 6)}"
            right = (f"    {right_label:<12}  {format_energy(right_val, 6)}"
                     if right_label else "                              # Hartree")
            lines.append(f"{left:<42}{right}")

        append_energy_row("parent_M",               parent_e,  dimer_label,                   dimer_e)
        append_energy_row(f"frag_M{donor_mono+1}",  frag_di_e, f"mono_M{donor_mono+1}",       mono_di_e)
        append_energy_row(f"frag_M{acceptor_mono+1}",frag_ai_e,f"mono_M{acceptor_mono+1}",    mono_ai_e)
        append_energy_row(overlap_label,             overlap_e)

        lines += [separator,
                  f"    MTA_{hb_tag}  : {format_energy(res['hbe'])} kcal/mol"
                  f"   |   Dimer : {format_energy(res['dimer'])} kcal/mol"
                  f"   |   Coop  : {format_energy(res['coop'])} kcal/mol",
                  ""]

    # --- Coordinate blocks ---
    lines += ["", "  COORDINATES", "  " + "="*91, ""]

    parent_gjf_path = parent_gjf(out_dir, prefix)
    total_atoms     = sum(len(m) for m in monomers)
    lines.append(f"  # Parent molecule : {prefix}_M  ({total_atoms} atoms, {n_mono} monomers)"
                 f"  {get_dipole_tag(parent_gjf_path)}")
    lines.append(xyz_block_from_gjf(parent_gjf_path))

    for mi in range(n_mono):
        mgi = mono_gjf(out_dir, prefix, mi)
        lines.append(f"  # Monomer M{mi+1} : {monomer_atom_label(mi, monomers, atoms)}"
                     f"  ({len(monomers[mi])} atoms)  {get_dipole_tag(mgi)}")
        lines.append(xyz_block_from_gjf(mgi))

    for mi in range(n_mono):
        fgi = frag_gjf(out_dir, prefix, mi)
        lines.append(f"  # Primary fragment (remove M{mi+1}) : {os.path.basename(fgi)}"
                     f"  {get_dipole_tag(fgi)}")
        lines.append(xyz_block_from_gjf(fgi))

    seen_pairs = set()
    for r in records:
        donor_mono    = r["hb"]["donor_mono"]
        acceptor_mono = r["hb"]["acceptor_mono"]
        pair_key      = tuple(sorted([donor_mono, acceptor_mono]))
        if pair_key in seen_pairs:
            continue
        seen_pairs.add(pair_key)

        ov_path  = overlap_gjf(out_dir, prefix, *pair_key)
        dim_path = dimer_gjf(out_dir, prefix, *pair_key)
        lines.append(f"  # Overlap fragment (remove M{pair_key[0]+1} and M{pair_key[1]+1}) :"
                     f" {os.path.basename(ov_path)}  {get_dipole_tag(ov_path)}")
        lines.append(xyz_block_from_gjf(ov_path))
        lines.append(f"  # Dimer (keep M{pair_key[0]+1} and M{pair_key[1]+1}) :"
                     f" {os.path.basename(dim_path)}  {get_dipole_tag(dim_path)}")
        lines.append(xyz_block_from_gjf(dim_path))

    text = "\n".join(lines)
    print(text)
    open(summary_path, "w", encoding="utf-8").write(text)

# ============================================================
# Main driver
# ============================================================
def run_one(xyz_file, cfg, verbose):
    mode     = cfg["mode"]
    run_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")

    if not os.path.isfile(xyz_file):
        print(f"  ERROR: '{xyz_file}' not found - skipping.\n")
        return

    prefix  = os.path.splitext(os.path.basename(xyz_file))[0]
    out_dir = prefix
    os.makedirs(out_dir, exist_ok=True)

    shutil.copy2(xyz_file, f"{out_dir}/{prefix}_M.xyz")
    print(f"  Parent molecule  : {out_dir}/{prefix}_M.xyz")

    atoms    = load_xyz(xyz_file)
    monomers = find_monomers(atoms, cfg)
    hbonds   = find_hbonds(atoms, monomers, cfg)

    print(f"  Monomers detected: {len(monomers)}")
    print(f"  H-bonds detected : {len(hbonds)}")

    if not hbonds:
        print(f"  No HB found in {xyz_file}. Adjust thresholds in INPUT.cfg.\n")
        return

    # Write parent gjf
    p_gjf   = parent_gjf(out_dir, prefix)
    all_idx = [i for m in monomers for i in m]
    write_gjf(p_gjf, all_idx, atoms, cfg,
              f"{prefix} parent molecule | {len(atoms)} atoms {len(monomers)} monomers",
              freq=(cfg["frq"] == "Y"))

    parent_atoms = load_gjf_atoms(p_gjf)

    # Generate all fragment gjf files
    mono_gjf_paths    = generate_monomers(prefix, out_dir, parent_atoms, monomers, cfg, atoms)
    frag_gjf_paths    = generate_primary_fragments(prefix, out_dir, parent_atoms, monomers, cfg, atoms)

    # Collect unique HB pairs (sorted) for overlap/dimer generation
    pair_set = {tuple(sorted([hb["donor_mono"], hb["acceptor_mono"]]))
                for hb in hbonds if hb["donor_mono"] != hb["acceptor_mono"]}

    overlap_gjf_paths, dimer_gjf_paths = generate_pair_fragments(
        prefix, out_dir, parent_atoms, monomers, cfg, pair_set, atoms)

    # Energy cache (avoids re-reading same log multiple times)
    energy_cache  = {}
    pending_jobs  = [] if mode == "run" else None

    def get_or_cache_energy(gjf_path):
        if gjf_path not in energy_cache:
            energy_cache[gjf_path] = fetch_gaussian_energy(gjf_path, mode, pending_jobs)
        return energy_cache[gjf_path]

    # Read all energies
    parent_cluster_energy      = get_or_cache_energy(p_gjf)
    monomer_energies           = [get_or_cache_energy(g) for g in mono_gjf_paths]
    primary_fragment_energies  = {mi: get_or_cache_energy(g) for mi, g in frag_gjf_paths.items()}
    overlap_fragment_energies  = {pair: get_or_cache_energy(g) for pair, g in overlap_gjf_paths.items()}
    dimer_energies             = {pair: get_or_cache_energy(g) for pair, g in dimer_gjf_paths.items()}

    # Compute HB energies for each detected HB
    records = []
    for n, hb in enumerate(hbonds, 1):
        hb_energy_mta, hb_energy_dimer, hb_energy_coop = compute_mta_dimer_coop_energies(
            hb, parent_cluster_energy,
            monomer_energies, primary_fragment_energies,
            overlap_fragment_energies, dimer_energies)
        records.append({
            "n"  : n,
            "hb" : hb,
            "res": {"hbe": hb_energy_mta, "dimer": hb_energy_dimer, "coop": hb_energy_coop},
        })
        if verbose:
            print(f"    HB{n}: MTA={hb_energy_mta}, Dimer={hb_energy_dimer}, Coop={hb_energy_coop}")

    # If run mode: submit pending jobs, then re-read energies and recompute
    if mode == "run" and pending_jobs:
        run_gaussian_jobs_parallel(list(set(pending_jobs)), cfg["njob"])
        energy_cache.clear()
        parent_cluster_energy     = get_or_cache_energy(p_gjf)
        monomer_energies          = [get_or_cache_energy(g) for g in mono_gjf_paths]
        primary_fragment_energies = {mi: get_or_cache_energy(g) for mi, g in frag_gjf_paths.items()}
        overlap_fragment_energies = {pair: get_or_cache_energy(g) for pair, g in overlap_gjf_paths.items()}
        dimer_energies            = {pair: get_or_cache_energy(g) for pair, g in dimer_gjf_paths.items()}
        for r in records:
            mta, dimer, coop = compute_mta_dimer_coop_energies(
                r["hb"], parent_cluster_energy,
                monomer_energies, primary_fragment_energies,
                overlap_fragment_energies, dimer_energies)
            r["res"]["hbe"]   = mta
            r["res"]["dimer"] = dimer
            r["res"]["coop"]  = coop

    # Optionally convert .chk to .fchk
    if mode in ("run", "calc"):
        if cfg["chk"] == "Y":
            all_gjfs = ([p_gjf] + mono_gjf_paths +
                        list(frag_gjf_paths.values()) +
                        list(overlap_gjf_paths.values()) +
                        list(dimer_gjf_paths.values()))
            for gjf in all_gjfs:
                convert_chk_to_fchk(gjf)
        else:
            convert_chk_to_fchk(p_gjf)

    summary_path = f"{out_dir}/{prefix}_summary.txt"
    write_summary(summary_path, records, atoms, monomers,
                  monomer_energies, parent_cluster_energy,
                  cfg, xyz_file, mode, run_time, prefix, out_dir)
    print(f"\n  Summary -> {summary_path}  (coordinates included)\n")


def main():
    ap = argparse.ArgumentParser(description="iHBEQuant: Individual HB Energy Quantifier")
    ap.add_argument("-c", "--config",  default="INPUT.cfg", help="config file [INPUT.cfg]")
    ap.add_argument("-v", "--verbose", action="store_true",  help="print per-HB energies")
    args = ap.parse_args()

    cfg = load_config(args.config)
    if cfg["mode"] not in ("generate", "run", "calc"):
        sys.exit("ERROR: mode must be gen | run | cal")
    if not cfg["xyz_list"]:
        sys.exit("ERROR: no .xyz file(s) found in xyz_file of INPUT.cfg.")

    print(LOGO)
    if len(cfg["xyz_list"]) > 1:
        print(f"  Queued {len(cfg['xyz_list'])} xyz files - running one by one:\n")
        for i, xyz in enumerate(cfg["xyz_list"], 1):
            print(f"    [{i}] {xyz}")
        print()

    for xyz in cfg["xyz_list"]:
        run_one(xyz, cfg, args.verbose)


if __name__ == "__main__":
    main()
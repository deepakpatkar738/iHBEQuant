#!/usr/bin/env python3
"""
iHBEQuant - Individual Hydrogen Bond Energy Quantifier

Estimates the energy of each hydrogen bond in a molecular cluster with the
molecular tailoring approach (MTA). For a hydrogen bond between monomers
Mi and Mj of a cluster M:

    E(MTA)   = E(Fi) + E(Fj) - E(Fij) - E(M)
    E(dimer) = E(Mi) + E(Mj) - E(MiMj)
    E(coop)  = E(MTA) - E(dimer)

Fi is the cluster without Mi, and Fij the cluster without Mi and Mj. All
structures are kept at the cluster geometry. The energies are taken from
Gaussian 16 single-point calculations.

Usage: python iHBEQuant.py [-c INPUT.cfg] [-v]
"""

import argparse
import configparser
import math
import os
import re
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from typing import List, NamedTuple, Optional

__author__ = "Deepak Patkar"
__version__ = "2.0"

G16 = "g16"
FORMCHK = "formchk"
HARTREE_TO_KCAL = 627.5094740631

# Covalent radii in Angstrom.
COVALENT_RADII = {
    "H": 0.23, "C": 0.77, "N": 0.75, "O": 0.70, "F": 0.71,
    "SI": 1.11, "P": 1.06, "S": 1.05, "CL": 0.99,
}
DEFAULT_RADIUS = 0.90

# Element symbols in order of atomic number.
ELEMENTS = """
H HE LI BE B C N O F NE NA MG AL SI P S CL AR K CA SC TI V CR MN FE CO NI CU ZN
GA GE AS SE BR KR RB SR Y ZR NB MO TC RU RH PD AG CD IN SN SB TE I XE CS BA LA CE
PR ND PM SM EU GD TB DY HO ER TM YB LU HF TA W RE OS IR PT AU HG TL PB BI PO AT RN
FR RA AC TH PA U NP PU AM CM BK CF ES FM MD NO LR RF DB SG BH HS MT DS RG CN NH FL
MC LV TS OG
""".split()

# Largest shift of a coordinate, in Angstrom, that still counts as the same geometry.
GEOMETRY_TOLERANCE = 0.001

RUN_MODES = {
    "gen": "generate", "generate": "generate",
    "run": "run", "submit": "run",
    "cal": "calc", "calc": "calc",
}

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
|      iHBEQuant : Individual Hydrogen Bond Energy Quantifier | %-24s|
|      Author    : Deepak Patkar                              | last update 2026        |
+---------------------------------------------------------------------------------------+
|  Cite us:                                                                             |
|  1. Ahirwar MB; Patkar D; Yadav I; Deshmukh MM PCCP 2021, 23, 17224-17231.            |
|  2. Patkar D; Ahirwar MB; Gadre SR; Deshmukh MM JPCA 2021, 125, 8836-8845.            |
|  3. Patkar D; Ahirwar MB; Shrivastava SP; Deshmukh MM NJC 2022, 46, 2368-2379.        |
|  4. Patkar D; Ahirwar MB; Deshmukh MM ChemPhysChem 2022, 23, e202200143.              |
|  5. Patkar D; Ahirwar MB; Deshmukh MM ChemPhysChem 2022, 23, e202200476.              |
|  6. Ismail TM; Patkar D; Sajith PK; Deshmukh MM JPCA 2023, 127, 10360-10374.          |
|  7. Ismail TM; Patkar D; Sajith PK; Deshmukh MM NJC 2024, 48, 11591-11605.            |
|  8. Patkar D PCCP 2026, 28, 25990-26000.                                              |
|  Titles, DOIs and preprints: see README.md                                            |
+---------------------------------------------------------------------------------------+
""" % ("version " + __version__)


class InputError(Exception):
    """A problem with the configuration, geometry or environment."""


class Config(NamedTuple):
    xyz_files: List[str]
    nproc: int
    mem: str
    fchk_all: bool
    method: str
    basis: str
    keywords: str
    freq: bool
    charge: int
    mult: int
    cov_tol: float
    acceptors: frozenset
    donors: frozenset
    neigh_cutoff: float
    d_min: float
    d_max: float
    a_min: float
    a_max: float
    mode: str
    njob: int

    @property
    def level(self):
        return f"{self.method}/{self.basis}"


class Atom(NamedTuple):
    symbol: str
    x: float
    y: float
    z: float

    @property
    def element(self):
        return self.symbol.upper()

    def __str__(self):
        return f"{self.symbol:<4}{self.x:>14.8f}{self.y:>14.8f}{self.z:>14.8f}"


class HBond(NamedTuple):
    """D-H...A contact. Atoms and monomers are zero-based indices."""
    donor: int
    hydrogen: int
    acceptor: int
    donor_mono: int
    acceptor_mono: int
    r_dh: float
    r_ha: float
    r_da: float
    angle: float

    @property
    def pair(self):
        return tuple(sorted((self.donor_mono, self.acceptor_mono)))


class Job(NamedTuple):
    """One Gaussian single point, built from a subset of the cluster atoms."""
    gjf: str
    atoms: List[int]
    title: str
    freq: bool = False

    @property
    def log(self):
        return os.path.splitext(self.gjf)[0] + ".log"


class Result(NamedTuple):
    energy: Optional[float] = None   # Hartree
    dipole: Optional[float] = None   # Debye
    same_geometry: bool = True


class HBEnergy(NamedTuple):
    """Hydrogen bond energies in kcal/mol; None while a job is pending."""
    mta: Optional[float]
    dimer: Optional[float]
    coop: Optional[float]


def warn(message):
    print(f"  WARNING: {message}")


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

def load_config(path):
    """Read INPUT.cfg. The threshold names used before v1.5 still work."""
    if not os.path.isfile(path):
        raise InputError(f"config '{path}' not found.")

    with open(path, encoding="latin-1") as f:
        text = re.sub(r"[ \t]*#.*", "", f.read())

    # A bracketed file list may span lines, which configparser cannot read
    # when the closing bracket is not indented.
    text = re.sub(r"^(xyz_file\s*=\s*)\[([^\]]*)\]",
                  lambda m: m.group(1) + " ".join(m.group(2).split()),
                  text, flags=re.MULTILINE)

    parser = configparser.ConfigParser(interpolation=None)
    try:
        parser.read_string(text, source=path)
        cfg = _build_config(parser)
    except (configparser.Error, ValueError) as err:
        raise InputError(f"cannot read '{path}': {err}")

    if not cfg.xyz_files:
        raise InputError(f"no .xyz file given for xyz_file in '{path}'.")
    if cfg.nproc < 1 or cfg.njob < 1:
        raise InputError("nproc and njob must be at least 1.")
    if cfg.d_min >= cfg.d_max or cfg.a_min >= cfg.a_max:
        raise InputError("hb_distance_min/hb_angle_min must be smaller than "
                         "hb_distance_max/hb_angle_max.")
    if cfg.neigh_cutoff < cfg.d_max:
        warn(f"neigh_H_cutoff ({cfg.neigh_cutoff}) is shorter than "
             f"hb_distance_max ({cfg.d_max}); longer contacts are ignored.")
    return cfg


def _build_config(parser):
    def threshold(name, old_name, default):
        for key in (name, old_name):
            value = parser.getfloat("THRESHOLDS", key, fallback=None)
            if value is not None:
                return value
        return default

    def elements(key, default):
        value = parser.get("THRESHOLDS", key, fallback=default)
        return frozenset(value.upper().replace(",", " ").split())

    def yes(section, key):
        return parser.get(section, key, fallback="N").strip().upper() == "Y"

    mode = parser.get("RUN", "mode", fallback="gen").strip().lower()
    if mode not in RUN_MODES:
        raise ValueError(f"mode must be gen, run or cal, not '{mode}'")

    names = parser.get("SYSTEM", "xyz_file", fallback="")
    return Config(
        xyz_files=[n for n in re.split(r"[\s,]+", names) if n.endswith(".xyz")],
        nproc=parser.getint("SYSTEM", "nproc", fallback=8),
        mem=parser.get("SYSTEM", "mem", fallback="4GB"),
        fchk_all=yes("SYSTEM", "chk"),
        method=parser.get("THEORY", "method", fallback="B3LYP"),
        basis=parser.get("THEORY", "basis", fallback="6-311+G(d,p)"),
        keywords=parser.get("THEORY", "keywords", fallback=""),
        freq=yes("THEORY", "frq"),
        charge=parser.getint("THEORY", "charge", fallback=0),
        mult=parser.getint("THEORY", "multiplicity", fallback=1),
        cov_tol=threshold("covtol_cutoff", "cov_tol", 0.5),
        acceptors=elements("HB_acceptor", "F,O,N,S"),
        donors=elements("HB_donor", "F,O,N,S,C,Cl"),
        neigh_cutoff=parser.getfloat("THRESHOLDS", "neigh_H_cutoff", fallback=2.5),
        d_min=threshold("hb_distance_min", "hb_min_dist", 1.2),
        d_max=threshold("hb_distance_max", "hb_max_dist", 2.5),
        a_min=threshold("hb_angle_min", "hb_min_angle", 100.0),
        a_max=threshold("hb_angle_max", "hb_max_angle", 180.0),
        mode=RUN_MODES[mode],
        njob=parser.getint("RUN", "njob", fallback=1),
    )


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

def read_xyz(path):
    """Read an .xyz file, with or without the atom count and title lines."""
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()

    count = None
    if lines and lines[0].strip().isdigit():
        count = int(lines[0])
        lines = lines[2:2 + count]

    atoms = []
    for line in lines:
        fields = line.split()
        try:
            x, y, z = (float(v) for v in fields[1:4])
        except ValueError:
            continue
        if not fields[0].isalpha():
            raise InputError(f"'{fields[0]}' in '{path}' is not an element symbol.")
        atoms.append(Atom(fields[0], x, y, z))

    if not atoms:
        raise InputError(f"no atoms found in '{path}'.")
    if count is not None and len(atoms) != count:
        raise InputError(f"'{path}' declares {count} atoms but {len(atoms)} were read.")
    return atoms


def distance(a, b):
    return math.sqrt((a.x - b.x)**2 + (a.y - b.y)**2 + (a.z - b.z)**2)


def dha_angle(donor, hydrogen, acceptor):
    """D-H...A angle in degrees."""
    u = (donor.x - hydrogen.x, donor.y - hydrogen.y, donor.z - hydrogen.z)
    v = (acceptor.x - hydrogen.x, acceptor.y - hydrogen.y, acceptor.z - hydrogen.z)
    dot = sum(p * q for p, q in zip(u, v))
    cosine = dot / (distance(donor, hydrogen) * distance(acceptor, hydrogen))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def bonded(a, b, cov_tol):
    r_cov = (COVALENT_RADII.get(a.element, DEFAULT_RADIUS)
             + COVALENT_RADII.get(b.element, DEFAULT_RADIUS))
    return abs(distance(a, b) - r_cov) <= cov_tol


def find_monomers(atoms, cov_tol):
    """Group atoms into covalently connected monomers."""
    unassigned = set(range(len(atoms)))
    monomers = []
    while unassigned:
        first = min(unassigned)
        unassigned.remove(first)
        stack, members = [first], []
        while stack:
            i = stack.pop()
            members.append(i)
            neighbours = [j for j in unassigned if bonded(atoms[i], atoms[j], cov_tol)]
            unassigned.difference_update(neighbours)
            stack.extend(neighbours)
        monomers.append(sorted(members))
    return monomers


def find_hbonds(atoms, monomers, cfg):
    """Find all intermolecular D-H...A contacts that meet the thresholds."""
    owner = {i: m for m, members in enumerate(monomers) for i in members}
    hbonds = []
    for h, hydrogen in enumerate(atoms):
        if hydrogen.element != "H":
            continue
        d = next((i for i, atom in enumerate(atoms)
                  if atom.element != "H" and atom.element in cfg.donors
                  and bonded(hydrogen, atom, cfg.cov_tol)), None)
        if d is None:
            continue

        for a, acceptor in enumerate(atoms):
            if acceptor.element not in cfg.acceptors or owner[a] == owner[h]:
                continue
            r_ha = distance(hydrogen, acceptor)
            if r_ha > cfg.neigh_cutoff or not cfg.d_min < r_ha < cfg.d_max:
                continue
            angle = dha_angle(atoms[d], hydrogen, acceptor)
            if not cfg.a_min <= angle <= cfg.a_max:
                continue
            hbonds.append(HBond(
                d, h, a, owner[d], owner[a],
                r_dh=round(distance(atoms[d], hydrogen), 3),
                r_ha=round(r_ha, 3),
                r_da=round(distance(atoms[d], acceptor), 3),
                angle=round(angle, 3)))
    return hbonds


class Cluster:
    """A cluster with its atoms ordered monomer by monomer.

    This is the atom order of the Gaussian inputs, so the labels in the
    summary (N3, H4, ...) match the atom numbers in the .gjf files.
    """

    def __init__(self, atoms, cfg):
        monomers = find_monomers(atoms, cfg.cov_tol)
        hbonds = find_hbonds(atoms, monomers, cfg)

        order = [i for members in monomers for i in members]
        new_index = {old: new for new, old in enumerate(order)}
        self.atoms = [atoms[i] for i in order]
        self.monomers = [[new_index[i] for i in members] for members in monomers]
        self.hbonds = [hb._replace(donor=new_index[hb.donor],
                                   hydrogen=new_index[hb.hydrogen],
                                   acceptor=new_index[hb.acceptor])
                       for hb in hbonds]

    def label(self, i):
        return f"{self.atoms[i].symbol}{i + 1}"

    def monomer_label(self, m, sep="-"):
        return sep.join(self.label(i) for i in self.monomers[m])

    def hbond_label(self, hb):
        return (f"{self.label(hb.donor)}-{self.label(hb.hydrogen)}"
                f"...{self.label(hb.acceptor)}")

    def without(self, *removed):
        """Atoms left after removing the given monomers."""
        return [i for m, members in enumerate(self.monomers)
                if m not in removed for i in members]

    def pairs(self):
        """Hydrogen-bonded monomer pairs, in order of appearance."""
        return list(dict.fromkeys(hb.pair for hb in self.hbonds))


# ---------------------------------------------------------------------------
# Gaussian jobs
# ---------------------------------------------------------------------------

def pair_name(kind, pair):
    return f"{kind}_M{pair[0] + 1}M{pair[1] + 1}"


def plan_jobs(cluster, prefix, out_dir, freq):
    """Return the single points needed for all hydrogen bonds, keyed by name."""
    jobs = {}

    def add(name, atoms, title, freq=False):
        jobs[name] = Job(f"{out_dir}/{prefix}_{name}.gjf", atoms,
                         f"{prefix} {title}", freq)

    n_mono = len(cluster.monomers)
    add("M", cluster.without(),
        f"parent molecule | {len(cluster.atoms)} atoms {n_mono} monomers", freq)
    for m, members in enumerate(cluster.monomers):
        add(f"mono_M{m + 1}", members,
            f"monomer M{m + 1} | {cluster.monomer_label(m)}")
    for m in range(n_mono):
        add(f"frag_M{m + 1}", cluster.without(m),
            f"primary frag | removed M{m + 1} ({cluster.monomer_label(m)})")
    for i, j in cluster.pairs():
        overlap = cluster.without(i, j)
        if overlap:  # empty when the cluster is itself a dimer
            add(pair_name("frag", (i, j)), overlap,
                f"overlap frag | removed M{i + 1} and M{j + 1}")
        add(pair_name("dimer", (i, j)), cluster.monomers[i] + cluster.monomers[j],
            f"dimer M{i + 1}M{j + 1}")
    return jobs


def write_gjf(job, atoms, cfg):
    route = f"#P {cfg.level} SP nosymm"
    if job.freq:
        route += " freq"
    if cfg.keywords:
        route += f" {cfg.keywords}"
    lines = [
        f"%chk={os.path.splitext(job.gjf)[0]}.chk",
        f"%nproc={cfg.nproc}",
        f"%mem={cfg.mem}",
        route, "",
        job.title, "",
        f"{cfg.charge} {cfg.mult}",
    ]
    lines += [str(atoms[i]) for i in job.atoms]
    with open(job.gjf, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n\n\n")


def read_log(path):
    """Return the log text if the job terminated normally, otherwise None."""
    if not os.path.isfile(path):
        return None
    with open(path, encoding="utf-8", errors="replace") as f:
        text = f.read()
    return text if "Normal termination" in text else None


# Total energies as printed by Gaussian, from the lowest to the highest level.
# The last match in the file is the energy of the requested method.
ENERGY_PATTERN = re.compile(
    r"SCF Done:.*?=\s*(?P<scf>\S+)"
    r"|\bE2\([^)]+\)\s*=\s*\S+\s+E\([^)]+\)\s*=\s*(?P<double_hybrid>\S+)"
    r"|\bEUMP2\s*=\s*(?P<mp2>\S+)"
    r"|(?<!D)E\(CORR\)\s*=\s*(?P<cc>\S+)"
    r"|\bCCSD\(T\)\s*=\s*(?P<ccsd_t>\S+)",
    re.IGNORECASE)
DIPOLE_PATTERN = re.compile(
    r"Dipole moment \(field-independent basis, Debye\).*\n.*?Tot=\s*([-\d.]+)")


def parse_log(text):
    energy = dipole = None
    for match in ENERGY_PATTERN.finditer(text):
        energy = float(match.group(match.lastgroup).upper().replace("D", "E"))
    match = DIPOLE_PATTERN.search(text)
    if match:
        dipole = float(match.group(1))
    return Result(energy, dipole)


def route_section(text):
    """Route section of a Gaussian log, with wrapped lines joined."""
    match = re.search(r"^ -+\n (#.*?)\n -+$", text, re.MULTILINE | re.DOTALL)
    return match.group(1).replace("\n ", "") if match else ""


def log_geometry(text):
    """Input geometry of a Gaussian log as (element, x, y, z) tuples."""
    match = re.search(r"Input orientation:\s*\n -+\n.*\n.*\n -+\n(.*?)\n -+\n",
                      text, re.DOTALL)
    if not match:
        return None
    geometry = []
    for line in match.group(1).splitlines():
        fields = line.split()
        geometry.append((ELEMENTS[int(fields[1]) - 1], *map(float, fields[3:6])))
    return geometry


def same_geometry(atoms, geometry):
    """True if both have the same atoms in the same places, in any order."""
    left = list(geometry)
    for atom in atoms:
        match = next((other for other in left if other[0] == atom.element
                      and all(abs(p - q) <= GEOMETRY_TOLERANCE
                              for p, q in zip(atom[1:], other[1:]))), None)
        if match is None:
            return False
        left.remove(match)
    return not left


def run_gaussian(job):
    print(f"  Running {G16}: {os.path.basename(job.gjf)}", flush=True)
    if subprocess.run([G16, job.gjf]).returncode != 0:
        warn(f"{G16} failed for {job.gjf}")


def run_missing_jobs(jobs, njob):
    todo = [job for job in jobs.values() if read_log(job.log) is None]
    if not todo:
        return
    if shutil.which(G16) is None:
        raise InputError(f"'{G16}' is not on the PATH; load Gaussian or use mode = gen.")
    print(f"\n  Running {len(todo)} Gaussian jobs, {njob} at a time ...")
    with ThreadPoolExecutor(max_workers=njob) as pool:
        list(pool.map(run_gaussian, todo))


def collect_results(jobs, atoms, cfg):
    """Read the energy and dipole moment of every finished job."""
    results = {}
    for name, job in jobs.items():
        text = read_log(job.log)
        if text is None:
            warn(f"missing or incomplete log - {job.log}")
            results[name] = Result()
            continue
        route = route_section(text)
        if route and cfg.level.lower() not in route.lower():
            warn(f"{job.log} was not run at {cfg.level}: {route}")
        results[name] = parse_log(text)
        geometry = log_geometry(text)
        if geometry and not same_geometry([atoms[i] for i in job.atoms], geometry):
            warn(f"{job.log} has another geometry than the .xyz file; "
                 "delete it and run the job again.")
            results[name] = results[name]._replace(same_geometry=False)
        if results[name].energy is None:
            warn(f"no energy found in {job.log}")
    return results


def make_fchk(jobs):
    for job in jobs:
        stem = os.path.splitext(job.gjf)[0]
        if not os.path.isfile(stem + ".chk") or os.path.isfile(stem + ".fchk"):
            continue
        if shutil.which(FORMCHK) is None:
            warn(f"'{FORMCHK}' is not on the PATH; no .fchk files written.")
            return
        print(f"  Creating .fchk: {os.path.basename(stem)}.fchk")
        subprocess.run([FORMCHK, stem + ".chk", stem + ".fchk"],
                       stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


# ---------------------------------------------------------------------------
# Hydrogen bond energies
# ---------------------------------------------------------------------------

def combine(plus, minus):
    """Sum of plus minus sum of minus in kcal/mol, or None if any is missing."""
    if None in plus or None in minus:
        return None
    return (sum(plus) - sum(minus)) * HARTREE_TO_KCAL


def rounded(value):
    return None if value is None else round(value, 3)


def hbond_energy(hb, energies):
    """Energies of one hydrogen bond from the job energies in Hartree."""
    i, j = hb.donor_mono + 1, hb.acceptor_mono + 1
    mta = rounded(combine(
        [energies[f"frag_M{i}"], energies[f"frag_M{j}"]],
        [energies[pair_name("frag", hb.pair)], energies["M"]]))
    dimer = rounded(combine(
        [energies[f"mono_M{i}"], energies[f"mono_M{j}"]],
        [energies[pair_name("dimer", hb.pair)]]))
    coop = None if None in (mta, dimer) else round(mta - dimer, 3)
    return HBEnergy(mta, dimer, coop)


def cluster_energetics(hb_energies, energies, n_mono):
    """Binding energy, sum of the MTA energies and their difference."""
    n_hb = len(hb_energies)
    binding = combine([energies[f"mono_M{m + 1}"] for m in range(n_mono)],
                      [energies["M"]])
    values = [e.mta for e in hb_energies]
    total = None if None in values else round(sum(values), 3)
    error = None if None in (binding, total) else rounded(abs(abs(binding) - total))

    def per_hb(value):
        return None if value is None else value / n_hb

    return {
        "binding": None if binding is None else abs(binding),
        "binding_avg": None if binding is None else abs(per_hb(binding)),
        "mta_sum": total,
        "mta_avg": per_hb(total),
        "error": error,
        "error_avg": per_hb(error),
    }


# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------

def fmt(value, decimals=3):
    return "pending" if value is None else f"{value:.{decimals}f}"


def header_section(cluster, cfg, xyz_file, run_time, totals):
    level = f"{cfg.level}  {cfg.keywords}" if cfg.keywords else cfg.level
    rows = [
        ("Run Time", run_time, "No. of monomers", len(cluster.monomers)),
        ("File", xyz_file, "No. of HB", len(cluster.hbonds)),
        ("Mode", cfg.mode, "Binding energy", fmt(totals["binding"])),
        ("Level of Theory", level, "Avg per HB", fmt(totals["binding_avg"])),
        ("covtol_cutoff", cfg.cov_tol, "MTA_HBEs Sum", fmt(totals["mta_sum"])),
        ("HB_acceptor", ", ".join(sorted(cfg.acceptors)),
         "Avg per MTA_HB", fmt(totals["mta_avg"])),
        ("HB_donor", ", ".join(sorted(cfg.donors)),
         "Total MTA error", fmt(totals["error"])),
        ("neigh_H_cutoff", cfg.neigh_cutoff, "Per-HB error", fmt(totals["error_avg"])),
        ("hb_distance", f"{cfg.d_min} - {cfg.d_max}", "# All energies in kcal/mol", ""),
        ("hb_angle", f"{cfg.a_min} - {cfg.a_max}", "", ""),
    ]
    lines = []
    for left, left_value, right, right_value in rows:
        line = f"  {left:<18}: {left_value}".ljust(52)
        if right:
            line += f"  {right:<20}: {right_value}"
        lines.append(line)
    return lines + [""]


def table_section(cluster, hb_energies):
    def monomer(m):
        return f"M{m + 1} [{cluster.monomer_label(m, sep=' ')}]"

    rows = [["HB Type", "Donor", "Acceptor", "r(D-H)", "r(H...A)", "r(D...A)",
             "a(D-H...A)", "HB_MTA", "HB_Dimer", "HB_Coop"]]
    for n, (hb, energy) in enumerate(zip(cluster.hbonds, hb_energies), 1):
        rows.append([
            f"HB{n} [{cluster.hbond_label(hb)}]",
            monomer(hb.donor_mono), monomer(hb.acceptor_mono),
            fmt(hb.r_dh), fmt(hb.r_ha), fmt(hb.r_da), fmt(hb.angle, 2),
            fmt(energy.mta), fmt(energy.dimer), fmt(energy.coop)])
    widths = [max(len(cell) for cell in column) + 2 for column in zip(*rows)]
    lines = ["  ".join(cell.ljust(width) for cell, width in zip(row, widths))
             for row in rows]
    return lines + [""] + shared_pair_notes(cluster)


def shared_pair_notes(cluster):
    """Point out hydrogen bonds that MTA cannot separate."""
    by_pair = {}
    for n, hb in enumerate(cluster.hbonds, 1):
        by_pair.setdefault(hb.pair, []).append(f"HB{n}")
    notes = [f"  Note: {', '.join(names)} connect the same monomers "
             f"(M{i + 1}, M{j + 1}). Each value is the energy of the whole pair, "
             f"and it enters the sum {len(names)} times."
             for (i, j), names in by_pair.items() if len(names) > 1]
    return notes + [""] if notes else []


def details_section(cluster, hb_energies, energies, xyz_file):
    rule = "-" * 95
    lines = ["  CALCULATION DETAILS", "",
             f"  {xyz_file:<24} No of Atoms: {len(cluster.atoms):<8} "
             f"No of Monomers: {len(cluster.monomers):<8} "
             f"HB detected: {len(cluster.hbonds)}", ""]

    for n, (hb, energy) in enumerate(zip(cluster.hbonds, hb_energies), 1):
        i, j = hb.donor_mono + 1, hb.acceptor_mono + 1
        columns = [("M", pair_name("dimer", hb.pair)),
                   (f"frag_M{i}", f"mono_M{i}"),
                   (f"frag_M{j}", f"mono_M{j}"),
                   (pair_name("frag", hb.pair), None)]
        lines += [f"  HB{n}: {cluster.hbond_label(hb)}", rule]
        for left, right in columns:
            title = "parent_M" if left == "M" else left
            line = f"    {title:<12}  {fmt(energies[left], 6)}".ljust(42)
            if right:
                line += f"    {right:<12}  {fmt(energies[right], 6)}"
            else:
                line += "                              # Hartree"
            lines.append(line)
        lines += [rule,
                  f"    MTA_HB{n}  : {fmt(energy.mta)} kcal/mol"
                  f"   |   Dimer : {fmt(energy.dimer)} kcal/mol"
                  f"   |   Coop  : {fmt(energy.coop)} kcal/mol", ""]
    return lines


def coordinates_section(cluster, jobs, results, prefix):
    lines = ["", "  COORDINATES", "  " + "=" * 91, ""]

    def add(name, heading):
        job = jobs[name]
        dipole = results[name].dipole
        value = "pending" if dipole is None else f"{dipole:.4f} Debye"
        lines.append(f"  # {heading}  [Dipole]  {value}")
        lines.extend([str(len(job.atoms)), job.title])
        lines.extend(str(cluster.atoms[i]) for i in job.atoms)
        lines.append("")

    def filename(name):
        return os.path.basename(jobs[name].gjf)

    n_mono = len(cluster.monomers)
    add("M", f"Parent molecule : {prefix}_M  "
             f"({len(cluster.atoms)} atoms, {n_mono} monomers)")
    for m, members in enumerate(cluster.monomers):
        add(f"mono_M{m + 1}",
            f"Monomer M{m + 1} : {cluster.monomer_label(m)}  ({len(members)} atoms)")
    for m in range(n_mono):
        name = f"frag_M{m + 1}"
        add(name, f"Primary fragment (remove M{m + 1}) : {filename(name)}")
    for pair in cluster.pairs():
        monomers = f"M{pair[0] + 1} and M{pair[1] + 1}"
        overlap, dimer = pair_name("frag", pair), pair_name("dimer", pair)
        if overlap in jobs:
            add(overlap, f"Overlap fragment (remove {monomers}) : {filename(overlap)}")
        add(dimer, f"Dimer (keep {monomers}) : {filename(dimer)}")
    return lines


# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

def process(xyz_file, cfg, verbose=False):
    """Run the whole workflow for one cluster."""
    run_time = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    if not os.path.isfile(xyz_file):
        raise InputError(f"'{xyz_file}' not found.")

    prefix = os.path.splitext(os.path.basename(xyz_file))[0]
    out_dir = prefix
    cluster = Cluster(read_xyz(xyz_file), cfg)
    if not cluster.hbonds:
        warn(f"no hydrogen bond found in {xyz_file}; check [THRESHOLDS].\n")
        return

    os.makedirs(out_dir, exist_ok=True)
    shutil.copy2(xyz_file, f"{out_dir}/{prefix}_M.xyz")
    jobs = plan_jobs(cluster, prefix, out_dir, cfg.freq)
    if cfg.mode != "calc":
        for job in jobs.values():
            write_gjf(job, cluster.atoms, cfg)

    if cfg.mode == "run":
        run_missing_jobs(jobs, cfg.njob)
    if cfg.mode == "generate":
        results = {name: Result() for name in jobs}
    else:
        results = collect_results(jobs, cluster.atoms, cfg)
        make_fchk(jobs.values() if cfg.fchk_all else [jobs["M"]])

    energies = {name: result.energy for name, result in results.items()}
    if len(cluster.monomers) == 2:
        energies[pair_name("frag", (0, 1))] = 0.0  # nothing left to calculate
    hb_energies = [hbond_energy(hb, energies) for hb in cluster.hbonds]
    if verbose:
        for n, e in enumerate(hb_energies, 1):
            print(f"    HB{n}: MTA = {fmt(e.mta)}, dimer = {fmt(e.dimer)}, "
                  f"coop = {fmt(e.coop)}")

    totals = cluster_energetics(hb_energies, energies, len(cluster.monomers))
    lines = header_section(cluster, cfg, xyz_file, run_time, totals)
    lines += table_section(cluster, hb_energies)
    changed = sum(not result.same_geometry for result in results.values())
    if changed:
        lines += [f"  WARNING: {changed} of {len(jobs)} logs have another geometry than "
                  f"{xyz_file}.", "  The energies do not belong to this structure.", ""]
    print("\n" + "\n".join(lines))

    # The details and coordinates are long; they go only to the summary file.
    lines += details_section(cluster, hb_energies, energies, xyz_file)
    lines += coordinates_section(cluster, jobs, results, prefix)
    summary = f"{out_dir}/{prefix}_summary.txt"
    with open(summary, "w", encoding="utf-8") as f:
        f.write("\n".join([LOGO] + lines))
    print(f"  Summary -> {summary}")


def main(argv=None):
    ap = argparse.ArgumentParser(
        prog="iHBEQuant", description="Individual hydrogen bond energies from MTA.")
    ap.add_argument("-c", "--config", default="INPUT.cfg",
                    help="configuration file (default: %(default)s)")
    ap.add_argument("-v", "--verbose", action="store_true",
                    help="also print the energies as they are computed")
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    args = ap.parse_args(argv)

    try:
        cfg = load_config(args.config)
    except InputError as err:
        sys.exit(f"ERROR: {err}")

    print(LOGO, end="")
    failed = 0
    for xyz_file in cfg.xyz_files:
        try:
            process(xyz_file, cfg, args.verbose)
        except InputError as err:
            print(f"  ERROR: {err}\n", file=sys.stderr)
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())

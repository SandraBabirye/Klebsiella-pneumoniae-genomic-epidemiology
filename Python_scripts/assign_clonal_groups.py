#!/usr/bin/env python3
"""
assign_clonal_groups.py
=======================
Literature-grounded (founder-anchored) clonal group (CG) assignment for
Klebsiella pneumoniae, taking a Kleborate output table as input.

Why this exists
---------------
A fixed ST->CG lookup table relabels each ST as its own "CG" and only ever
treats one group (CG258) as multi-ST, so single-locus variants (SLVs) that
carry a different ST number get fragmented into provisional singletons.
Naive goeBURST/eBURST goes the other way: on Klebsiella its SLV single-linkage
chains unrelated lineages (CG15+CG14+CG23+CG45...) into one blob because of
recombination.

This script sits in between, the way the literature does it:
  1. CURATED  : if a genome's exact ST is a documented member of a recognized
                CG, assign that CG.
  2. SLV rescue: else, if the genome's 7-locus profile is a single-locus
                variant of exactly one recognized CG *founder*, assign that CG.
                Assignment is to a FOUNDER, never transitively -> no chaining.
  3. MINOR    : else, label it honestly as a minor/singleton lineage (ST<n>),
                not a fabricated CG.

Founder profiles
----------------
Profile file can be downloaded from here curl "https://bigsdb.pasteur.fr/api/db/pubmlst_klebsiella_seqdef/schemes/1/profiles_csv"      -o klebsiella_profiles.txt
SLV rescue needs each founder's canonical 7-allele profile. Two sources:
  * --profiles PATH  : a PubMLST-style Klebsiella profiles table (columns
                       ST gapA infB mdh pgi phoE rpoB tonB ...). Authoritative;
                       recommended. Download from BIGSdb-Pasteur.
  * fallback         : derived from the input itself (the profile of each
                       founder ST where it appears as an exact call). Works
                       only for founders present in your data.

Caveats (document these):
  * SLV rescue on 7-gene MLST is an approximation of cgMLST / LIN-code
    sublineages; it is coarser.
  * The CG14 vs CG15 boundary is contested; this script keeps them separate.
  * Kleborate inexact alleles (e.g. "4*") are treated as a distinct allele
    from "4", which is what places an LV genome one locus from its nearest ST.

Usage
-----
  python assign_clonal_groups.py kleborate_output.txt \
      --output cg_assignments.tsv \
      --summary cg_summary.tsv \
      --profiles klebsiella_profiles.txt        # optional but recommended

Output columns: strain, ST, exact_st, profile, clonal_group, basis, note
"""

import argparse
import re
import sys
import csv
from collections import Counter, defaultdict
from pathlib import Path

LOCI = ["gapA", "infB", "mdh", "pgi", "phoE", "rpoB", "tonB"]

# ---------------------------------------------------------------------------
# Curated ST -> CG membership for recognized K. pneumoniae clonal groups.
# EDIT THIS BLOCK to match the reference your lab/manuscript commits to.
# Sources: Wyres et al. 2020 Nat Rev Microbiol; Rodrigues et al. (CG14/CG15,
# Microbiol Spectr 2023); Bialek-Davenet et al. 2014; Norway JAC 2022 study
# (CG258={11,340,437,512,258}; CG15={14,15,627}; CG45={45,2954}); CG258
# evolution paper (Evol Bio 2015). Multi-ST memberships are the documented,
# widely cited ones; single-ST entries rely on the SLV-rescue step below to
# pull in their locus variants.
# ---------------------------------------------------------------------------
CURATED_CG = {
    258: [258, 11, 340, 437, 512, 833, 855],
    307: [307],
    #147: [147, 392, 273],
    147: [147],
    101: [101],
    15:  [15, 627],
    14:  [14],
    29:  [29],
    231: [231],
    37:  [37],
    23:  [23],
    65:  [65],
    86:  [86],
    45:  [45, 2954],
    70:  [70],
    17:  [17],
    20:  [20],
    13:  [13],
    16:  [16],
    152: [152],
    383: [383],
    25:  [25],
    395: [395],
    380: [380],
    66:  [66],
}


def build_st_to_cg(curated):
    st2cg = {}
    for cg, members in curated.items():
        for st in members:
            st2cg[st] = cg
    return st2cg


def base_st(value):
    """Convert ST152, 152, ST48-1LV or 48-1LV to (number, is_exact)."""
    if value is None:
        return None, False

    value = str(value).strip()
    match = re.match(r"^(?:ST)?(\d+)(-\d+LV)?$", value, re.IGNORECASE)

    if not match:
        return None, False

    is_exact = match.group(2) is None
    return int(match.group(1)), is_exact


def read_kleborate(path):
    """Yield dicts with strain, raw ST, and the 7-locus profile tuple."""
    with open(path, newline="") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        # Strip Kleborate v3 module prefixes, e.g.
        # "klebsiella_pneumo_complex__mlst__ST" -> "ST"
        header = [re.sub(r"^.*__", "", c) for c in header]
        idx = {name: i for i, name in enumerate(header)}
        # locate columns by name (robust to column order / extra columns)
        strain_col = "strain" if "strain" in idx else header[0]
        missing = [c for c in ["ST"] + LOCI if c not in idx]
        if missing:
            sys.exit(f"ERROR: input is missing required column(s): {missing}\n"
                     f"Found columns: {header[:20]}...")
        for line in fh:
            if not line.strip():
                continue
            row = line.rstrip("\n").split("\t")
            profile = tuple(row[idx[l]].strip() for l in LOCI)
            yield {
                "strain": row[idx[strain_col]].strip(),
                "ST": row[idx["ST"]].strip(),
                "profile": profile,
            }



def load_reference_profiles(path):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        delimiter = "\t" if "\t" in sample else ","
        reader = csv.DictReader(fh, delimiter=delimiter)

        profiles = {}
        for row in reader:
            try:
                st = int(row.get("ST", "").strip())
            except (TypeError, ValueError):
                continue

            profiles[st] = tuple(row[locus].strip() for locus in LOCI)

    return profiles

def derive_founder_profiles_from_data(records):
    """Fallback: canonical profile per ST = its most common exact-call profile."""
    per_st = defaultdict(Counter)
    for r in records:
        st, exact = base_st(r["ST"])
        if exact and "-" not in r["profile"]:
            per_st[st][r["profile"]] += 1
    return {st: c.most_common(1)[0][0] for st, c in per_st.items() if c}


def hamming(a, b):
    return sum(1 for i in range(len(LOCI)) if a[i] != b[i])


def resolve_founders(curated, ref_profiles):
    """For each CG pick a founder ST that has a known profile."""
    founders = {}          # cg -> (founder_st, profile)
    unresolved = []
    for cg, members in curated.items():
        for candidate in [cg] + members:
            if candidate in ref_profiles:
                founders[cg] = (candidate, ref_profiles[candidate])
                break
        else:
            unresolved.append(cg)
    return founders, unresolved


def assign(records, curated, founders, do_slv=True):
    st2cg = build_st_to_cg(curated)
    results = []
    for r in records:
        st, exact = base_st(r["ST"])
        prof = r["profile"]
        cg, basis, note = None, None, None

        if "-" in prof or any(value in ("", "nan", "-", "*") for value in prof):
            cg, basis, note = "incomplete_profile", "unassigned", \
                "profile has a missing/ambiguous locus; not placed"
        elif exact and st in st2cg:
            cg = f"CG{st2cg[st]}"
            basis, note = "curated", "exact ST is a documented CG member"
        elif do_slv:
            hits = []
            for fcg, (fst, fprof) in founders.items():
                if hamming(prof, fprof) == 1:
                    hits.append(fcg)
            if len(hits) == 1:
                cg = f"CG{hits[0]}"
                basis, note = "SLV_of_founder", \
                    f"single-locus variant of the CG{hits[0]} founder"
            elif len(hits) > 1:
                chosen = sorted(hits)[0]
                cg = f"CG{chosen}"
                basis, note = "SLV_ambiguous", \
                    f"SLV of multiple founders {sorted(hits)}; assigned lowest"

        if cg is None:
            if st is not None:
                #cg = f"ST{st}_minor"
                cg = f"ST{st}"
                basis, note = "minor_lineage/Singleton", \
                    "not the founder or SLV of any recognized major CG"
            else:
                cg = "novel_unassigned"
                basis, note = "minor_lineage/Singleton", \
                    "novel/untyped profile, not near a recognized CG"

        results.append({
            "strain": r["strain"], "ST": r["ST"],
            "exact_st": st if exact else "",
            "profile": "-".join(prof),
            "clonal_group": cg, "basis": basis, "note": note,
        })
    return results


def write_tsv(rows, path, columns):
    with open(path, "w") as fh:
        fh.write("\t".join(columns) + "\n")
        for row in rows:
            fh.write("\t".join(str(row.get(c, "")) for c in columns) + "\n")


def summarize(rows):
    by_cg = defaultdict(lambda: {"genomes": 0, "sts": set(),
                                 "curated": 0, "slv": 0})
    for r in rows:
        if not r["clonal_group"].startswith("CG"):
            continue
        d = by_cg[r["clonal_group"]]
        d["genomes"] += 1
        if r["exact_st"] != "":
            d["sts"].add(r["exact_st"])
        if r["basis"] == "curated":
            d["curated"] += 1
        elif str(r["basis"]).startswith("SLV"):
            d["slv"] += 1
    out = []
    for cg, d in by_cg.items():
        out.append({"clonal_group": cg, "genomes": d["genomes"],
                    "n_STs": len(d["sts"]), "curated": d["curated"],
                    "SLV_rescued": d["slv"]})
    out.sort(key=lambda x: -x["genomes"])
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("kleborate", help="Kleborate output TSV")
    ap.add_argument("--output", "-o", default="cg_assignments.tsv",
                    help="per-genome output TSV (default: cg_assignments.tsv)")
    ap.add_argument("--summary", "-s", default="cg_summary.tsv",
                    help="per-CG summary TSV (default: cg_summary.tsv)")
    ap.add_argument("--profiles", "-p", default=None,
                    help="PubMLST Klebsiella profiles table for authoritative "
                         "founder profiles (recommended)")
    ap.add_argument("--no-slv-rescue", action="store_true",
                    help="curated membership only; skip founder-SLV rescue")
    args = ap.parse_args()

    records = list(read_kleborate(args.kleborate))
    if not records:
        sys.exit("ERROR: no records read from input.")

    if args.profiles:
        ref = load_reference_profiles(args.profiles)
        ref_source = f"PubMLST profiles ({args.profiles})"
    else:
        ref = derive_founder_profiles_from_data(records)
        ref_source = "founder profiles derived from the input data"

    founders, unresolved = resolve_founders(CURATED_CG, ref)
    rows = assign(records, CURATED_CG, founders, do_slv=not args.no_slv_rescue)

    cols = ["strain", "ST", "exact_st", "profile",
            "clonal_group", "basis", "note"]
    write_tsv(rows, args.output, cols)
    summary = summarize(rows)
    write_tsv(summary, args.summary,
              ["clonal_group", "genomes", "n_STs", "curated", "SLV_rescued"])
    output_path = Path(args.output)
    summary_path = Path(args.summary)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.parent.mkdir(parents=True, exist_ok=True)

    write_tsv(rows, str(output_path), cols)
    write_tsv(summary, str(summary_path),
                ["clonal_group", "genomes", "n_STs", "curated", "SLV_rescued"])

    # --- console report ---
    n = len(rows)
    basis_counts = Counter(r["basis"] for r in rows)
    in_cg = sum(1 for r in rows if r["clonal_group"].startswith("CG"))
    print(f"Genomes processed:            {n}")
    print(f"Founder profiles from:        {ref_source}")
    print(f"Recognized CGs anchored:      {len(founders)}/{len(CURATED_CG)}")
    if unresolved:
        print(f"CGs with no founder profile:  {sorted(unresolved)} "
              f"(supply --profiles to enable their SLV rescue)")
    print(f"Assigned to a recognized CG:  {in_cg}")
    print(f"Minor/singleton lineages:     {n - in_cg}")
    print("Assignment basis breakdown:")
    for basis, c in basis_counts.most_common():
        print(f"  {c:6d}  {basis}")
    print(f"\nWrote {args.output} and {args.summary}")


if __name__ == "__main__":
    main()

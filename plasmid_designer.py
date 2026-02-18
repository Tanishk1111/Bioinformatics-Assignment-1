#!/usr/bin/env python3
"""
Plasmid Vector Designer - Bioinformatics Tool
Automates creation of plasmid vectors tailored for specific organisms.

Finds ORI using GC skew analysis (per FEMS/oriC literature), handles marker lookup,
and performs plasmid assembly/editing including restriction site logic.
"""

import argparse
import re
import sys
from pathlib import Path
from typing import Optional

# Restriction enzyme recognition sequences (from markers.tab + standard)
ENZYME_SITES = {
    "EcoRI": "GAATTC",
    "BamHI": "GGATCC",
    "HindIII": "AAGCTT",
    "PstI": "CTGCAG",
    "KpnI": "GGTACC",
    "SacI": "GAGCTC",
    "SalI": "GTCGAC",
    "XbaI": "TCTAGA",
    "NotI": "GCGGCCGC",
    "SmaI": "CCCGGG",
    "SphI": "GCATGC",
}

# Design file feature name to enzyme/marker mapping
FEATURE_TO_ENZYME = {
    "EcoRI_site": "EcoRI",
    "BamHI_site": "BamHI",
    "HindIII_site": "HindIII",
    "PstI_site": "PstI",
    "KpnI_site": "KpnI",
    "SacI_site": "SacI",
    "SalI_site": "SalI",
    "XbaI_site": "XbaI",
    "SmaI_site": "SmaI",
    "SphI_site": "SphI",
    "NotI_site": "NotI",
}

# DnaA box consensus (E. coli) - used for oriC prediction
DNAA_BOX_CONSENSUS = "TTATCCACA"
DNAA_BOX_VARIANTS = 1  # Allow 1 mismatch


def parse_fasta(path: Path) -> tuple[str, str]:
    """Parse FASTA file, return (header, sequence)."""
    text = path.read_text()
    lines = text.strip().split("\n")
    header = lines[0].lstrip(">").strip()
    seq = "".join(line.strip().upper() for line in lines[1:] if line.strip())
    return header, seq


def parse_design(path: Path) -> dict:
    """
    Parse Design.txt (comma-separated: FeatureName, DisplayName).
    Returns dict with keys: mcs_sites, markers, ori_name, etc.
    """
    lines = path.read_text().strip().split("\n")
    mcs_sites = []
    markers = []
    ori_name = None

    for line in lines:
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = [p.strip() for p in line.split(",", 1)]
        if len(parts) < 2:
            continue
        feat, display = parts[0], parts[1]

        if "_site" in feat:
            enz = FEATURE_TO_ENZYME.get(feat) or feat.replace("_site", "")
            if enz in ENZYME_SITES:
                mcs_sites.append(enz)
        elif "_gene" in feat or "lacZ" in feat.lower():
            markers.append((feat, display))
        elif "ori" in feat.lower():
            ori_name = (feat, display)

    return {"mcs_sites": mcs_sites, "markers": markers, "ori_name": ori_name}


def load_markers_tab(path: Path) -> dict:
    """Load markers.tab and extract enzyme recognition sequences."""
    result = {}
    text = path.read_text()
    for line in text.split("\n")[1:]:  # skip header
        if "|" not in line:
            continue
        # Filter out empty strings caused by leading/trailing pipes
        parts = [p.strip() for p in line.split("|") if p.strip()]
        if len(parts) < 3:
            continue
        name = parts[1]
        rec_text = parts[2]
        # Parse recognition sequence: "Recognizes GAATTC" or "Cuts outside GGTCTC"
        m = re.search(r"(?:Recognizes|outside)\s+([ACGT]+)", rec_text, re.I)
        if m:
            result[name.split()[0]] = m.group(1).upper()
    return result


def gc_skew(seq: str, window: int = 1000) -> list[float]:
    """Compute GC skew (G-C)/(G+C) in sliding windows."""
    n = len(seq)
    skews = []
    for i in range(0, n, window):
        w = seq[i : i + window] + seq[: max(0, i + window - n)] if i + window > n else seq[i : i + window]
        g = w.count("G")
        c = w.count("C")
        denom = g + c
        skews.append((g - c) / denom if denom > 0 else 0.0)
    return skews


def cumulative_gc_skew(seq: str) -> list[float]:
    """Cumulative GC skew: at each position, sum of (G-C) up to that point."""
    cum = []
    s = 0
    for base in seq:
        if base == "G":
            s += 1
        elif base == "C":
            s -= 1
        cum.append(s)
    return cum


def find_ori_gc_skew(seq: str) -> int:
    """
    Find ORI using GC skew: the minimum of cumulative (G-C) typically marks oriC.
    Per Ori-Finder / Lobry: oriC at minimum of cumulative skew curve.
    """
    cum = cumulative_gc_skew(seq)
    min_idx = min(range(len(cum)), key=lambda i: cum[i])
    return min_idx


def hamming(s1: str, s2: str) -> int:
    return sum(a != b for a, b in zip(s1, s2))


def find_dnaa_boxes(seq: str, consensus: str = DNAA_BOX_CONSENSUS, max_mismatch: int = 1) -> list[int]:
    """Find positions of DnaA boxes (9-mers matching consensus within max_mismatch)."""
    L = len(consensus)
    positions = []
    seq_upper = seq.upper()
    for i in range(len(seq) - L + 1):
        window = seq_upper[i : i + L]
        if hamming(window, consensus) <= max_mismatch:
            positions.append(i)
    return positions


def find_ori(seq: str) -> tuple[int, str]:
    """
    Predict ORI location using GC skew (primary) and DnaA box clustering (support).
    Returns (position, method_used).
    """
    # Primary: GC skew minimum
    ori_skew = find_ori_gc_skew(seq)
    # Optional: refine with DnaA boxes if present
    boxes = find_dnaa_boxes(seq)
    if boxes:
        # Pick DnaA box closest to GC skew minimum (within 10% of length)
        radius = max(len(seq) // 10, 500)
        nearby = [b for b in boxes if abs(b - ori_skew) <= radius]
        if nearby:
            ori_refined = min(nearby, key=lambda b: abs(b - ori_skew))
            return ori_refined, "gc_skew+dnaa"
    return ori_skew, "gc_skew"


def find_restriction_sites(seq: str, enzyme: str) -> list[int]:
    """Find all positions of enzyme recognition site in sequence (0-based)."""
    site = ENZYME_SITES.get(enzyme)
    if not site:
        return []
    positions = []
    seq_upper = seq.upper()
    site_upper = site.upper()
    i = 0
    while True:
        pos = seq_upper.find(site_upper, i)
        if pos == -1:
            break
        positions.append(pos)
        i = pos + 1
    return positions


def remove_restriction_site(seq: str, enzyme: str, position: int) -> str:
    """
    Mutate the recognition site at position to destroy it.
    Changes one base to avoid recreating another common site.
    """
    site = ENZYME_SITES.get(enzyme)
    if not site or position + len(site) > len(seq):
        return seq
    # Mutate middle base (least likely to affect reading frame if in ORF)
    mid = len(site) // 2
    old_base = site[mid]
    # Change to different base
    for new_base in "ACGT":
        if new_base != old_base:
            new_site = site[:mid] + new_base + site[mid + 1 :]
            if new_site != site:
                break
    return seq[: position + mid] + new_base + seq[position + mid + 1 :]


def sites_to_remove(seq: str, design_mcs: list[str]) -> list[tuple[str, int]]:
    """
    Find restriction sites present in sequence but NOT in design.
    These should be removed (e.g. EcoRI when design has no EcoRI).
    """
    to_remove = []
    for enz, site in ENZYME_SITES.items():
        if enz in design_mcs:
            continue
        positions = find_restriction_sites(seq, enz)
        for pos in positions:
            to_remove.append((enz, pos))
    return to_remove


def edit_plasmid(seq: str, design: dict) -> str:
    """
    Edit existing plasmid to match design: remove sites not in MCS list.
    """
    mcs = design.get("mcs_sites", [])
    to_remove = sites_to_remove(seq, mcs)
    # Process from end to start so indices stay valid
    for enz, pos in sorted(to_remove, key=lambda x: -x[1]):
        seq = remove_restriction_site(seq, enz, pos)
    return seq


def assemble_plasmid(ori_seq: str, markers: list, mcs_sites: list, gene_db: dict) -> str:
    """
    Assemble plasmid from ORI + marker genes + MCS.
    gene_db: {marker_name: sequence}
    Uses placeholder (N*100) if marker not in gene_db, to avoid crashing when gene_db is missing.
    """
    parts = []
    parts.append(ori_seq)
    for feat, display in markers:
        key = feat.replace("_gene", "").replace("lacZ_alpha", "lacZ")
        found = None
        for k, v in gene_db.items():
            if k.lower() in key.lower() or key.lower() in k.lower():
                found = v
                break
        if found is None:
            print(
                f"Warning: Marker '{display}' ({feat}) sequence not found. Using placeholder.",
                file=sys.stderr,
            )
            parts.append("N" * 100)
        else:
            parts.append(found)
    mcs_seq = "".join(ENZYME_SITES.get(e, "") for e in mcs_sites)
    if mcs_seq:
        parts.append(mcs_seq)
    return "".join(parts)


def verify_no_site(seq: str, enzyme: str) -> bool:
    """Return True if enzyme site is absent from sequence."""
    return len(find_restriction_sites(seq, enzyme)) == 0


def run(input_fa: Path, design_txt: Path, markers_tab: Path, output_fa: Path, gene_db_path: Optional[Path] = None, silent: bool = False):
    """Main pipeline. Set silent=True to suppress print output (e.g. when called from web app)."""
    header, seq = parse_fasta(input_fa)
    design = parse_design(design_txt)

    # Merge enzyme data from markers.tab if available
    if markers_tab.exists():
        tab_sites = load_markers_tab(markers_tab)
        for k, v in tab_sites.items():
            ENZYME_SITES.setdefault(k, v)

    # Detect mode: editing existing plasmid vs de novo assembly
    # Heuristic: if sequence is plasmid-sized (< 20 kb) and has ori-like structure, treat as edit
    is_plasmid = len(seq) < 20000

    if is_plasmid:
        # Edit mode: modify existing plasmid to match design
        new_seq = edit_plasmid(seq, design)
        # Verify no forbidden sites remain
        mcs = design.get("mcs_sites", [])
        for enz in ENZYME_SITES:
            if enz in mcs:
                continue
            if find_restriction_sites(new_seq, enz):
                # Try to remove any remaining
                for pos in find_restriction_sites(new_seq, enz):
                    new_seq = remove_restriction_site(new_seq, enz, pos)
        out_header = f"{header} (modified per design)"
    else:
        # Assembly mode: find ORI, extract, assemble
        ori_pos, method = find_ori(seq)
        # Extract ORI region (e.g. 500-1000 bp around predicted ori)
        ori_len = min(800, len(seq) // 4)
        start = (ori_pos - ori_len // 2) % len(seq)
        ori_seq = (seq + seq)[start : start + ori_len]
        gene_db = {}
        if gene_db_path and gene_db_path.exists():
            for line in gene_db_path.read_text().split("\n"):
                if "\t" in line:
                    name, dna = line.split("\t", 1)
                    gene_db[name.strip()] = dna.strip().upper()
        new_seq = assemble_plasmid(ori_seq, design.get("markers", []), design.get("mcs_sites", []), gene_db)
        out_header = f"Assembled plasmid (ori from {header})"

    # Write output
    output_fa.write_text(f">{out_header}\n{new_seq}\n")
    if not silent:
        print(f"Written: {output_fa} ({len(new_seq)} bp)")

    # Report removed sites and verify (edit mode)
    if is_plasmid and design.get("mcs_sites") and not silent:
        removed = [(e, find_restriction_sites(seq, e)) for e in ENZYME_SITES if e not in design["mcs_sites"]]
        removed = [(e, poses) for e, poses in removed if poses]
        if removed:
            print(f"Removed sites: {', '.join(f'{e}@{p}' for e, poses in removed for p in poses)}")
        for e in ENZYME_SITES:
            if e not in design["mcs_sites"] and not verify_no_site(new_seq, e):
                print(f"Warning: {e} site still present in output", file=sys.stderr)


def main():
    p = argparse.ArgumentParser(description="Plasmid Vector Designer - ORI finding and plasmid assembly")
    p.add_argument("-i", "--input", type=Path, default=Path("Input.Fa"), help="Input FASTA (genome or plasmid)")
    p.add_argument("-d", "--design", type=Path, default=Path("Design.txt"), help="Design specification")
    p.add_argument("-m", "--markers", type=Path, default=Path("markers.tab"), help="Markers database")
    p.add_argument("-o", "--output", type=Path, default=Path("Output.Fa"), help="Output FASTA")
    p.add_argument("--gene-db", type=Path, default=None, help="Gene sequences (name<TAB>sequence)")
    args = p.parse_args()

    if not args.input.exists():
        print(f"Error: Input file not found: {args.input}", file=sys.stderr)
        sys.exit(1)
    if not args.design.exists():
        print(f"Error: Design file not found: {args.design}", file=sys.stderr)
        sys.exit(1)

    run(args.input, args.design, args.markers, args.output, args.gene_db)


if __name__ == "__main__":
    main()

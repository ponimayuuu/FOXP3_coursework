#!/usr/bin/env python3
"""Distances from FOXP3 Ala384 to DNA in the experimental structure 7TDX.

Reproduces the two numbers quoted in the manuscript:
  * the minimum distance from the CB atom of Ala384 to any DNA atom;
  * the set of protein residues with any atom within 4 A of any DNA atom.

Usage:  python3 -I dist_7tdx_A384.py <path to 7tdx.cif> [--chain A] [--resi 384]

Input: the mmCIF file as deposited, downloaded from
https://files.rcsb.org/download/7TDX.cif  (Leng et al., Immunity 2022; X-ray, 3.1 A).
Requires Biopython (tested with 1.89).
"""
import argparse
import json
import sys

from Bio.PDB import MMCIFParser, NeighborSearch

DNA_RESNAMES = {"DA", "DC", "DG", "DT", "DU", "DI"}
AA3 = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("cif")
    ap.add_argument("--chain", default="A", help="protein chain to report on")
    ap.add_argument("--resi", type=int, default=384, help="residue of interest")
    ap.add_argument("--cutoff", type=float, default=4.0,
                    help="contact cut-off in angstroms for the residue list")
    ap.add_argument("--json", dest="json_out", default=None)
    args = ap.parse_args()

    structure = MMCIFParser(QUIET=True).get_structure("s", args.cif)
    model = next(iter(structure))

    dna_atoms, protein_atoms = [], []
    for chain in model:
        for residue in chain:
            name = residue.get_resname().strip()
            if name in DNA_RESNAMES:
                dna_atoms.extend(a for a in residue if a.element != "H")
            elif name in AA3:
                protein_atoms.extend(a for a in residue if a.element != "H")

    if not dna_atoms:
        print("no DNA residues found in", args.cif, file=sys.stderr)
        return 1

    out = {
        "file": args.cif,
        "chains": sorted(c.id for c in model),
        "dna_atoms": len(dna_atoms),
        "protein_atoms": len(protein_atoms),
        "cutoff_A": args.cutoff,
    }

    # 1. minimum distance from the CB of the residue of interest to any DNA atom
    target = None
    for chain in model:
        if chain.id != args.chain:
            continue
        for residue in chain:
            if residue.id[1] == args.resi and residue.get_resname().strip() in AA3:
                target = residue
    if target is None:
        print(f"residue {args.chain}/{args.resi} not found", file=sys.stderr)
        return 1

    out["residue"] = f"{target.get_resname().strip()}{args.resi} (chain {args.chain})"
    for atom_name in ("CB", "CA"):
        if atom_name not in target:
            continue
        atom = target[atom_name]
        best = min(((atom - d, d) for d in dna_atoms), key=lambda t: t[0])
        distance, partner = best
        parent = partner.get_parent()
        out[f"min_dist_{atom_name}_to_DNA_A"] = round(float(distance), 2)
        out[f"min_dist_{atom_name}_partner"] = (
            f"{parent.get_parent().id}{parent.id[1]} "
            f"{parent.get_resname().strip()} {partner.get_id()}"
        )

    # 2. protein residues with any atom within the cut-off of any DNA atom
    search = NeighborSearch(dna_atoms)
    near = {}
    for atom in protein_atoms:
        if search.search(atom.coord, args.cutoff):
            residue = atom.get_parent()
            chain_id = residue.get_parent().id
            near.setdefault(chain_id, set()).add(
                (residue.id[1], residue.get_resname().strip())
            )
    out["residues_within_cutoff"] = {
        chain_id: [f"{name}{num}" for num, name in sorted(residues)]
        for chain_id, residues in sorted(near.items())
    }
    chain_near = {n for n, _ in near.get(args.chain, set())}
    out["target_within_cutoff"] = args.resi in chain_near

    text = json.dumps(out, indent=1)
    print(text)
    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as handle:
            handle.write(text + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

"""
HW5 - model a complex and map its interface (AlphaFold 3 / AlphaFold Server output).

Usage:
    python hw5_complex.py <job_dir_or_zip> [--chain A] [--cut 0.5] [--out results]

Works with both layouts:
  * AlphaFold Server zip:  fold_<job>_model_N.cif, fold_<job>_full_data_N.json,
                           fold_<job>_summary_confidences_N.json  (N = 0..4)
  * local AlphaFold 3 run: seed-S_sample-N/{model.cif, confidences.json,
                           summary_confidences.json}

Parts (as in the assignment):
  1. ptm / iptm / ranking_score, per-chain and per-chain-pair breakdown, PAE asymmetry
  2. inter-chain block of contact_probs beside PAE, residues above a cut-off
  3. residues -> domains -> the one sentence
  4. ruler (distances in all five samples) against contact_probs
"""
import argparse
import glob
import json
import os
import re
import sys
import zipfile

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# ------------------------------------------------------------------ CONFIG
GENE = "FOXP3"
UNIPROT = "Q9BZS1"
# Same domain table as HW4 (InterPro IPR013087, IPR001766; PROSITE PS52079).
DOMAINS = [
    ("N-terminal repressor region", 1, 196),
    ("C2H2 zinc finger (IPR013087)", 199, 222),
    ("Leucine zipper (PS52079)", 223, 263),
    ("ZF-LZ linker to forkhead", 264, 334),
    ("Forkhead domain (IPR001766)", 335, 423),
    ("C-terminal tail", 424, 431),
]
OFFSET = 0                    # full-length protein submitted -> no numbering offset
VARIANT = ("A384T", 384)      # carried over from HW3/HW4
CONTACT_CUT_A = 8.0           # contact_probs threshold is fixed by the model (8 A)
CUTS = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]

AA3 = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU",
       "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
PURINES = {"DA", "DG", "A", "G"}
PYRIMIDINES = {"DC", "DT", "C", "U"}


# ------------------------------------------------------------------ LOADING
def unpack(path):
    if zipfile.is_zipfile(path):
        out = os.path.splitext(path)[0]
        with zipfile.ZipFile(path) as z:
            z.extractall(out)
        return out
    return path


def find_samples(job):
    """Return a list of samples, each {name, summary, conf, cif}."""
    samples = []
    # AlphaFold Server layout
    for s in sorted(glob.glob(os.path.join(job, "**", "*_summary_confidences_*.json"), recursive=True)):
        n = re.search(r"_summary_confidences_(\d+)\.json$", s).group(1)
        stem = s[: s.rfind("_summary_confidences_")]
        samples.append({"name": f"model_{n}", "summary": s,
                        "conf": f"{stem}_full_data_{n}.json",
                        "cif": f"{stem}_model_{n}.cif"})
    if samples:
        return samples
    # local AlphaFold 3 layout
    for d in sorted(glob.glob(os.path.join(job, "**", "seed-*_sample-*"), recursive=True)):
        name = os.path.basename(d)
        samples.append({"name": name,
                        "summary": glob.glob(os.path.join(d, "*summary_confidences.json"))[0],
                        "conf": [f for f in glob.glob(os.path.join(d, "*confidences.json"))
                                 if "summary" not in f][0],
                        "cif": glob.glob(os.path.join(d, "*model.cif"))[0]})
    if not samples:
        sys.exit(f"no AlphaFold 3 samples found under {job}")
    return samples


_TOK = re.compile(r"'(?:[^']|'(?=\S))*'|\"(?:[^\"]|\"(?=\S))*\"|\S+")


def parse_cif_atoms(path):
    """Minimal mmCIF _atom_site reader (no gemmi/Biopython needed)."""
    cols, atoms, in_loop, reading = [], [], False, False
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s == "loop_":
                in_loop, reading, cols = True, False, []
                continue
            if in_loop and s.startswith("_atom_site."):
                cols.append(s.split()[0][len("_atom_site."):])
                continue
            if cols and in_loop and not reading:
                reading = True
            if reading:
                if not s or s.startswith("#") or s.startswith("_") or s == "loop_":
                    break
                f = [t.strip("'\"") for t in _TOK.findall(s)]
                r = dict(zip(cols, f))
                if r.get("group_PDB") not in ("ATOM", "HETATM"):
                    continue
                if r.get("type_symbol") == "H":
                    continue
                seq = r.get("label_seq_id", ".")
                if seq in (".", "?"):
                    seq = r.get("auth_seq_id", "1")
                atoms.append({"chain": r["label_asym_id"], "res": int(seq),
                              "comp": r["label_comp_id"], "atom": r["label_atom_id"],
                              "xyz": (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))})
    return atoms


def token_coords(atoms, tc, tr):
    """Coordinates of two candidate representative atoms per token:
       centre  = CA (protein) / C1' (nucleotide)              -- the lecture's definition
       pbeta   = CB (CA for Gly) / C4 purine / C2 pyrimidine  -- pseudo-beta, AF3 distogram target
       Ligand / per-atom tokens: the atom itself for both."""
    by_res = {}
    for a in atoms:
        by_res.setdefault((a["chain"], a["res"]), []).append(a)
    ntok = {}
    for c, r in zip(tc, tr):
        ntok[(c, r)] = ntok.get((c, r), 0) + 1
    seen = {}
    centre = np.full((len(tc), 3), np.nan)
    pbeta = np.full((len(tc), 3), np.nan)
    for k, (c, r) in enumerate(zip(tc, tr)):
        res = by_res.get((c, int(r)), [])
        if not res:
            continue
        if ntok[(c, r)] > 1:                                  # one token per atom
            i = seen.get((c, r), 0)
            seen[(c, r)] = i + 1
            centre[k] = pbeta[k] = res[i]["xyz"]
            continue
        names = {a["atom"]: a["xyz"] for a in res}
        comp = res[0]["comp"]
        if comp in AA3 or "CA" in names:
            centre[k] = names.get("CA", res[0]["xyz"])
            pbeta[k] = names.get("CB", names.get("CA", res[0]["xyz"]))
        else:
            centre[k] = names.get("C1'", res[0]["xyz"])
            pb = "C4" if comp in PURINES else "C2" if comp in PYRIMIDINES else "C1'"
            pbeta[k] = names.get(pb, centre[k])
    return centre, pbeta


def residue_plddt(atoms, plddts, chain):
    """Mean atom pLDDT per residue of one chain (atom order = mmCIF order)."""
    acc = {}
    for a, p in zip(atoms, plddts):
        if a["chain"] == chain:
            acc.setdefault(a["res"], []).append(p)
    return {r: float(np.mean(v)) for r, v in acc.items()}


def domain_of(resnum):
    for name, a, b in DOMAINS:
        if a <= resnum <= b:
            return name
    return "unannotated"


def segments(nums, gap=2):
    """[1,2,3,7,8] -> [(1,3),(7,8)]; residues closer than `gap` are merged."""
    nums = sorted(nums)
    if not nums:
        return []
    out, start, prev = [], nums[0], nums[0]
    for n in nums[1:]:
        if n - prev > gap:
            out.append((start, prev))
            start = n
        prev = n
    out.append((start, prev))
    return out


def auc(score, label):
    """Mann-Whitney AUC with tied scores sharing their average rank (contact_probs has many exact 0s)."""
    pos, neg = score[label], score[~label]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    allv = np.concatenate([pos, neg])
    uniq, inv, counts = np.unique(allv, return_inverse=True, return_counts=True)
    avg_rank = np.cumsum(counts) - (counts - 1) / 2.0
    ranks = avg_rank[inv]
    return float((ranks[: len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


# ------------------------------------------------------------------ MAIN
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("job")
    ap.add_argument("--chain", default="A", help="chain of interest (the protein)")
    ap.add_argument("--cut", type=float, default=0.5, help="contact_probs cut-off")
    ap.add_argument("--out", default="results")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    job = unpack(args.job)
    samples = find_samples(job)
    for s in samples:
        s["sum"] = json.load(open(s["summary"]))
        s["cf"] = json.load(open(s["conf"]))
    samples.sort(key=lambda s: -s["sum"]["ranking_score"])
    top = samples[0]
    res = {"job": os.path.basename(os.path.normpath(job)), "top_sample": top["name"]}

    # ---------------------------------------------------------- PART 1
    print("\n=== PART 1: global and per-chain confidence ===")
    print(f"{'sample':<12}{'ptm':>7}{'iptm':>7}{'ranking':>9}{'clash':>7}{'disord':>8}")
    res["samples"] = []
    for s in samples:
        q = s["sum"]
        print(f"{s['name']:<12}{q['ptm']:>7.3f}{q['iptm']:>7.3f}{q['ranking_score']:>9.3f}"
              f"{str(q['has_clash']):>7}{q['fraction_disordered']:>8.2f}")
        res["samples"].append({k: q[k] for k in ("ptm", "iptm", "ranking_score",
                                                   "has_clash", "fraction_disordered")} | {"name": s["name"]})
    q = top["sum"]
    # AlphaFold Server writes chain_ids per token, local AF3 per chain -> keep unique, in order
    chains = list(dict.fromkeys(q.get("chain_ids") or top["cf"]["token_chain_ids"]))
    print(f"\ntop sample = {top['name']}; chains = {chains}")
    print("chain_ptm :", dict(zip(chains, q["chain_ptm"])))
    print("chain_iptm:", dict(zip(chains, q["chain_iptm"])))
    cpi = np.array(q["chain_pair_iptm"], dtype=float)
    cpp = np.array(q["chain_pair_pae_min"], dtype=float)
    print("chain_pair_iptm (row i, col j):\n", np.round(cpi, 3))
    print("chain_pair_pae_min (row = aligned on, col = scored):\n", np.round(cpp, 2))
    res["chains"] = chains
    res["chain_ptm"] = dict(zip(chains, q["chain_ptm"]))
    res["chain_iptm"] = dict(zip(chains, q["chain_iptm"]))
    res["chain_pair_iptm"] = cpi.tolist()
    res["chain_pair_pae_min"] = cpp.tolist()

    # ---------------------------------------------------------- arrays of the top sample
    cf = top["cf"]
    cp = np.array(cf["contact_probs"], dtype=float)
    pae = np.array(cf["pae"], dtype=float)
    tc = np.array(cf["token_chain_ids"])
    tr = np.array(cf["token_res_ids"])
    A = tc == args.chain
    B = ~A
    print(f"\ntokens: {len(tc)} ({A.sum()} in chain {args.chain}, {B.sum()} in partners)")

    # is contact_probs really identical across samples (one seed)?
    diffs = [float(np.max(np.abs(np.array(s["cf"]["contact_probs"]) - cp))) for s in samples[1:]]
    pae_diffs = [float(np.max(np.abs(np.array(s["cf"]["pae"]) - pae))) for s in samples[1:]]
    print(f"max |contact_probs - top| across samples: {max(diffs) if diffs else 0:.3g}")
    print(f"max |PAE - top|           across samples: {max(pae_diffs) if pae_diffs else 0:.3g} A")
    res["contact_probs_max_diff_between_samples"] = max(diffs) if diffs else 0.0
    res["pae_max_diff_between_samples"] = max(pae_diffs) if pae_diffs else 0.0

    # PAE asymmetry of the inter-chain block, both directions
    asym = {}
    for i, ci in enumerate(chains):
        for j, cj in enumerate(chains):
            if i == j:
                continue
            blk = pae[np.ix_(tc == ci, tc == cj)]
            asym[f"{ci}->{cj}"] = {"min": float(blk.min()), "median": float(np.median(blk))}
    res["pae_block_aligned_on_row_chain"] = asym
    print("PAE blocks (aligned on first chain, error of second):")
    for k, v in asym.items():
        print(f"  {k}: min {v['min']:.2f}  median {v['median']:.2f}")

    # ---------------------------------------------------------- PART 2
    print("\n=== PART 2: inter-chain contact map ===")
    blk_cp = cp[np.ix_(A, B)]
    blk_pae_AB = pae[np.ix_(A, B)]       # align on protein residue, error of partner token
    blk_pae_BA = pae[np.ix_(B, A)].T     # align on partner token, error of protein residue
    resA = tr[A] + OFFSET
    profile = blk_cp.max(axis=1)
    best_partner = blk_cp.argmax(axis=1)
    lab_B = [f"{c}{r}" for c, r in zip(tc[B], tr[B])]

    print(f"{'cut':>6}{'n residues':>12}")
    res["cut_table"] = {}
    for c in CUTS:
        n = int((profile > c).sum())
        res["cut_table"][str(c)] = n
        print(f"{c:>6}{n:>12}")
    called = resA[profile > args.cut]
    print(f"\nresidues with max contact_probs > {args.cut}: {len(called)}")
    print(", ".join(str(r) for r in called))
    res["cut"] = args.cut
    res["called_residues"] = [int(r) for r in called]
    res["called_detail"] = [
        {"res": int(resA[k]), "max_cp": round(float(profile[k]), 3), "partner": lab_B[best_partner[k]],
         "pae_AB": round(float(blk_pae_AB[k, best_partner[k]]), 2),
         "pae_BA": round(float(blk_pae_BA[k, best_partner[k]]), 2)}
        for k in np.where(profile > args.cut)[0]]

    # per-residue pLDDT of the protein, top sample
    atoms_top = parse_cif_atoms(top["cif"])
    plddt = residue_plddt(atoms_top, cf["atom_plddts"], args.chain)

    # Fig 1: whole matrices
    bounds = [k for k in range(1, len(tc)) if tc[k] != tc[k - 1]]
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.4))
    im0 = ax[0].imshow(cp, cmap="Blues", vmin=0, vmax=1, interpolation="nearest")
    ax[0].set_title("contact_probs (identical in every sample)")
    im1 = ax[1].imshow(pae, cmap="Greens_r", vmin=0, vmax=31.75, interpolation="nearest")
    ax[1].set_title(f"PAE, {top['name']} (row = aligned on)")
    for a, im, lab in ((ax[0], im0, "P(contact, < 8 A)"), (ax[1], im1, "PAE (A)")):
        for b in bounds:
            a.axhline(b - 0.5, color="red", lw=0.6)
            a.axvline(b - 0.5, color="red", lw=0.6)
        a.set_xlabel("token")
        a.set_ylabel("token")
        fig.colorbar(im, ax=a, shrink=0.8, label=lab)
    fig.suptitle(f"{GENE} + DNA: all tokens, chains split by red lines ({', '.join(chains)})")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig1_full_matrices.png"), dpi=150)
    plt.close(fig)

    # Fig 2: inter-chain block, zoomed on the protein rows that matter
    rows = np.where(profile > 0.1)[0]          # ignore faint noise from disordered tails
    lo, hi = (max(rows.min() - 50, 0), min(rows.max() + 40, len(resA) - 1)) if len(rows) else (0, len(resA) - 1)
    fig, ax = plt.subplots(1, 3, figsize=(14, 6), sharey=True)
    ext = [-0.5, B.sum() - 0.5, resA[hi] + 0.5, resA[lo] - 0.5]
    for a, m, cmap, vmax, t in (
            (ax[0], blk_cp, "Blues", 1, "contact_probs"),
            (ax[1], blk_pae_AB, "Greens_r", 31.75, "PAE: aligned on protein,\nerror of DNA token"),
            (ax[2], blk_pae_BA, "Greens_r", 31.75, "PAE: aligned on DNA token,\nerror of protein residue")):
        im = a.imshow(m[lo:hi + 1], cmap=cmap, vmin=0, vmax=vmax, aspect="auto",
                      interpolation="nearest", extent=ext)
        a.set_title(t, fontsize=10)
        a.set_xticks(range(B.sum()))
        a.set_xticklabels(lab_B, rotation=90, fontsize=5)
        for b in [k for k in range(1, B.sum()) if tc[B][k] != tc[B][k - 1]]:
            a.axvline(b - 0.5, color="red", lw=0.8)
        fig.colorbar(im, ax=a, shrink=0.7)
    ax[0].set_ylabel(f"{GENE} residue")
    v = VARIANT[1]
    if resA[lo] <= v <= resA[hi]:
        for a in ax:
            a.axhline(v, color="magenta", lw=0.8, ls="--")
        ax[0].text(-0.4, v - 1, VARIANT[0], color="magenta", fontsize=8)
    fig.suptitle(f"Inter-chain block, protein ({args.chain}) x DNA, residues {resA[lo]}-{resA[hi]}")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig2_interface_block.png"), dpi=150)
    plt.close(fig)

    # Fig 3: profile along the protein + domains + pLDDT
    fig, ax = plt.subplots(2, 1, figsize=(12, 5.5), sharex=True,
                           gridspec_kw={"height_ratios": [3, 1.4]})
    ax[0].fill_between(resA, profile, color="#6a51a3", alpha=0.35, step="mid")
    ax[0].plot(resA, profile, color="#3f007d", lw=0.8, drawstyle="steps-mid")
    ax[0].axhline(args.cut, color="k", ls="--", lw=0.8)
    ax[0].text(resA[0] + 2, args.cut + 0.02, f"cut {args.cut}", fontsize=8)
    ax[0].axvline(v, color="magenta", ls=":", lw=1)
    ax[0].text(v + 2, 0.92, VARIANT[0], color="magenta", fontsize=8)
    ax[0].set_ylabel("max contact_probs\nto any DNA token")
    ax[0].set_ylim(0, 1.05)
    colors = ["#cccccc", "#4C72B0", "#55A868", "#dddddd", "#C44E52", "#eeeeee"]
    for (name, a, b), col in zip(DOMAINS, colors):
        ax[0].add_patch(Rectangle((a, -0.0), b - a, 0.04, color=col, transform=ax[0].transData))
    pr = np.array([plddt.get(int(r - OFFSET), np.nan) for r in resA])
    ax[1].plot(resA, pr, color="#1f77b4", lw=0.8)
    ax[1].axhline(70, color="grey", ls=":", lw=0.8)
    ax[1].set_ylabel("pLDDT")
    ax[1].set_ylim(0, 100)
    ax[1].set_xlabel(f"{GENE} residue")
    for name, a, b in DOMAINS:
        short = {"C2H2": "ZF", "Leuc": "LZ", "Fork": "Forkhead", "N-te": "N-terminal (disordered)"}.get(name[:4])
        if short:
            ax[1].text((a + b) / 2, 5, short, ha="center", fontsize=7)
    fig.suptitle("Collapsing the interface block to one number per residue")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig3_profile.png"), dpi=150)
    plt.close(fig)

    # contact_probs x PAE quadrants on the interface (slide 44)
    pae_sym = np.minimum(blk_pae_AB, blk_pae_BA)
    quad = {
        "high cp (>0.5) & low PAE (<5)": int(((blk_cp > 0.5) & (pae_sym < 5)).sum()),
        "high cp (>0.5) & high PAE (>10)": int(((blk_cp > 0.5) & (pae_sym > 10)).sum()),
        "low cp (<0.1) & low PAE (<5)": int(((blk_cp < 0.1) & (pae_sym < 5)).sum()),
        "low cp (<0.1) & high PAE (>10)": int(((blk_cp < 0.1) & (pae_sym > 10)).sum()),
        "middling cp (0.1-0.5)": int(((blk_cp >= 0.1) & (blk_cp <= 0.5)).sum()),
    }
    res["quadrants"] = quad
    print("\ncontact_probs x PAE quadrants (inter-chain pairs):")
    for k, n in quad.items():
        print(f"  {k:<34}{n:>7}")

    # ---------------------------------------------------------- PART 3
    print("\n=== PART 3: residues -> regions ===")
    segs = segments([int(r) for r in called])
    seg_txt = []
    for a, b in segs:
        dom = {domain_of(r) for r in range(a, b + 1)}
        seg_txt.append({"from": a, "to": b, "domains": sorted(dom)})
        print(f"  {a}-{b}: {', '.join(sorted(dom))}")
    res["segments"] = seg_txt
    k = int(np.where(resA == v)[0][0]) if v in resA else None
    if k is not None:
        res["variant"] = {"name": VARIANT[0], "res": v, "max_cp": round(float(profile[k]), 3),
                          "partner": lab_B[best_partner[k]],
                          "pae_min_to_DNA": round(float(pae_sym[k].min()), 2),
                          "plddt": round(plddt.get(v - OFFSET, float("nan")), 1),
                          "called": bool(profile[k] > args.cut)}
        print(f"variant {VARIANT[0]}: max contact_probs {profile[k]:.3f} "
              f"(with {lab_B[best_partner[k]]}), min PAE to DNA {pae_sym[k].min():.2f} A")

    # ---------------------------------------------------------- PART 4
    print("\n=== PART 4: ruler vs probability (all samples) ===")
    iA, iB = np.where(A)[0], np.where(B)[0]
    D = {"centre": [], "pbeta": []}
    for s in samples:
        atoms = atoms_top if s is top else parse_cif_atoms(s["cif"])
        cen, pb = token_coords(atoms, list(tc), list(tr))
        for key, xyz in (("centre", cen), ("pbeta", pb)):
            d = np.linalg.norm(xyz[iA][:, None, :] - xyz[iB][None, :, :], axis=-1)
            D[key].append(d)
    D = {k: np.stack(v) for k, v in D.items()}          # [samples, nA, nB]
    spread = D["centre"].max(0) - D["centre"].min(0)
    res["max_distance_spread_between_samples_A"] = float(np.nanmax(spread))
    print(f"largest spread of one inter-chain distance across samples: {np.nanmax(spread):.1f} A")

    # agreement of each atom definition with contact_probs
    res["ruler_agreement"] = {}
    for key in ("centre", "pbeta"):
        within = (D[key] < CONTACT_CUT_A).mean(0)        # fraction of samples within 8 A
        lab = D[key][0] < CONTACT_CUT_A
        brier = float(np.mean((blk_cp - within) ** 2))
        a = auc(blk_cp.ravel(), lab.ravel())
        res["ruler_agreement"][key] = {"auc_vs_sample0": round(a, 3), "brier_vs_5sample_freq": round(brier, 4),
                                       "n_pairs_within_8A_sample0": int(lab.sum())}
        print(f"  {key:<7} AUC(cp vs <8 A in top sample) {a:.3f}   Brier(cp vs 5-sample freq) {brier:.4f}")

    # scatter like slide 38
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    mask = (blk_cp > 0.001) | (D["centre"][0] < 20)
    for a, key, t in ((ax[0], "centre", "CA / C1' (lecture)"), (ax[1], "pbeta", "CB / C4-C2 (pseudo-beta)")):
        a.scatter(D[key][0][mask], blk_cp[mask], s=5, alpha=0.4, c="#3f007d")
        a.axvline(8, color="k", ls="--", lw=0.8)
        a.set_xlabel(f"distance in {top['name']} (A), {t}")
        a.set_ylabel("contact_probs")
        a.set_xlim(0, 30)
    ax[2].scatter(pae_sym[mask], blk_cp[mask], s=5, alpha=0.4, c="#2ca25f")
    ax[2].axhline(0.5, color="grey", ls=":")
    ax[2].axvline(5, color="grey", ls=":")
    ax[2].set_xlabel("PAE of the same pair (min of both directions, A)")
    ax[2].set_ylabel("contact_probs")
    fig.suptitle("Two numbers for the same pair: the ruler (one sample) and the probability")
    fig.tight_layout()
    fig.savefig(os.path.join(args.out, "fig4_ruler_vs_probability.png"), dpi=150)
    plt.close(fig)

    # disagreements: rank pairs by |cp - fraction of samples within 8 A| (lecture definition)
    key = "centre"
    within = (D[key] < CONTACT_CUT_A).mean(0)
    gap = blk_cp - within
    order = np.argsort(-np.abs(gap).ravel())
    rows_out = []
    for flat in order[:15]:
        a_, b_ = np.unravel_index(flat, gap.shape)
        rows_out.append({
            "protein_res": int(resA[a_]), "partner": lab_B[b_],
            "contact_probs": round(float(blk_cp[a_, b_]), 3),
            "dist_centre_per_sample": [round(float(x), 1) for x in D["centre"][:, a_, b_]],
            "dist_pbeta_per_sample": [round(float(x), 1) for x in D["pbeta"][:, a_, b_]],
            "frac_samples_within_8A_centre": float(within[a_, b_]),
            "pae_AB": round(float(blk_pae_AB[a_, b_]), 2), "pae_BA": round(float(blk_pae_BA[a_, b_]), 2),
            "plddt_res": round(plddt.get(int(resA[a_]) - OFFSET, float("nan")), 1)})
    res["disagreements"] = rows_out
    print("top disagreements (cp vs fraction of 5 samples with CA/C1' < 8 A):")
    for r in rows_out[:8]:
        print(f"  {r['protein_res']:>4} x {r['partner']:<5} cp {r['contact_probs']:.2f}  "
              f"CA/C1' {r['dist_centre_per_sample']}  pseudo-beta {r['dist_pbeta_per_sample']}  "
              f"PAE {r['pae_AB']}/{r['pae_BA']}  pLDDT {r['plddt_res']}")

    # borderline pairs: the model itself is undecided (pseudo-beta ruler shown, it is the one cp is built on)
    mid = np.argwhere((blk_cp > 0.05) & (blk_cp < 0.95))
    res["borderline_pairs"] = [
        {"protein_res": int(resA[a_]), "partner": lab_B[b_], "contact_probs": round(float(blk_cp[a_, b_]), 3),
         "dist_pbeta_per_sample": [round(float(x), 1) for x in D["pbeta"][:, a_, b_]],
         "dist_centre_per_sample": [round(float(x), 1) for x in D["centre"][:, a_, b_]],
         "pae_AB": round(float(blk_pae_AB[a_, b_]), 2), "pae_BA": round(float(blk_pae_BA[a_, b_]), 2)}
        for a_, b_ in mid]
    print("borderline pairs (0.05 < cp < 0.95), pseudo-beta distances:")
    for r in res["borderline_pairs"]:
        print(f"  {r['protein_res']:>4} x {r['partner']:<5} cp {r['contact_probs']:.2f}  "
              f"pseudo-beta {r['dist_pbeta_per_sample']}  CA/C1' {r['dist_centre_per_sample']}")

    # the all-atom interface: what a crystallographer would call "touching DNA" (any heavy atoms <= 4 A)
    allatom = []
    for s in samples:
        atoms = atoms_top if s is top else parse_cif_atoms(s["cif"])
        pa = [a for a in atoms if a["chain"] == args.chain]
        pb = np.array([a["xyz"] for a in atoms if a["chain"] != args.chain])
        xyz = np.array([a["xyz"] for a in pa])
        dmin = np.sqrt(((xyz[:, None, :] - pb[None, :, :]) ** 2).sum(-1)).min(1)
        per_res = {}
        for a, d in zip(pa, dmin):
            per_res[a["res"]] = min(per_res.get(a["res"], 99.0), float(d))
        allatom.append(per_res)
    touch0 = {r for r, d in allatom[0].items() if d <= 4.0}
    touch_all = {r for r in touch0 if all(aa.get(r, 99) <= 4.0 for aa in allatom)}
    called_set = {int(r) for r in called}
    lab_touch = np.array([int(r - OFFSET) in touch0 for r in resA])
    res["allatom_interface"] = {
        "residues_within_4A_top": sorted(touch0),
        "residues_within_4A_all_samples": sorted(touch_all),
        "called_and_touching": sorted(called_set & touch0),
        "touching_not_called": sorted(touch0 - called_set),
        "profile_auc_vs_4A_contacts": round(auc(profile, lab_touch), 3),
        "min_heavy_atom_dist_called": {str(r): [round(aa.get(r, 99), 1) for aa in allatom] for r in sorted(called_set)}}
    print(f"\nall-atom interface (any heavy atom <= 4 A from DNA, {top['name']}): {len(touch0)} residues")
    print("  ", sorted(touch0))
    print(f"  touching in all 5 samples: {len(touch_all)}; called by cp>{args.cut}: {len(called_set)}, "
          f"all touching: {called_set <= touch0}")
    print(f"  AUC of the cp profile against 4 A contacts: {res['allatom_interface']['profile_auc_vs_4A_contacts']}")

    # distances for the called residues (best partner), all samples
    res["called_distances"] = []
    for kk in np.where(profile > args.cut)[0]:
        j = best_partner[kk]
        res["called_distances"].append({
            "res": int(resA[kk]), "partner": lab_B[j], "cp": round(float(blk_cp[kk, j]), 3),
            "centre": [round(float(x), 1) for x in D["centre"][:, kk, j]],
            "pbeta": [round(float(x), 1) for x in D["pbeta"][:, kk, j]]})

    with open(os.path.join(args.out, "results_HW5.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print(f"\nwritten: {args.out}/results_HW5.json and fig1-fig4")


if __name__ == "__main__":
    main()

"""
HW6 - a Protein-Variant-Phenotype (PVP) map of FOXP3 (Lecture 6).

Usage:
    python hw6_pvp.py [--pae data/AF-...pae.json] [--plddt data/AF-...confidence.json]
                      [--af3 ../HW5/fold_foxp3_fkhsite_dna/fold_foxp3_fkhsite_dna_full_data_0.json]
                      [--t 5] [--out results]

Parts (as in the assignment):
  1. protein layer: AFDB PAE -> subdomains (threshold on BOTH axes), compared with InterPro
  2. variant layer: reported variants -> subdomains (data/variants_FOXP3.csv)
  3. phenotype layer: variant -> subdomain -> phenotype table (data/phenotype_FOXP3.csv)
  4. (the clinical question is answered in the report, numbers come from parts 1-2)
"""
import argparse
import csv
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# ------------------------------------------------------------------ CONFIG
GENE = "FOXP3"
UNIPROT = "Q9BZS1"
# Same annotation table as HW4/HW5 (InterPro IPR013087, IPR001766; PROSITE PS52079).
DOMAINS = [
    ("N-terminal region", 1, 196),
    ("ZF (IPR013087)", 199, 222),
    ("LZ (PS52079)", 223, 263),
    ("linker", 264, 334),
    ("Forkhead (IPR001766)", 335, 423),
    ("C-tail", 424, 431),
]
THRESHOLDS = [3.0, 5.0, 8.0]   # PAE thresholds tried; 5 A is the one used
MIN_PARTNERS = 10              # a residue is "packed" if it has >= 10 partners below t
MIN_SEQ_SEP = 5                # partners closer than this in sequence do not count
CONTACT_CUT = 0.5              # contact_probs cut from HW5
TRAITS = [("enteropathy", "HP:0002028"), ("T1D", "HP:0100651"),
          ("dermatitis", "HP:0000964"), ("nephropathy", "HP:0000112")]
HERE = os.path.dirname(os.path.abspath(__file__))


# ------------------------------------------------------------------ LOADING
def load_pae(path):
    d = json.load(open(path))
    d = d[0] if isinstance(d, list) else d
    return np.array(d["predicted_aligned_error"], float)


def load_plddt(path):
    return np.array(json.load(open(path))["confidenceScore"], float)


def load_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def dna_profile(path):
    """Best contact_probs of each FOXP3 residue with any nucleotide (HW5 run)."""
    if not path or not os.path.exists(path):
        return None
    d = json.load(open(path))
    cp = np.array(d["contact_probs"], float)
    tc = np.array(d["token_chain_ids"])
    tr = np.array(d["token_res_ids"])
    prof = cp[np.ix_(tc == "A", tc != "A")].max(axis=1)
    return dict(zip(tr[tc == "A"].tolist(), prof.tolist()))


# ------------------------------------------------------------------ PART 1
def call_subdomains(pae, t):
    """Residues packed on BOTH axes (PAE[i,j] < t and PAE[j,i] < t), grouped by connectivity."""
    m = np.maximum(pae, pae.T)                       # both directions must pass
    i, j = np.indices(m.shape)
    adj = (m < t) & (np.abs(i - j) >= MIN_SEQ_SEP)
    core = set(np.where(adj.sum(1) >= MIN_PARTNERS)[0].tolist())
    label, blocks = {}, []
    for s in sorted(core):
        if s in label:
            continue
        stack, members = [s], [s]
        label[s] = len(blocks)
        while stack:
            u = stack.pop()
            for v in np.where(adj[u])[0].tolist():
                if v in core and v not in label:
                    label[v] = len(blocks)
                    stack.append(v)
                    members.append(v)
        res = np.array(sorted(members)) + 1
        blocks.append({"start": int(res.min()), "end": int(res.max()), "n_packed": len(res),
                       "residues": res.tolist()})
    return sorted(blocks, key=lambda b: b["start"])


def block_pae(pae, a, b):
    blk = np.maximum(pae, pae.T)[a[0] - 1:a[1], b[0] - 1:b[1]]
    return {"mean": float(blk.mean()), "median": float(np.median(blk)),
            "frac_below_5": float((blk < 5).mean())}


def name_block(b):
    mid = (b["start"] + b["end"]) / 2
    if mid < 300:
        return "SD1 ZF-LZ"
    return "SD2 forkhead"


def where(res, blocks):
    for b in blocks:
        if res in b["residues"]:
            return b["name"], "packed"
        if b["start"] <= res <= b["end"]:
            return b["name"], "in span, not packed"
    return "no block", "-"


# ------------------------------------------------------------------ FIGURES
def fig_protein_layer(plddt, blocks, variants, prof, out):
    n = len(plddt)
    x = np.arange(1, n + 1)
    fig, ax = plt.subplots(2, 1, figsize=(12, 5.2), sharex=True,
                           gridspec_kw={"height_ratios": [3, 1.6]})
    ax[0].fill_between(x, plddt, color="#9db4c8", alpha=.6)
    ax[0].plot(x, plddt, color="#1f3b57", lw=.8)
    for y in (50, 70, 90):
        ax[0].axhline(y, color="grey", lw=.5, ls=":")
    for b in blocks:
        ax[0].axvspan(b["start"], b["end"], color="#2a9d8f", alpha=.15)
        ax[0].text((b["start"] + b["end"]) / 2, 103, b["name"], ha="center", fontsize=8,
                   color="#1d6b61")
    if prof:
        site = [r for r, p in prof.items() if p > CONTACT_CUT]
        ax[0].axvspan(min(site) - .5, max(site) + .5, color="#e9c46a", alpha=.7)
        ax[0].text(max(site) + 3, 8, f"DNA site {min(site)}-{max(site)}\n(AF3 contact_probs > {CONTACT_CUT})",
                   fontsize=7, color="#8a6d1d")
    ax[0].set_ylim(0, 110)
    ax[0].set_ylabel("pLDDT")
    ax[0].set_title(f"{GENE} ({UNIPROT}): confidence, PAE subdomains, DNA site, reported variants")
    # annotation / subdomain / variant tracks
    a = ax[1]
    for k, (nm, s, e) in enumerate(DOMAINS):
        a.add_patch(Rectangle((s, 2.1), e - s + 1, .7, color="#577590" if k % 2 else "#90a8c3"))
        if e - s > 20:
            a.text((s + e) / 2, 2.45, nm, ha="center", va="center", fontsize=6.5, color="white")
    for b in blocks:
        a.add_patch(Rectangle((b["start"], 1.1), b["end"] - b["start"] + 1, .7, color="#2a9d8f"))
        a.text((b["start"] + b["end"]) / 2, 1.45, b["name"], ha="center", va="center",
               fontsize=6.5, color="white")
    for v in variants:
        if not v["residue"]:
            continue
        r = int(v["residue"])
        col = "#c0392b" if v["admitted"] == "yes" else "#999999"
        a.plot([r, r], [.1, .8], color=col, lw=1.5)
    a.set_yticks([.45, 1.45, 2.45])
    a.set_yticklabels(["variants\n(grey = excluded)", "PAE subdomains", "annotation"], fontsize=7)
    a.set_ylim(0, 3)
    a.set_xlim(1, n)
    a.set_xlabel(f"residue in {GENE}")
    fig.tight_layout()
    fig.savefig(out, dpi=160)
    plt.close(fig)


def fig_pae(pae, calls, out):
    fig, axs = plt.subplots(1, len(calls), figsize=(5 * len(calls), 4.6))
    for ax, (t, blocks) in zip(axs, calls):
        im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=30, origin="lower",
                       extent=(.5, pae.shape[0] + .5, .5, pae.shape[0] + .5))
        for b in blocks:
            w = b["end"] - b["start"] + 1
            ax.add_patch(Rectangle((b["start"] - .5, b["start"] - .5), w, w, fill=False,
                                   ec="#d62828", lw=1.3))
            ax.text(b["end"] + 4, b["start"], f"{b['start']}-{b['end']}", fontsize=7, color="#d62828")
        ax.set_title(f"PAE < {t:g} A on both axes, >= {MIN_PARTNERS} partners")
        ax.set_xlabel("scored residue j")
        ax.set_ylabel("aligned on residue i")
    fig.colorbar(im, ax=axs, shrink=.8, label="PAE (A)")
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)


def fig_pvp(pae, blocks, pheno, out):
    """Lecture slide 32 style: one PAE map per trait, one horizontal line per variant.
    Absences drawn first, presences on top. One line per variant, not per patient."""
    colours = {"P": "#d62828", "A": "#1d70b8"}
    fig, axs = plt.subplots(2, 2, figsize=(11, 10))
    n = pae.shape[0]
    for ax, (trait, hpo) in zip(axs.ravel(), TRAITS):
        ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=30, origin="lower", alpha=.75,
                  extent=(.5, n + .5, .5, n + .5))
        for b in blocks:
            w = b["end"] - b["start"] + 1
            ax.add_patch(Rectangle((b["start"] - .5, b["start"] - .5), w, w, fill=False,
                                   ec="black", lw=.8, ls="--"))
        by_var = {}
        for r in pheno:
            if "EXCLUDED" in r["other"]:
                continue
            by_var.setdefault(int(r["residue"]), []).append(r[trait])
        for state in ("NR", "A", "P"):                 # drawing order = layering
            for res, vals in sorted(by_var.items()):
                top = "P" if "P" in vals else ("A" if "A" in vals else "NR")
                if top != state:
                    continue
                if state == "NR":
                    ax.axhline(res, color="#bbbbbb", lw=.8, ls=":")
                    continue
                if state == "P" and "A" in vals:
                    # mixed variant: blue underneath, dashed red on top, so the absence stays visible
                    ax.axhline(res, color=colours["A"], lw=2.6)
                    ax.axhline(res, color=colours["P"], lw=2.6, ls=(0, (4, 4)))
                    ax.text(n + 3, res, f"{vals.count('P')}P/{vals.count('A')}A", fontsize=6.5,
                            va="center", color="#5a2a82")
                else:
                    ax.axhline(res, color=colours[state], lw=2.2)
        ax.set_title(f"{trait} ({hpo})", fontsize=10)
        ax.set_xlim(.5, n + .5)
        ax.set_ylim(.5, n + .5)
    fig.suptitle(f"PVP map of {GENE} (one line per variant, dashed boxes = PAE subdomains)\n"
                 f"red = present, blue = examined and absent, red/blue dashed = both "
                 f"(nP/nA patients), grey dotted = not reported / NA", fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


# ------------------------------------------------------------------ MAIN
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pae", default=os.path.join(HERE, "data", "AF-Q9BZS1-F1-predicted_aligned_error_v6.json"))
    ap.add_argument("--plddt", default=os.path.join(HERE, "data", "AF-Q9BZS1-F1-confidence_v6.json"))
    ap.add_argument("--af3", default=os.path.join(HERE, "..", "HW5", "fold_foxp3_fkhsite_dna",
                                                   "fold_foxp3_fkhsite_dna_full_data_0.json"))
    ap.add_argument("--t", type=float, default=5.0)
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    log = []

    def say(s=""):
        print(s)
        log.append(s)

    pae, plddt = load_pae(a.pae), load_plddt(a.plddt)
    n = len(plddt)
    say(f"{GENE} {UNIPROT}: {n} residues, PAE {pae.shape}, max {pae.max():g} A, "
        f"asymmetry max |PAE-PAE.T| = {np.abs(pae - pae.T).max():.1f} A")

    # ---- part 1
    calls = []
    for t in THRESHOLDS:
        bl = call_subdomains(pae, t)
        for b in bl:
            b["name"] = name_block(b)
            b["mean_plddt_packed"] = float(plddt[np.array(b["residues"]) - 1].mean())
        calls.append((t, bl))
        say(f"t = {t:g} A: " + "; ".join(f"{b['name']} {b['start']}-{b['end']} "
                                        f"({b['n_packed']} packed, pLDDT {b['mean_plddt_packed']:.1f})"
                                        for b in bl))
    blocks = dict(calls)[a.t]
    say("")
    say("Pairwise PAE between annotated units (max of both directions):")
    pairs = {"ZF x LZ": ((199, 222), (223, 263)), "ZF x ZF": ((199, 222), (199, 222)),
             "LZ x LZ": ((223, 263), (223, 263)), "FKH x FKH": ((335, 423), (335, 423)),
             "ZF-LZ x FKH": ((199, 263), (335, 423)), "FKH x C-tail 415-431": ((335, 414), (415, 431))}
    pair_stats = {}
    for k, (x, y) in pairs.items():
        pair_stats[k] = block_pae(pae, x, y)
        s = pair_stats[k]
        say(f"  {k:22s} mean {s['mean']:5.1f}  median {s['median']:5.1f}  frac<5A {s['frac_below_5']:.2f}")

    prof = dna_profile(a.af3)
    site = sorted(r for r, p in prof.items() if p > CONTACT_CUT) if prof else []
    say(f"\nFunction layer (HW5 AF3 contact_probs > {CONTACT_CUT}): {site}")

    # ---- part 2
    variants = load_csv(os.path.join(HERE, "data", "variants_FOXP3.csv"))
    m = np.maximum(pae, pae.T)
    say("\nVariant layer:")
    vrows, admitted = [], []
    for v in variants:
        if not v["residue"]:
            say(f"  {v['variant']:20s} excluded: {v['reason']}")
            continue
        r = int(v["residue"])
        blk, how = where(r, blocks)
        coupled = int(((m[r - 1] < a.t)).sum())
        row = dict(variant=v["variant"], residue=r, block=blk, how=how, plddt=float(plddt[r - 1]),
                   coupled_residues=coupled, admitted=v["admitted"],
                   dna_cp=(prof.get(r) if prof else None))
        vrows.append(row)
        flag = "" if v["admitted"] == "yes" else f"   EXCLUDED: {v['reason']}"
        say(f"  {v['variant']:20s} {r:4d}  {blk:13s} {how:20s} pLDDT {plddt[r-1]:5.1f}  "
            f"partners<{a.t:g}A {coupled:3d}  DNA cp {row['dna_cp'] if row['dna_cp'] is None else round(row['dna_cp'], 2)}{flag}")
        if v["admitted"] == "yes":
            admitted.append(r)
    adm = np.array(sorted(set(admitted)))
    reach = np.where((m[adm - 1] < a.t).any(0))[0] + 1
    say(f"\n{len(adm)} admitted positions ({100*len(adm)/n:.1f} % of chain) are within PAE < {a.t:g} A "
        f"of {len(reach)} residues ({100*len(reach)/n:.1f} % of chain)")
    per_block = {}
    for b in blocks + [{"name": "no block"}]:
        k = sum(1 for r in adm if where(int(r), blocks)[0] == b["name"])
        per_block[b["name"]] = k
    span = {b["name"]: b["end"] - b["start"] + 1 for b in blocks}
    span["no block"] = n - sum(span.values())
    for k in per_block:
        say(f"  {k:13s} {per_block[k]:2d} admitted positions over {span[k]:3d} residues "
            f"({100*span[k]/n:.0f} % of chain)")

    # ---- part 3
    pheno = load_csv(os.path.join(HERE, "data", "phenotype_FOXP3.csv"))
    say("\nPhenotype layer (P present / A examined and absent / NR not reported / NA conflicting):")
    summary = {}
    for trait, hpo in TRAITS:
        cnt = {}
        for r in pheno:
            if "EXCLUDED" in r["other"]:
                continue
            blk = where(int(r["residue"]), blocks)[0]
            cnt.setdefault(blk, {"P": 0, "A": 0, "NR": 0, "NA": 0})[r[trait]] += 1
        summary[trait] = cnt
        say(f"  {trait} ({hpo}): " + "; ".join(f"{k}: " + " ".join(f"{s}={c}" for s, c in v.items() if c)
                                              for k, v in cnt.items()))
    absent = [(r["variant"], r["source"]) for r in pheno if r["enteropathy"] == "A" and "EXCLUDED" not in r["other"]]
    say(f"  'examined and absent' rows for enteropathy: {absent}")

    # ---- figures and dump
    fig_protein_layer(plddt, blocks, variants, prof, os.path.join(a.out, "fig1_protein_layer.png"))
    fig_pae(pae, calls[:2], os.path.join(a.out, "fig2_pae_subdomains.png"))
    fig_pvp(pae, blocks, pheno, os.path.join(a.out, "fig3_pvp_map.png"))
    json.dump({"subdomains": {f"{t:g}": [{k: v for k, v in b.items() if k != "residues"} for b in bl]
                              for t, bl in calls},
               "pair_pae": pair_stats, "dna_site": site, "variants": vrows,
               "coupled_fraction": len(reach) / n, "per_block": per_block, "phenotype_summary": summary},
              open(os.path.join(a.out, "results_HW6.json"), "w"), indent=1)
    open(os.path.join(a.out, "run_log.txt"), "w", encoding="utf-8").write("\n".join(log) + "\n")


if __name__ == "__main__":
    main()

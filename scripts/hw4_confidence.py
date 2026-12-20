"""Homework 4 -- read the confidence of your own protein.

Pulls the AlphaFold DB entry for FOXP3 (UniProt Q9BZS1) through the public API:
the model, the per-residue pLDDT document, the PAE matrix and the AlphaMissense
substitution table. Then computes everything the four tasks ask for and writes

    data/                 raw downloads (model, confidence JSON, PAE JSON, AM CSV)
    results_FOXP3.json    every number quoted in the report
    fig1_plddt.png        pLDDT along the sequence with domains and variants
    fig2_pae.png          PAE matrix with the domain blocks outlined

Run:  py -3 hw4_confidence.py
"""
import csv
import io
import json
import os
import statistics as st
import sys

import numpy as np
import requests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# ------------------------------------------------------------------ CONFIG
UNIPROT = "Q9BZS1"            # FOXP3, 431 aa
GENE = "FOXP3"

# Domain boundaries: InterPro (IPR013087 zinc finger, IPR001766 fork head) and
# the PROSITE/UniProt FoxP leucine-zipper profile PS52079. The N-terminal
# repressor region and the linker are the stretches between them.
DOMAINS = [
    ("N-terminal repressor region", 1, 196),
    ("C2H2 zinc finger (IPR013087)", 199, 222),
    ("Leucine zipper (PS52079)", 223, 263),
    ("ZF-LZ linker to forkhead", 264, 334),
    ("Forkhead domain (IPR001766)", 335, 423),
    ("C-terminal tail", 424, 431),
]

# Regions compared in task 3 (PAE). ZF+LZ form one contiguous structured unit.
REGION_A = ("ZF + LZ", 199, 263)
REGION_B = ("Forkhead", 335, 423)

# My variant, carried over from HW3 (ClinVar P/LP for IPEX).
VARIANTS = [
    ("c.1150G>A", "A384T", "VCV000011410"),   # forkhead helix H3, DNA contact
]

# ClinGen calibration of AlphaMissense (Bergquist et al., Genet Med 2025, Table 1)
AM_BINS = [
    (0.990, "PP3_Strong"), (0.972, "PP3 (+3 points)"), (0.906, "PP3_Moderate"),
    (0.792, "PP3_Supporting"), (0.170, "indeterminate (no PP3/BP4)"),
    (0.100, "BP4_Supporting"), (0.071, "BP4_Moderate"), (0.0, "BP4 (-3 points)"),
]

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
API = "https://alphafold.ebi.ac.uk/api/prediction/"


# ------------------------------------------------------------------ fetch
def fetch(url, fname):
    path = os.path.join(DATA, fname)
    if not os.path.exists(path):
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        with open(path, "wb") as fh:
            fh.write(r.content)
    return path


def get_entry(acc):
    r = requests.get(API + acc, timeout=60)
    r.raise_for_status()
    entries = [e for e in r.json() if e.get("uniprotAccession") == acc
               and e.get("entryId", "").endswith(f"{acc}-F1")]
    if not entries:
        sys.exit(f"No canonical AlphaFold entry for {acc}")
    return entries[0]


def band_fractions(p):
    p = np.asarray(p)
    return {
        "very_high (>90)": float(np.mean(p > 90)),
        "confident (70-90)": float(np.mean((p > 70) & (p <= 90))),
        "low (50-70)": float(np.mean((p > 50) & (p <= 70))),
        "very_low (<50)": float(np.mean(p <= 50)),
    }


def am_bin(score):
    for cut, label in AM_BINS:
        if score >= cut:
            return label


def block(pae, a, b):
    """Mean PAE of the block rows a (aligned on) x columns b (error measured at)."""
    return float(pae[a[1] - 1:a[2], b[1] - 1:b[2]].mean())


def plddt_colour(v):
    """AlphaFold DB colour scheme for the four pLDDT bands."""
    return "#0053D6" if v > 90 else "#65CBF3" if v > 70 else "#FFDB13" if v > 50 else "#FF7D45"


def am_heatmap(v, am, plddt, seq, entry, flank=30):
    """Every substitution around the variant, pLDDT bar above (layout of lecture slide 47)."""
    from matplotlib.colors import LinearSegmentedColormap
    order = "GAVLIPFMWCSTYNQDEKRH"
    lo, hi = max(1, v["position"] - flank), min(len(seq), v["position"] + 47)
    cols = list(range(lo, hi + 1))
    mat = np.full((len(order), len(cols)), np.nan)
    for j, pos in enumerate(cols):
        for i, aa in enumerate(order):
            if aa != seq[pos - 1]:
                mat[i, j] = am[f"{seq[pos - 1]}{pos}{aa}"][0]
    # colour scale breaks at the published class thresholds 0.34 and 0.564
    cmap = LinearSegmentedColormap.from_list("am", [
        (0.0, "#08306B"), (0.34, "#9ECAE1"), (0.45, "#F7F7F7"), (0.564, "#FCBBA1"), (1.0, "#67000D")])
    cmap.set_bad("white")

    fig = plt.figure(figsize=(10, 5.4))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 4.5], width_ratios=[40, 1], hspace=0.06, wspace=0.03)
    axb = fig.add_subplot(gs[0, 0]); axh = fig.add_subplot(gs[1, 0], sharex=axb)
    cax = fig.add_subplot(gs[:, 1])
    axb.bar(cols, [plddt[p - 1] for p in cols], width=1.0,
            color=[plddt_colour(plddt[p - 1]) for p in cols])
    axb.set_ylim(0, 100); axb.set_yticks([0, 50, 100]); axb.set_ylabel("pLDDT")
    axb.tick_params(labelbottom=False)
    axb.set_title("Every possible substitution around the variant, with the model's confidence above it",
                  fontsize=10)
    im = axh.imshow(mat, cmap=cmap, vmin=0, vmax=1, aspect="auto", interpolation="nearest",
                    extent=(lo - 0.5, hi + 0.5, len(order) - 0.5, -0.5))
    axh.set_yticks(range(len(order))); axh.set_yticklabels(list(order), fontsize=8)
    axh.set_ylabel("substituted residue"); axh.set_xlabel(f"residue number of {GENE}")
    r = order.index(v["protein"][-1])
    axh.add_patch(Rectangle((v["position"] - 0.5, r - 0.5), 1, 1, fill=False, ec="white", lw=3))
    axh.add_patch(Rectangle((v["position"] - 0.5, r - 0.5), 1, 1, fill=False, ec="black", lw=1.4))
    cb = fig.colorbar(im, cax=cax, ticks=[0, 0.34, 0.564, 1])
    cb.set_label("AlphaMissense pathogenicity")
    fig.text(0.5, 0.005, f"AlphaMissense table {entry}-aa-substitutions.csv and the pLDDT document for "
             "the same model. Colour scale breaks at the published class thresholds 0.34 and 0.564. "
             "Black box: p.(Ala384Thr).", ha="center", fontsize=7, color="grey")
    fig.savefig(os.path.join(HERE, "fig3_alphamissense.png"), dpi=160, bbox_inches="tight")
    plt.close(fig)


# ------------------------------------------------------------------ main
def main():
    os.makedirs(DATA, exist_ok=True)
    e = get_entry(UNIPROT)
    ver = e["latestVersion"]
    pdb = fetch(e["pdbUrl"], os.path.basename(e["pdbUrl"]))
    conf = json.load(open(fetch(e["plddtDocUrl"], os.path.basename(e["plddtDocUrl"]))))
    paej = json.load(open(fetch(e["paeDocUrl"], os.path.basename(e["paeDocUrl"]))))
    amcsv = fetch(e["amAnnotationsUrl"], os.path.basename(e["amAnnotationsUrl"]))

    res = conf["residueNumber"]
    plddt = np.array(conf["confidenceScore"], dtype=float)
    seq = e["sequence"]
    n = len(seq)
    assert len(plddt) == n == res[-1]

    # sanity: pLDDT in the B-factor column of the model = confidence document
    bf = {}
    for line in open(pdb):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            bf[int(line[22:26])] = float(line[60:66])
    max_dev = max(abs(bf[i + 1] - plddt[i]) for i in range(n))

    pae_d = paej[0] if isinstance(paej, list) else paej
    pae = np.array(pae_d["predicted_aligned_error"], dtype=float)
    pae_max = float(pae_d.get("max_predicted_aligned_error", pae.max()))
    assert pae.shape == (n, n)

    out = {"entry": e["entryId"], "model_version": ver,
           "model_created": e["modelCreatedDate"], "length": n,
           "pdb_bfactor_vs_json_max_abs_diff": max_dev,
           "api_globalMetricValue": e["globalMetricValue"],
           "api_fractions": {k: e[k] for k in ("fractionPlddtVeryHigh", "fractionPlddtConfident",
                                               "fractionPlddtLow", "fractionPlddtVeryLow")}}

    # ---- task 1: whole-protein summary
    out["task1"] = {
        "mean": float(plddt.mean()), "median": float(np.median(plddt)),
        "sd": float(plddt.std(ddof=1)),
        "bands": band_fractions(plddt),
        "longest_run_below_50": None,
    }
    runs, cur = [], None
    for i, v in enumerate(plddt, 1):
        if v < 50:
            cur = [i, i] if cur is None else [cur[0], i]
        else:
            if cur: runs.append(cur)
            cur = None
    if cur: runs.append(cur)
    out["task1"]["runs_below_50_len>=10"] = [r for r in runs if r[1] - r[0] + 1 >= 10]

    # ---- task 2: domains and variants
    dom = []
    for name, s, t in DOMAINS:
        p = plddt[s - 1:t]
        dom.append({"name": name, "start": s, "end": t, "n": t - s + 1,
                    "mean": float(p.mean()), "median": float(np.median(p)),
                    "min": float(p.min()), "max": float(p.max()),
                    "bands": band_fractions(p)})
    out["task2_domains"] = dom

    # ---- task 4 / task 2: AlphaMissense table
    am = {}
    with open(amcsv) as fh:
        for row in csv.DictReader(fh):
            am[row["protein_variant"]] = (float(row["am_pathogenicity"]), row["am_class"])

    var = []
    for hgvs, pv, vcv in VARIANTS:
        pos = int(pv[1:-1])
        assert seq[pos - 1] == pv[0], f"{pv}: reference residue mismatch"
        s, c = am[pv]
        site = [am[f"{pv[0]}{pos}{aa}"][0] for aa in "ACDEFGHIKLMNPQRSTVWY" if aa != pv[0]]
        lo, hi = max(1, pos - 5), min(n, pos + 5)
        var.append({"hgvs_c": hgvs, "protein": pv, "clinvar": vcv, "position": pos,
                    "plddt": float(plddt[pos - 1]),
                    "plddt_window_pm5_mean": float(plddt[lo - 1:hi].mean()),
                    "am_score": s, "am_class": c, "clingen_bin": am_bin(s),
                    "am_site_mean_19": float(np.mean(site)),
                    "am_site_n_likely_pathogenic": int(sum(x > 0.564 for x in site))})
    out["variants"] = var

    # AlphaMissense summary per domain (average over all 19 substitutions)
    am_dom = []
    for name, s, t in DOMAINS:
        vals = [v[0] for k, v in am.items() if s <= int(k[1:-1]) <= t]
        am_dom.append({"name": name, "mean_am": float(np.mean(vals)),
                       "frac_likely_pathogenic": float(np.mean([x > 0.564 for x in vals]))})
    out["am_by_domain"] = am_dom

    # ---- task 3: PAE between regions
    A, B = REGION_A, REGION_B
    Nt = ("N-terminal region", 1, 196)
    pae_tab = {
        "within_A": block(pae, A, A), "within_B": block(pae, B, B),
        "A_aligned_err_at_B": block(pae, A, B), "B_aligned_err_at_A": block(pae, B, A),
        "within_ZF": block(pae, ("ZF", 199, 222), ("ZF", 199, 222)),
        "within_LZ": block(pae, ("LZ", 223, 263), ("LZ", 223, 263)),
        "ZF_vs_LZ_sym": (block(pae, ("ZF", 199, 222), ("LZ", 223, 263)) +
                         block(pae, ("LZ", 223, 263), ("ZF", 199, 222))) / 2,
        "within_Nterm": block(pae, Nt, Nt),
        "Nterm_vs_FKH_sym": (block(pae, Nt, B) + block(pae, B, Nt)) / 2,
        "pae_ceiling": pae_max, "pae_matrix_max": float(pae.max()),
        "pae_matrix_min": float(pae.min()),
    }
    pae_tab["between_sym"] = (pae_tab["A_aligned_err_at_B"] + pae_tab["B_aligned_err_at_A"]) / 2
    ab = np.concatenate([pae[A[1]-1:A[2], B[1]-1:B[2]].ravel(),
                         pae[B[1]-1:B[2], A[1]-1:A[2]].ravel()])
    pae_tab["between_frac_below_10A"] = float(np.mean(ab < 10))
    pae_tab["between_frac_above_25A"] = float(np.mean(ab > 25))
    pae_tab["between_min"] = float(ab.min())
    pae_tab["between_median"] = float(np.median(ab))
    # forkhead core only (pLDDT > 70), to separate the ordered core from its frayed ends
    core = [i for i in range(B[1], B[2] + 1) if plddt[i - 1] > 70]
    ci = np.array(core) - 1
    pae_tab["within_FKH_core_plddt70"] = float(pae[np.ix_(ci, ci)].mean())
    pae_tab["FKH_core_n"] = len(core)
    out["task3_pae"] = pae_tab

    with open(os.path.join(HERE, "results_FOXP3.json"), "w") as fh:
        json.dump(out, fh, indent=2)

    # ---- figures
    colors = {"C2H2 zinc finger (IPR013087)": "#4C72B0", "Leucine zipper (PS52079)": "#55A868",
              "Forkhead domain (IPR001766)": "#C44E52"}
    fig, ax = plt.subplots(figsize=(11, 3.8))
    for lo, hi, c in [(90, 100, "#0053D6"), (70, 90, "#65CBF3"), (50, 70, "#FFDB13"), (0, 50, "#FF7D45")]:
        ax.axhspan(lo, hi, color=c, alpha=0.12, lw=0)
    for name, s, t in DOMAINS:
        if name in colors:
            ax.axvspan(s, t, color=colors[name], alpha=0.18, lw=0)
            short = {"C2H2": "ZF", "Leuc": "LZ", "Fork": "Forkhead"}[name[:4]]
            ax.text((s + t) / 2, 102, short, ha="center", va="bottom",
                    fontsize=8, color=colors[name])
    ax.plot(res, plddt, color="black", lw=1)
    for v in var:
        ax.axvline(v["position"], color="purple", ls="--", lw=0.8)
        ax.annotate(f"{v['protein']}\n{v['plddt']:.1f}", (v["position"], v["plddt"]),
                    xytext=(v["position"] - 40 if v["protein"] == "M370I" else v["position"] + 6, 30),
                    fontsize=8, color="purple", arrowprops=dict(arrowstyle="-", color="purple", lw=0.6))
    ax.axhline(plddt.mean(), color="grey", ls=":", lw=1)
    ax.text(5, 8, f"dotted: mean {plddt.mean():.1f}   dash-dot: median {np.median(plddt):.1f}",
            fontsize=8, color="dimgrey")
    ax.axhline(np.median(plddt), color="grey", ls="-.", lw=1)
    ax.set_xlim(1, n); ax.set_ylim(0, 110)
    ax.set_xlabel("residue (UniProt Q9BZS1 numbering)"); ax.set_ylabel("pLDDT")
    ax.set_title(f"{e['entryId']} v{ver}: per-residue pLDDT", fontsize=10)
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig1_plddt.png"), dpi=160); plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    im = ax.imshow(pae, cmap="Greens_r", vmin=0, vmax=pae_max, origin="upper",
                   extent=(0.5, n + 0.5, n + 0.5, 0.5))
    for (lab, s, t), c in [(A, "#4C72B0"), (B, "#C44E52")]:
        ax.add_patch(Rectangle((s - 0.5, s - 0.5), t - s + 1, t - s + 1, fill=False, ec=c, lw=1.5))
    ax.add_patch(Rectangle((B[1] - 0.5, A[1] - 0.5), B[2] - B[1] + 1, A[2] - A[1] + 1,
                           fill=False, ec="black", lw=1.2, ls="--"))
    ax.add_patch(Rectangle((A[1] - 0.5, B[1] - 0.5), A[2] - A[1] + 1, B[2] - B[1] + 1,
                           fill=False, ec="black", lw=1.2, ls="--"))
    box = dict(facecolor="white", edgecolor="none", pad=1)
    ax.text(A[1], A[1] - 8, "ZF+LZ", color="#4C72B0", fontsize=8, bbox=box)
    ax.text(B[1], B[1] - 8, "FKH", color="#C44E52", fontsize=8, bbox=box)
    ax.set_xlabel("scored residue j"); ax.set_ylabel("aligned residue i")
    ax.set_title(f"PAE (Å), {e['entryId']} v{ver}", fontsize=10)
    fig.colorbar(im, ax=ax, label="expected position error (Å)")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "fig2_pae.png"), dpi=160); plt.close(fig)

    am_heatmap(var[0], am, plddt, seq, e["entryId"])

    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()

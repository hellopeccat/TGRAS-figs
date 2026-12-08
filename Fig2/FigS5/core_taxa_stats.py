#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

META_G_FILE = "metaG_genus_relative_abundance_updated.csv"
META_T_FILE = "metaT_genus_relative_abundance_updated.csv"
TGRAS_TAX_FILE = "TGRAS_taxonomy.txt"
OUTDIR = "fig_core_crat"
os.makedirs(OUTDIR, exist_ok=True)

ABUND_THRESH = 0.001                 # 0.1%
FREQ_THRESHOLDS = [0.20, 0.50, 0.80]  # loose / general / strict
TAX_COLS = ["phylum", "class", "order", "family", "genus"]

def build_phylum_domain():
    df = pd.read_csv(TGRAS_TAX_FILE, sep="\t", dtype=str)
    df.columns = [c.replace("\ufeff", "").strip() for c in df.columns]
    m = {}
    for _, row in df.iterrows():
        phy = str(row.get("Phylum", "")).strip()
        dom = str(row.get("Domain", "")).strip()
        if phy and phy.lower() not in ("unclassified", "na", "none", "nan", ""):
            if phy not in m:
                m[phy] = "" if dom.lower() in ("unclassified", "na", "none", "nan", "") else dom
    return m


def _clean(v):
    s = str(v).strip()
    if s == "" or s.lower() in ("unclassified", "na", "none", "nan"):
        return ""
    return s

def make_std_genus(genus, phylum, cls, order, fam, phylum_to_domain):
    g = str(genus).strip()
    if ";" in g:
        return g
    if g and not g.lower().startswith("unclassified"):
        return g
    phy = _clean(phylum)
    c = _clean(cls)
    o = _clean(order)
    f = _clean(fam)
    dom = phylum_to_domain.get(phy, "")
    return ";".join([
        f"d__{dom}" if dom else "d__",
        f"p__{phy}" if phy else "p__",
        f"c__{c}" if c else "c__",
        f"o__{o}" if o else "o__",
        f"f__{f}" if f else "f__",
        "g__",
    ])

def load_and_aggregate(path, phylum_to_domain):
    df = pd.read_csv(path, dtype=str)
    df.columns = [c.replace("\ufeff", "").strip() for c in df.columns]
    sample_cols = [c for c in df.columns if c not in TAX_COLS]
    for c in sample_cols:
        df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0.0) / 100.0

    std_genera = [
        make_std_genus(
            row.get("genus", ""),
            row.get("phylum", ""),
            row.get("class", ""),
            row.get("order", ""),
            row.get("family", ""),
            phylum_to_domain,
        )
        for _, row in df.iterrows()
    ]
    df["std_genus"] = std_genera

    abund = df.groupby("std_genus")[sample_cols].sum()
    return abund


def compute_stats(abund, thresh=ABUND_THRESH):
    mean_abund = abund.mean(axis=1)
    freq = (abund > thresh).mean(axis=1)
    return pd.DataFrame({
        "std_genus": abund.index,
        "mean_abundance": mean_abund.values,
        "freq_above_thresh": freq.values,
    })


def main():
    phylum_to_domain = build_phylum_domain()
    abund_G = load_and_aggregate(META_G_FILE, phylum_to_domain)
    abund_T = load_and_aggregate(META_T_FILE, phylum_to_domain)
    stats_G = compute_stats(abund_G, ABUND_THRESH)
    stats_T = compute_stats(abund_T, ABUND_THRESH)
    stats_G.to_csv(os.path.join(OUTDIR, "stats_metaG_genus.tsv"), sep="\t", index=False)
    stats_T.to_csv(os.path.join(OUTDIR, "stats_metaT_genus.tsv"), sep="\t", index=False)

    merged = stats_G.merge(stats_T, on="std_genus", how="outer",
                           suffixes=("_G", "_T")).fillna(0.0)

    fig, axes = plt.subplots(2, 3, figsize=(16, 10))
    fig.delaxes(axes[0, 2])

    ax = axes[0, 0]
    ax.scatter(stats_G["mean_abundance"], stats_G["freq_above_thresh"],
               s=4, alpha=0.35, edgecolors="none", color="#CD1111")
    ax.set_xscale("log")
    ax.set_xlim(1e-8, 1)
    ax.set_ylim(-0.02, 1.02)
    for y in FREQ_THRESHOLDS:
        ax.axhline(y, color="gray", ls="--", lw=0.7)
    ax.axvline(ABUND_THRESH, color="red", ls="--", lw=0.7)
    ax.set_xlabel("Mean relative abundance (metaG)")
    ax.set_ylabel("Frequency (abundance ≥ 0.1%)")
    ax.set_title("(a) metaG: frequency vs abundance")

    ax = axes[0, 1]
    ax.scatter(stats_T["mean_abundance"], stats_T["freq_above_thresh"],
               s=4, alpha=0.35, edgecolors="none", color="#2C6EA4")
    ax.set_xscale("log")
    ax.set_xlim(1e-8, 1)
    ax.set_ylim(-0.02, 1.02)
    for y in FREQ_THRESHOLDS:
        ax.axhline(y, color="gray", ls="--", lw=0.7)
    ax.axvline(ABUND_THRESH, color="red", ls="--", lw=0.7)
    ax.set_xlabel("Mean transcript level (metaT)")
    ax.set_ylabel("Frequency (transcript ≥ 0.1%)")
    ax.set_title("(b) metaT: frequency vs transcript level")

    for i, th in enumerate(FREQ_THRESHOLDS):
        ax = axes[1, i]

        core_G = set(stats_G.loc[stats_G["freq_above_thresh"] >= th, "std_genus"])
        core_T = set(stats_T.loc[stats_T["freq_above_thresh"] >= th, "std_genus"])
        inter = core_G & core_T
        union = core_G | core_T
        jac = len(inter) / len(union) if union else 0.0

        x = merged["mean_abundance_G"].values
        y = merged["mean_abundance_T"].values
        genera = merged["std_genus"].values

        only_G = core_G - core_T
        only_T = core_T - core_G

        mask_both = np.array([g in inter for g in genera])
        mask_only_G = np.array([g in only_G for g in genera])
        mask_only_T = np.array([g in only_T for g in genera])
        mask_neither = ~(mask_both | mask_only_G | mask_only_T)

        ax.scatter(x[mask_neither], y[mask_neither], s=3, alpha=0.15,
                   edgecolors="none", color="#bbbbbb", label="neither")
        ax.scatter(x[mask_only_G], y[mask_only_G], s=8, alpha=0.7,
                   edgecolors="none", color="#DC4636", label="only metaG core")
        ax.scatter(x[mask_only_T], y[mask_only_T], s=8, alpha=0.7,
                   edgecolors="none", color="#2764A7", label="only metaT core")
        ax.scatter(x[mask_both], y[mask_both], s=12, alpha=0.9,
                   edgecolors="none", color="#F7A953", label="both core")

        ax.set_xlim(0, 0.01)
        ax.set_ylim(0, 0.01)
        ax.axvline(ABUND_THRESH, color="red", ls="--", lw=0.7)
        ax.axhline(ABUND_THRESH, color="red", ls="--", lw=0.7)
        ax.legend(fontsize=7, loc="upper left", frameon=False)
        ax.set_xlabel("Mean relative abundance (metaG)")
        ax.set_ylabel("Mean transcript level (metaT)")

        label = {0.20: "loose", 0.50: "general", 0.80: "strict"}[th]
        ax.set_title(
            f"(cde) {label}: prevalence ≥ {int(th*100)}%\n"
            f"Jaccard = {jac:.3f}  |  "
            f"core_G={len(core_G)}, core_T={len(core_T)}, overlap={len(inter)}"
        )

        pd.DataFrame({
            "std_genus": sorted(union),
            "in_core_G": [g in core_G for g in sorted(union)],
            "in_core_T": [g in core_T for g in sorted(union)],
        }).to_csv(
            os.path.join(OUTDIR, f"core_sets_prevalence_{int(th*100)}.tsv"),
            sep="\t", index=False
        )

    axes[1, 0].set_title(
        f"(c) loose: prevalence ≥ 20%\n"
        f"Jaccard = {len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.20,'std_genus']) & set(stats_T.loc[stats_T['freq_above_thresh']>=0.20,'std_genus'])) / max(1, len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.20,'std_genus']) | set(stats_T.loc[stats_T['freq_above_thresh']>=0.20,'std_genus']))):.3f}"
    )
    axes[1, 1].set_title(
        f"(d) general: prevalence ≥ 50%\n"
        f"Jaccard = {len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.50,'std_genus']) & set(stats_T.loc[stats_T['freq_above_thresh']>=0.50,'std_genus'])) / max(1, len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.50,'std_genus']) | set(stats_T.loc[stats_T['freq_above_thresh']>=0.50,'std_genus']))):.3f}"
    )
    axes[1, 2].set_title(
        f"(e) strict: prevalence ≥ 80%\n"
        f"Jaccard = {len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.80,'std_genus']) & set(stats_T.loc[stats_T['freq_above_thresh']>=0.80,'std_genus'])) / max(1, len(set(stats_G.loc[stats_G['freq_above_thresh']>=0.80,'std_genus']) | set(stats_T.loc[stats_T['freq_above_thresh']>=0.80,'std_genus']))):.3f}"
    )

    all_genera = set(stats_G["std_genus"]) | set(stats_T["std_genus"])
    n_all = len(all_genera)

    summary_rows = []
    for th in FREQ_THRESHOLDS:
        core_G = set(stats_G.loc[stats_G["freq_above_thresh"] >= th, "std_genus"])
        core_T = set(stats_T.loc[stats_T["freq_above_thresh"] >= th, "std_genus"])

        only_G = core_G - core_T
        only_T = core_T - core_G
        both = core_G & core_T
        neither = all_genera - core_G - core_T

        label = {0.20: "loose", 0.50: "general", 0.80: "strict"}[th]

        def _pct(a, b):
            return 100.0 * a / b if b > 0 else 0.0

        summary_rows.append({
            "threshold": label,
            "prevalence": th,
            "n_all_genera": n_all,
            "n_core_G": len(core_G),
            "n_core_T": len(core_T),
            "n_only_G": len(only_G),
            "n_only_T": len(only_T),
            "n_both": len(both),
            "n_neither": len(neither),
            "pct_only_G": _pct(len(only_G), n_all),
            "pct_only_T": _pct(len(only_T), n_all),
            "pct_both": _pct(len(both), n_all),
            "pct_neither": _pct(len(neither), n_all),
            "pct_both_of_coreG": _pct(len(both), len(core_G)),
            "pct_both_of_coreT": _pct(len(both), len(core_T)),
        })

    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(
        os.path.join(OUTDIR, "core_set_overlap_summary.tsv"),
        sep="\t", index=False
    )
    print(summary_df.to_string(index=False))

    plt.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "FigS_core_crat.pdf"), bbox_inches="tight")

if __name__ == "__main__":
    main()

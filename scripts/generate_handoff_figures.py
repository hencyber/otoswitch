"""Generate publication-style summary figures for docs/HANDOFF_BRIEF.md from verified results."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
FIG_DIR = ROOT / "docs" / "figures"
CSV_CANDS = ROOT / "results" / "ap3" / "urval_vatlabb_20261130-194343.csv"
JSON_OPPNAR = ROOT / "results" / "konvertering_oppnar_20261203-172355.json"
JSON_TF = ROOT / "results" / "konvertering_tf_20261203-172329.json"


def style_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#334155")
    ax.spines["bottom"].set_color("#334155")
    ax.tick_params(colors="#1e293b", labelsize=9)


def make_fig1() -> Path:
    """Fig 1: Cross-lab oracle transfer + 30-candidate SOX dose-response shortlist."""
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.edgecolor": "#334155"})
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.0, 4.7), gridspec_kw={"width_ratios": [1.35, 1.0]}
    )
    fig.patch.set_facecolor("white")

    labels = [
        "GSE157398 ensemble\n(Lab 2, bulk ATAC)",
        "GSE150010 raw 231M reads\n(independent re-alignment)",
        "GSE150010 chr6/chr18\n(Lab 1, held-out test)",
        "GSE310785 chr13/chr9\n(Lab 3, 10x Multiome scATAC)",
        "P21_SC_CUTAC replicate ρ\n(GSE224563 data bottleneck)",
        "AlphaGenome 2 (AP1 Test 1)\n(NO-GO vs 0.30 gate)",
    ][::-1]
    vals = [0.4696, 0.4442, 0.4080, 0.3462, 0.2667, 0.2390][::-1]
    colors = ["#059669", "#059669", "#0284c7", "#0284c7", "#d97706", "#dc2626"][::-1]

    y = np.arange(len(labels))
    bars = ax1.barh(y, vals, height=0.56, color=colors, edgecolor="none", alpha=0.92)
    ax1.axvline(0.30, color="#475569", linestyle="--", linewidth=1.1, zorder=0)
    ax1.text(0.305, len(labels) - 0.38, "0.30 gate", fontsize=8.3, color="#475569", va="bottom")

    ax1.errorbar(
        0.3462,
        2,
        xerr=[[0.3462 - 0.3263], [0.3659 - 0.3462]],
        fmt="none",
        ecolor="#0f172a",
        elinewidth=1.4,
        capsize=3,
    )

    for idx, (bar, v) in enumerate(zip(bars, vals, strict=True)):
        x_txt = 0.376 if idx == 2 else v + 0.012
        ax1.text(
            x_txt,
            bar.get_y() + bar.get_height() / 2,
            f"+{v:.4f}",
            va="center",
            fontsize=8.8,
            fontweight="bold",
            color="#0f172a",
        )

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.5)
    ax1.set_xlim(0, 0.57)
    ax1.set_ylim(-0.6, len(labels) - 0.15)
    ax1.set_xlabel(
        "Spearman ρ (peak-anchored; off-peak drop −0.1057)",
        fontsize=9,
        fontweight="bold",
        color="#1e293b",
    )
    ax1.set_title(
        "A. Cross-Lab Transfer (planb 1 kb CNN) & Data Bottleneck",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
        pad=10,
        color="#0f172a",
    )
    style_ax(ax1)

    strata: dict[int, list[float]] = {1: [], 2: [], 3: []}
    with CSV_CANDS.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            strata[int(row["stratum"])].append(float(row["margin"]))

    rng = np.random.default_rng(42)
    x_pos = [1, 2, 3]
    pal = {1: "#38bdf8", 2: "#0284c7", 3: "#0369a1"}
    for s in x_pos:
        ys = np.array(strata[s])
        xs = s + rng.uniform(-0.13, 0.13, size=len(ys))
        ax2.scatter(
            xs, ys, s=44, color=pal[s], edgecolor="#0f172a", linewidth=0.6, zorder=3, alpha=0.9
        )
        med = float(np.median(ys))
        ax2.plot([s - 0.24, s + 0.24], [med, med], color="#0f172a", linewidth=2.2, zorder=4)
        ax2.text(
            s,
            float(np.max(ys)) + 0.0032,
            f"med +{med:.4f}",
            ha="center",
            va="bottom",
            fontsize=8.2,
            fontweight="bold",
            color="#0f172a",
        )

    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(["1 SOX\n(n = 8)", "2 SOX\n(n = 10)", "3 SOX\n(n = 12)"], fontsize=9)
    ax2.set_xlim(0.45, 3.55)
    ax2.set_ylim(0.028, 0.104)
    ax2.set_ylabel("Oracle margin (a3 − a3_need)", fontsize=9, fontweight="bold", color="#1e293b")
    ax2.set_title(
        "B. 30-Sequence SOX Dose-Response Panel",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
        pad=10,
        color="#0f172a",
    )
    ax2.text(
        1.52,
        0.0315,
        "Note: n_gfi1 = 0 (tests SOX grammar,\n"
        "not a final self-silencing construct);\n"
        "sub-threshold SOX2 sites act causally.",
        fontsize=7.6,
        color="#475569",
        bbox={"boxstyle": "round,pad=0.35", "facecolor": "#f8fafc", "edgecolor": "#cbd5e1"},
    )
    style_ax(ax2)

    fig.tight_layout(pad=1.6)
    out = FIG_DIR / "fig1_crosslab_and_bottleneck.png"
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out


def make_fig2() -> Path:
    """Fig 2: GSE310785 tDC_CompE chromatin opening vs class 2 + matched scRNA TF shifts."""
    oppnar = json.loads(JSON_OPPNAR.read_text(encoding="utf-8"))
    tf_data = json.loads(JSON_TF.read_text(encoding="utf-8"))

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.0, 4.8), gridspec_kw={"width_ratios": [1.0, 1.35]}
    )
    fig.patch.set_facecolor("white")

    max_mode = oppnar["lagen"]["max"]
    atoh_d = max_mode["korskoppling"]["tDC_TILL_HC"]["atoh1_union"]
    atoh_obs = atoh_d["mal_andel"] * 100.0
    atoh_ctl = atoh_d["ktr_andel"] * 100.0
    atoh_or = atoh_d["odds_ratio"]

    k2_d = max_mode["korskoppling"]["OPPNAR_ALLA"]["klass2"]
    k2_obs = k2_d["mal_andel"] * 100.0
    k2_ctl = k2_d["ktr_andel"] * 100.0
    k2_or = k2_d["odds_ratio"]

    fdr_unik = max_mode["permutation"]["tDC_UNIK"]["fdr_median"] * 100.0

    x = np.arange(2)
    w = 0.33
    b1 = ax1.bar(
        x - w / 2,
        [atoh_obs, k2_obs],
        width=w,
        color=["#059669", "#dc2626"],
        label="Opening in tDC_CompE",
    )
    b2 = ax1.bar(
        x + w / 2,
        [atoh_ctl, k2_ctl],
        width=w,
        color="#94a3b8",
        label="GC- & baseline-matched control",
    )

    for bars in (b1, b2):
        for bar in bars:
            h = bar.get_height()
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                h + 1.1,
                f"{h:.2f}%",
                ha="center",
                va="bottom",
                fontsize=8.5,
                fontweight="bold",
                color="#0f172a",
            )

    ax1.text(
        0,
        atoh_obs + 5.6,
        f"OR = {atoh_or:.2f}\np = 1.2e-126",
        ha="center",
        fontsize=8.3,
        fontweight="bold",
        color="#047857",
    )
    ax1.text(
        1,
        max(k2_obs, k2_ctl) + 5.6,
        f"OR = {k2_or:.2f} (n.s.)\nClass 2 closes (−0.5815)",
        ha="center",
        fontsize=8.1,
        color="#b91c1c",
    )

    ax1.set_xticks(x)
    ax1.set_xticklabels(
        [
            "ATOH1 CUT&RUN\n(in tDC_TILL_HC, n=1,171)",
            "Class 2 SC peaks\n(in OPPNAR_ALLA, n=4,705)",
        ],
        fontsize=8.7,
    )
    ax1.set_ylim(0, 62)
    ax1.set_ylabel("Overlap with peak set (%)", fontsize=9, fontweight="bold", color="#1e293b")
    ax1.set_title(
        "A. tDC_CompE Chromatin Opening (GSE310785)",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
        pad=10,
        color="#0f172a",
    )
    ax1.legend(frameon=False, fontsize=8.2, loc="upper right")
    ax1.text(
        0.46,
        0.52,
        f"Transient tDC_UNIK (log2 ≥ +1):\n"
        f"{fdr_unik:.1f}% permutation FDR\n"
        "(K1–K3 FAIL → Wave 2 halted)",
        transform=ax1.transAxes,
        fontsize=7.9,
        color="#7c2d12",
        bbox={"boxstyle": "round,pad=0.38", "facecolor": "#fff7ed", "edgecolor": "#fdba74"},
    )
    style_ax(ax1)

    selected_genes = [
        "Pou4f3",
        "Atoh1",
        "Gfi1",
        "Bach2",
        "Nfib",
        "Jun",
        "Junb",
        "Thra",
        "Sox9",
        "Rorb",
        "Nr4a1",
        "Atf3",
        "Rora",
    ]
    tf_map = {r["gen"]: r for r in tf_data["projekt_tf_gener"]}
    rows = [
        (g, float(tf_map[g]["tdc_vs_sc"]["log2fc"]), tf_map[g]["klass"])
        for g in selected_genes
        if g in tf_map
    ]
    rows.sort(key=lambda r: r[1])

    genes = [r[0] for r in rows]
    vals = [r[1] for r in rows]
    bar_colors = ["#059669" if v > 0 else "#dc2626" for v in vals]

    y2 = np.arange(len(genes))
    ax2.barh(y2, vals, height=0.64, color=bar_colors, alpha=0.9)
    ax2.axvline(0.0, color="#334155", linewidth=1.0)

    for idx, v in enumerate(vals):
        ha = "left" if v >= 0 else "right"
        off = 0.08 if v >= 0 else -0.08
        ax2.text(
            v + off,
            idx,
            f"{v:+.2f}",
            va="center",
            ha=ha,
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
        )

    ax2.set_yticks(y2)
    ax2.set_yticklabels(genes, fontsize=8.8, fontweight="bold")
    ax2.set_xlim(-3.0, 4.7)
    ax2.set_xlabel(
        "log2FC in converting tDC_CompE vs SC_CompE (GSE310785 scRNA)",
        fontsize=8.8,
        fontweight="bold",
        color="#1e293b",
    )
    ax2.set_title(
        "B. Matched scRNA-seq TFs (3,566 cells, T1–T4 PASS)",
        fontsize=10.5,
        fontweight="bold",
        loc="left",
        pad=10,
        color="#0f172a",
    )
    ax2.text(
        2.15,
        2.0,
        "↑ HC program &\nrepressors UP\n(Gfi1, Bach2)",
        fontsize=8.1,
        color="#047857",
        fontweight="bold",
    )
    ax2.text(
        -2.85,
        9.7,
        "↓ Mature AP-1/NR\nfactors DOWN",
        fontsize=8.1,
        color="#b91c1c",
        fontweight="bold",
    )
    style_ax(ax2)

    fig.tight_layout(pad=1.6)
    out = FIG_DIR / "fig2_tdc_conversion_dynamics.png"
    fig.savefig(out, dpi=300, facecolor="white")
    plt.close(fig)
    return out


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    p1 = make_fig1()
    p2 = make_fig2()
    print(f"Generated: {p1.relative_to(ROOT)}")
    print(f"Generated: {p2.relative_to(ROOT)}")


if __name__ == "__main__":
    main()

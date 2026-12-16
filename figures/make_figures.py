"""NEMO figures from the aggregate CSV / JSON files in ../data (no patient-level data).

    python3 figures/make_figures.py        # writes nemo_schema.svg/.png, nemo_performance.png, nemo_targets.png

1. nemo_schema:      transcript -> eleven numbers -> score -> check on in-house fibroblasts (house-style schema, from code)
2. nemo_performance: AUROC for RNA decay (all model classes against the comparators) and the eleven coefficients
3. nemo_targets:     what the model learns: observed RNA decayed share and protein share lost by stop distance from the start
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))
from schema_kit import C, FAINT, MUTED, Svg, ramp, render_png, tint  # noqa: E402

D = HERE.parent / "data"
SUM = json.loads((D / "nemo_export_summary.json").read_text())
PRIM = pd.read_csv(D / "nemo_primary_auroc.csv"); EXTRA = pd.read_csv(D / "nemo_extra_auroc.csv")
TCGA = pd.read_csv(D / "design1_tcga_bins.csv"); CPTAC = pd.read_csv(D / "design1_cptac_bins.csv")
UNITS = pd.read_csv(D / "nemo_units_summary.csv").set_index("source")
BINS = ["0-50", "50-100", "100-150", "150-200", "200-300", ">300"]
NEMO_COL = "#0f766e"  # the shipped model (fitted on public data, checked on in-house data)

PLAIN = {  # feature -> (plain name, kind)
    "last_exon": ("stop in the last exon", "flag"), "within_50": ("stop ≤ 50 nt before the last junction", "flag"),
    "single_exon": ("single-exon gene", "flag"), "start_prox": ("stop < 150 nt from the start codon", "flag"),
    "d_last": ("signed log distance to the last junction", "num"), "log_exon_len": ("log length of the stop's exon", "num"),
    "log_stop": ("log stop position (nt)", "num"), "frac_cds": ("stop as a fraction of the CDS", "num"),
    "log2tpm": ("log2 expression, GTEx fibroblasts", "num"), "n_junc_down": ("junctions downstream (cap 30)", "num"),
    "loeuf": ("LOEUF (gnomAD constraint)", "num")}


def row(df, zone, name):
    r = df[(df.zone == zone) & (df.predictor == name)].iloc[0]; return float(r.auroc), float(r.lo), float(r.hi)


def arrow(s, x1, y1, x2, y2, c, sw=1.6):
    s.line(x1, y1, x2 - 7, y2, c=c, sw=sw)
    s.path(f"M {x2} {y2} L {x2 - 8} {y2 - 4} L {x2 - 8} {y2 + 4} Z", c=c, sw=0.5, fill=c)


# ---------------------------------------------------------------------------------------------------------------- schema
def schema():
    s = Svg(1280, 640)
    s.title("NEMO: eleven numbers per premature stop predict how much of its RNA is decayed",
            "The shipped model is fitted on public data only (TCGA, CPTAC); in-house fibroblasts only check it. Output column: NMDNemo.")
    # 1 transcript
    s.t(40, 108, "1   transcript of the stop", 11.5, 600, fill=C.DNA)
    x0, y = 40, 160
    ex = [(0, 70), (84, 55), (153, 95), (262, 45), (321, 85)]
    for i, (a, w) in enumerate(ex):
        s.r(x0 + a, y, w, 24, tint(C.DNA, 0.45 if i == len(ex) - 1 else 0.22), C.DNA, 1, rx=3)
    for a, w in ex[:-1]:
        s.circle(x0 + a + w + 7, y + 12, 3.5, C.MODEL)
    s.line(x0 + 20, y - 6, x0 + 20, y + 30, c=C.OK, sw=1.8); s.t(x0 + 20, y - 12, "start", 9.5, fill=C.OK, anchor="middle")
    s.path(f"M {x0 + 20} {y + 40} L {x0 + 20} {y + 46} L {x0 + 60} {y + 46} L {x0 + 60} {y + 40}", c=C.OK, sw=1.2)
    s.t(x0 + 40, y + 60, "< 150 nt", 9.5, fill=C.OK, anchor="middle")
    s.line(x0 + 190, y - 8, x0 + 190, y + 32, c=C.PROTEIN, sw=2.4); s.t(x0 + 190, y - 14, "premature stop", 9.5, 600, fill=C.PROTEIN, anchor="middle")
    jx = x0 + 262 + 45 + 7
    s.path(f"M {jx - 40} {y + 40} L {jx - 40} {y + 46} L {jx} {y + 46} L {jx} {y + 40}", c=C.MODEL, sw=1.2)
    s.t(jx - 20, y + 60, "≤ 50 nt", 9.5, fill=C.MODEL, anchor="middle")
    s.circle(jx, y + 12, 6.5, "none", C.MODEL, 1.4); s.t(jx + 30, y - 12, "last junction", 9.5, fill=C.MODEL, anchor="middle"); s.t(x0 + 321 + 42, y + 42, "last exon", 9.5, fill=C.DNA, anchor="middle")
    # 2 eleven numbers
    s.t(40, 262, "2   eleven numbers per stop", 11.5, 600, fill=C.DNA)
    s.t(40, 284, "from the transcript (9)", 9.5, fill=MUTED)
    tx = ["stop position", "fraction of CDS", "last exon", "≤ 50 nt rule", "single exon", "< 150 nt from start", "last-junction distance", "stop-exon length", "junctions downstream"]
    for i, lab in enumerate(tx):
        cx, cy = 40 + (i % 3) * 138, 292 + (i // 3) * 30
        s.r(cx, cy, 130, 22, tint(C.DNA, 0.14), C.DNA, 1, rx=11); s.t(cx + 65, cy + 15, lab, 9.5, anchor="middle")
    s.t(40, 398, "from public gene tables (2)", 9.5, fill=MUTED)
    for i, lab in enumerate(["LOEUF (gnomAD)", "fibroblast expression (GTEx)"]):
        cx = 40 + i * 138
        w = 130 if i == 0 else 190
        s.r(cx, 406, w, 22, tint(C.WARN, 0.14), C.WARN, 1, rx=11); s.t(cx + w / 2, 421, lab, 9.5, anchor="middle")
    # 3 data
    s.t(40, 466, "3   fit on public data, check on in-house data", 11.5, 600, fill=C.DNA)
    nt, nc = int(UNITS.loc["tcga_rna", "units"]), int(UNITS.loc["cptac_rna", "units"])
    s.t(40, 488, "public data: fits the weights", 9.5, fill=MUTED)
    s.r(40, 494, 190, 24, tint(C.RNA, 0.14), C.RNA, 2, rx=12); s.t(135, 510, f"TCGA   {nt:,} RNA units", 10, anchor="middle")
    s.r(240, 494, 190, 24, tint(C.RNA, 0.14), C.RNA, 2, rx=12); s.t(335, 510, f"CPTAC   {nc:,} RNA units", 10, anchor="middle")
    s.t(40, 540, "in-house data: checks only, not in the weights", 9.5, fill=MUTED)
    s.r(40, 546, 390, 24, tint(C.SHARED, 0.14), C.SHARED, 2, rx=12)
    s.t(235, 562, f"in-house fibroblasts   {SUM['germline_validation_units']} stop-gains, gene-grouped folds", 10, anchor="middle")
    arrow(s, 452, 330, 500, 330, C.MODEL)
    # model panel
    s.panel(500, 100, 340, 470, "score = intercept + Σ (weight × value)", C.MODEL)
    s.t(520, 146, f"intercept {SUM['intercept']:.2f}   (the score before any term is added)", 9.5, fill=MUTED)
    s.t(520, 176, "four flags, as fitted (0 / 1 each)", 10.5, 600, fill=C.MODEL)
    zx, sc = 770, 220
    s.line(zx, 188, zx, 316, c=FAINT, sw=1)
    flags = [("last_exon", "stop in the last exon"), ("within_50", "≤ 50 nt to last junction"), ("single_exon", "single-exon gene"), ("start_prox", "stop < 150 nt from start")]
    for i, (k, lab) in enumerate(flags):
        yy = 204 + i * 28; v = SUM["coef"][k]
        s.t(520, yy + 13, lab, 10); s.r(zx + v * sc, yy, -v * sc, 18, C.MODEL, rx=2)
        s.t(zx + 6, yy + 13, f"{v:+.2f}".replace("-", "−"), 10, 600, fill=C.MODEL)
    s.t(520, 336, "+ 7 continuous terms, each |w| < 0.03 per unit", 10, fill=MUTED)
    s.t(520, 352, "(distances, lengths, counts, LOEUF, expression)", 9.5, fill=FAINT)
    s.t(520, 392, "score is about the RNA decayed share", 10.5, 600, fill=C.MODEL)
    for i in range(10):
        s.r(520 + i * 28, 402, 26, 18, ramp(i / 9), "#c9d1d9", 0.6, rx=2)
    s.t(520, 438, "escapes decay", 9.5, fill=MUTED); s.t(800, 438, "fully decayed", 9.5, fill=MUTED, anchor="end")
    s.t(520, 480, "11 weights and an intercept in one JSON file", 10.5, 600)
    s.t(520, 498, "scored on a CPU with numpy only", 9.5, fill=MUTED)
    s.t(520, 530, "no cohort data in the weights; the optional", 9.5, fill=MUTED); s.t(520, 544, "5-cell probability map stays internal", 9.5, fill=MUTED)
    arrow(s, 842, 330, 880, 330, C.MODEL)
    # check
    s.panel(880, 100, 370, 470, "check on in-house fibroblasts", C.PHENO)
    s.t(900, 146, "AUROC for RNA decay, 95 % gene-bootstrap CI", 9.5, fill=MUTED)
    names = [("NEMO (shipped)", (SUM["auroc_open_only_on_germline_mae"], SUM["auroc_lo"], SUM["auroc_hi"]), NEMO_COL),
             ("NMDetective-A (published)", row(PRIM, "all", "NMDetective-A"), "#7b8794"), ("transparent rule", row(PRIM, "all", "owner rule"), "#7b8794"),
             ("Guideliner v2 class", row(PRIM, "all", "Guideliner v2 class"), "#7b8794"), ("VEP NMD call", row(PRIM, "all", "VEP NMD call"), "#7b8794")]
    ax0, aw, lo, hi = 1060, 170, 0.70, 0.88
    X = lambda v: ax0 + (v - lo) / (hi - lo) * aw  # noqa: E731
    for g in (0.7, 0.8):
        s.line(X(g), 166, X(g), 168 + 5 * 36, c="#e3e8ee", sw=1); s.t(X(g), 180 + 5 * 36, f"{g:.1f}", 9.5, fill=MUTED, anchor="middle")
    for i, (lab, (a, l, h), col) in enumerate(names):
        yy = 190 + i * 36
        s.t(900, yy + 4, lab, 10, 600 if i == 0 else 400, fill=NEMO_COL if i == 0 else "#111")
        s.line(X(l), yy, X(h), yy, c=col, sw=2.2); s.circle(X(a), yy, 4.5, col)
        s.t(X(h) + 6, yy + 4, f"{a:.3f}", 9.5, fill=col)
    s.t(900, 392, f"{SUM['germline_validation_units']} stop-gains, {SUM['germline_decay_events']} with decay (MAE share < 0.3)", 9.5, fill=MUTED)
    s.t(900, 424, "equal to NMDetective-A; the rule-based calls score lower", 10.5, 600, fill=C.PHENO)
    s.t(900, 470, "not yet shown: better within 150 nt of the start.", 10, fill=C.WARN, weight=600)
    s.t(900, 486, "That zone holds 21 decay events, too few for the test.", 10, fill=C.WARN)
    s.t(40, 604, "Numbers: abprot_nemo_2026-12-16 (prereg A-2026-12-14-53); the CI of a re-run differs in the third digit (bootstrap and folds are not seeded).", 9.5, fill=MUTED)
    s.t(40, 620, "Dmitrii Smirnov", 9.5, fill=FAINT)
    s.write(HERE / "nemo_schema.svg"); render_png(HERE / "nemo_schema.svg", HERE / "nemo_schema.png")


# ------------------------------------------------------------------------------------------------------------- performance
def performance():
    refs = [(n, row(PRIM, "all", n), "#9aa5b1") for n in ["NMDetective-A", "NMDetective-B", "VEP NMD call", "Guideliner v2 class", "owner rule"]]
    refs = [("transparent rule" if n == "owner rule" else n, v, c) for n, v, c in refs]
    mods = [("linear, 5 features", row(EXTRA, "all", "sparse linear, 5 features")), ("linear, 9 transcript features", row(EXTRA, "all", "sparse linear, 9 features")),
            ("linear, 9 + 2 gene features", row(EXTRA, "all", "sparse linear, 9 features + gene (loeuf, expression)")),
            ("additive splines", row(PRIM, "all", "additive (ships)")), ("monotone GBM, depth 3", row(PRIM, "all", "monotone GBM d3")),
            ("neural network 2x64", row(EXTRA, "all", "neural network 2x64"))]
    rows = refs + [(n, v, "#3949ab") for n, v in mods] + [("NEMO shipped: 11-number linear model,\nfitted on public data only", (SUM["auroc_open_only_on_germline_mae"], SUM["auroc_lo"], SUM["auroc_hi"]), NEMO_COL)]
    fig, ax = plt.subplots(1, 2, figsize=(14.5, 5.6), dpi=130, gridspec_kw={"width_ratios": [1.15, 1]})
    for i, (n, (a, lo, hi), col) in enumerate(rows):
        y = len(rows) - 1 - i
        ax[0].plot([lo, hi], [y, y], color=col, lw=2.2); ax[0].plot(a, y, "o", color=col, ms=7); ax[0].text(hi + 0.006, y, f"{a:.3f}", va="center", fontsize=8.5, color=col)
    ax[0].axvline(0.5, color="#bbb", lw=0.8); ax[0].axvline(rows[0][1][0], color="#9aa5b1", lw=0.8, ls=":")
    ax[0].axhline(len(rows) - 5.5, color="#e3e8ee", lw=1); ax[0].axhline(0.5, color="#e3e8ee", lw=1)
    for yy, txt, col in ((len(rows) - 0.55, "existing predictors (published or rule-based)", "#7b8794"), (len(rows) - 5.55, "NEMO model classes: fitted on public + in-house data, comparison only", "#3949ab"), (0.45, "NEMO shipped: public data only", NEMO_COL)):
        ax[0].text(0.452, yy, txt, fontsize=8, color=col, va="top", style="italic")
    ax[0].set_yticks(range(len(rows))); ax[0].set_yticklabels([r[0] for r in rows][::-1], fontsize=9); ax[0].set_xlim(0.45, 0.93); ax[0].set_ylim(-0.7, len(rows) - 0.3)
    ax[0].set_xlabel("AUROC for RNA decay (mutant-allele RNA share < 0.3)\npoint = AUROC, bar = 95 % gene-bootstrap CI, dotted line = NMDetective-A", fontsize=8.5)
    ax[0].set_title("A   AUROC on in-house stop-gains: grey = existing, indigo = NEMO classes, teal = NEMO shipped", loc="left", fontsize=10, weight="bold")
    keys = sorted(SUM["coef"], key=lambda k: abs(SUM["coef"][k])); v = [SUM["coef"][k] for k in keys]
    cols = ["#3949ab" if PLAIN[k][1] == "flag" else "#aab3e3" for k in keys]
    ax[1].barh(range(len(keys)), v, color=cols); ax[1].axvline(0, color="#555", lw=0.8)
    ax[1].set_yticks(range(len(keys))); ax[1].set_yticklabels([PLAIN[k][0] for k in keys], fontsize=9)
    for i, x in enumerate(v):
        ax[1].text(x + (0.008 if x >= 0 else -0.008), i, f"{x:+.3f}".replace("-", "−"), va="center", ha="left" if x >= 0 else "right", fontsize=8.5)
    ax[1].set_xlim(-0.52, 0.12)
    ax[1].set_xlabel(f"coefficient w in the score (intercept {SUM['intercept']:.2f})\ndark = 0/1 flag, light = per unit of a number (sizes not comparable)", fontsize=8.5)
    ax[1].set_title("B   the eleven numbers that ship", loc="left", fontsize=10.5, weight="bold")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(HERE / "nemo_performance.png", facecolor="white", bbox_inches="tight"); plt.close(fig)


# ---------------------------------------------------------------------------------------------------------------- targets
def targets():
    t = TCGA[(TCGA.variant == "stop_gained") & (TCGA.subset == "NMD-competent only")].set_index("dist_bin").reindex(BINS)
    c = CPTAC[(CPTAC.stratum == "stop-gained NMD-competent, start distance")].set_index("level").reindex(BINS)
    fig, ax = plt.subplots(figsize=(8.6, 5.2), dpi=130); x = np.arange(len(BINS))
    for off, d, a, lo, hi, col, lab in ((-0.09, t, "decayed_share", "decayed_share_lo", "decayed_share_hi", "#2f6fb0", "RNA decayed share (TCGA)"),
                                        (0.09, c, "lost_prot", "lost_prot_lo", "lost_prot_hi", "#d4572a", "protein share lost (CPTAC)")):
        ax.errorbar(x + off, d[a], yerr=[d[a] - d[lo], d[hi] - d[a]], fmt="o-", color=col, lw=1.8, ms=6, capsize=3, label=lab)
    ax.axvspan(-0.5, 2.5, color="#f3f5f8", zorder=0); ax.text(1, 1.03, "start-proximal zone", ha="center", fontsize=9, color="#5f6b7a")
    ax.set_xticks(x); ax.set_xticklabels(BINS); ax.set_ylim(-0.1, 1.1); ax.set_xlim(-0.5, 5.5); ax.axhline(0, color="#bbb", lw=0.8)
    ax.set_xlabel("stop distance from the start codon (nt)", labelpad=44); ax.set_ylabel("share lost per mutant allele (point, 95 % CI)")
    for j, (lab, d, col, k) in enumerate((("RNA left, TCGA", t, "#2f6fb0", "rna_pct_left"), ("protein left, CPTAC", c, "#d4572a", "prot_pct_left"))):
        ax.text(-0.5, -0.115 - 0.065 * j, lab, transform=ax.get_xaxis_transform(), ha="right", fontsize=8, color=col)
        for xi, val in zip(x, d[k]):
            ax.text(xi, -0.115 - 0.065 * j, f"{val:.0f} %", transform=ax.get_xaxis_transform(), ha="center", fontsize=8.5, color=col)
    ax.legend(frameon=False, fontsize=9, loc="lower right"); ax.spines[["top", "right"]].set_visible(False)
    ax.set_title("What NEMO learns: RNA escapes decay near the start, yet the protein is lost at 50-150 nt", loc="left", fontsize=10.5, weight="bold")
    fig.tight_layout(); fig.savefig(HERE / "nemo_targets.png", facecolor="white", bbox_inches="tight"); plt.close(fig)


if __name__ == "__main__":
    schema(); performance(); targets(); print("ok")

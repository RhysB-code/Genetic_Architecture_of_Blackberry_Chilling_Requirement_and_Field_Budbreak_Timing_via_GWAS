"""Supplemental figure: CaptureSeq vs FlexSeq dosage agreement for the 28 genotypes on both platforms.
A  5 x 5 table of discrete dosage calls (posterior means rounded to 0-4), all 28 genotypes x 13,641 shared SNPs
B  histogram of the mean absolute dosage difference per shared SNP (mean over the 28 genotypes)
C  % of shared SNPs agreeing (|difference| < 0.5) for each genotype
Input : Platform_dosage_differences.xlsx (03_compare_platforms.R output, re-ordered copy)
        genotypes_with_codes_for_GWAS_pubs_plusFlexs.xlsx (blinding codes, column 'Names to use in manuscripts')
Output: FigS_dosage_agreement_blinded.png/.pdf (manuscript) and FigS_dosage_agreement_original_names.png/.pdf
Usage : python3 make_figS_dosage_agreement.py <Platform_dosage_differences.xlsx> <codes.xlsx> <out_dir>
"""
import re, sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap

wb, codes_xlsx, out = sys.argv[1], sys.argv[2], sys.argv[3]
per_snp = pd.read_excel(wb, "Per_SNP")
per_gen = pd.read_excel(wb, "Per_genotype")
tab = pd.read_excel(wb, "Discrete_5x5", index_col=0).to_numpy()

# blinding: match on the CaptureSeq sample name, then FlexSeq name, then the shared name
norm = lambda s: re.sub(r"[\s_\-]", "", str(s)).lower()
codes = pd.read_excel(codes_xlsx)
lut = {}
for _, r in codes.iterrows():
    for col in ("80k snp file", "Carmen thesis names", "Names_GDR"):
        if pd.notna(r[col]): lut.setdefault(norm(r[col]), r["Names to use in manuscripts"])
def blind(row):
    for k in (row.captureseq_name, row.flexseq_name, row.genotype):
        if norm(k) in lut: return lut[norm(k)]
    raise SystemExit(f"No blinding code for {row.genotype}")
per_gen["blinded"] = per_gen.apply(blind, axis=1)
per_gen["original"] = per_gen.genotype.str.replace("_", "-").replace(
    {"Loch-Ness": "Loch Ness", "Black-Magic": "Black Magic", "Baby-Cakes": "Baby Cakes",
     "PrimeArkFreedom": "Prime-Ark Freedom", "PrimeArk45": "Prime-Ark 45"})
per_gen[["genotype", "captureseq_name", "flexseq_name", "blinded"]].to_csv(f"{out}/blinding_key_28_paired_genotypes.csv", index=False)

INK, MUTED, LINE = "#1F2933", "#616E7C", "#D9DEE4"
HUE = "#2F5D8C"                                   # one hue for every mark
cmap = LinearSegmentedColormap.from_list("seq", ["#EEF3F8", "#9DB8D3", HUE, "#16304D"])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.linewidth": 0.6})

def draw(label_col, stem):
    fig = plt.figure(figsize=(7.5, 6.6), dpi=300)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.05, 1], height_ratios=[1, 1], wspace=0.55, hspace=0.42,
                          left=0.08, right=0.97, top=0.95, bottom=0.08)
    # A
    ax = fig.add_subplot(gs[0, 0])
    im = ax.imshow(tab, cmap=cmap, norm=LogNorm(vmin=1, vmax=tab.max()))
    for i in range(5):
        for j in range(5):
            v = tab[i, j]; dark = np.log10(max(v, 1)) > 3.2
            ax.text(j, i, f"{v:,}", ha="center", va="center", fontsize=6.3,
                    color="white" if dark else INK, fontweight="bold" if i == j else "normal")
    ax.set_xticks(range(5)); ax.set_yticks(range(5))
    ax.set_xlabel("FlexSeq dosage call"); ax.set_ylabel("CaptureSeq dosage call")
    ax.tick_params(length=0)
    for s in ax.spines.values(): s.set_visible(False)
    total = tab.sum(); exact = np.trace(tab); within1 = sum(tab[i, j] for i in range(5) for j in range(5) if abs(i - j) <= 1)
    ax.set_title(f"{100*exact/total:.1f}% exact, {100*within1/total:.1f}% within one dosage\n(n = {total:,} calls)",
                 fontsize=7, color=MUTED, pad=4)
    # B
    bx = fig.add_subplot(gs[1, 0])
    d = per_snp["mean_abs_diff"].dropna()
    cap = 1.5; n_over = int((d > cap).sum())
    bx.hist(d.clip(upper=cap), bins=np.arange(0, cap + 0.025, 0.025), color=HUE, edgecolor="white", linewidth=0.4)
    bx.set_xlim(0, cap + 0.03)
    bx.axvline(0.5, color=INK, lw=0.8, ls="--")
    bx.text(0.54, bx.get_ylim()[1] * 0.9, f"{100*(d < 0.5).mean():.1f}% of SNPs < 0.5\n"
            f"{100*(d < 0.1).mean():.1f}% < 0.1;  {int((d >= 1).sum())} SNPs ≥ 1", fontsize=6.8, color=INK, va="top")
    if n_over: bx.text(cap, bx.get_ylim()[1] * 0.12, f"{n_over} SNPs > {cap}\nshown in last bin", fontsize=6, color=MUTED, ha="right")
    bx.set_xlabel("Mean absolute dosage difference per SNP"); bx.set_ylabel("Shared SNPs")
    bx.spines[["top", "right"]].set_visible(False)
    bx.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{int(v):,}"))
    # C
    cx = fig.add_subplot(gs[:, 1])
    pg = per_gen.sort_values("pct_lt0.5")
    y = np.arange(len(pg))
    cx.barh(y, pg["pct_lt0.5"], color=HUE, height=0.7)
    cx.set_yticks(y); cx.set_yticklabels(pg[label_col], fontsize=6.8)
    cx.set_xlim(70, 100); cx.set_ylim(-0.6, len(pg) - 0.4); cx.set_xlabel("Shared SNPs in agreement (%), |difference| < 0.5")
    for yi, v in zip(y, pg["pct_lt0.5"]): cx.text(v + 0.3, yi, f"{v:.1f}", va="center", fontsize=6, color=MUTED)
    cx.tick_params(axis="y", length=0); cx.spines[["top", "right"]].set_visible(False)
    cx.xaxis.grid(True, color=LINE, lw=0.5); cx.set_axisbelow(True)
    for a, l in ((ax, "A"), (bx, "B"), (cx, "C")):
        a.text(-0.16 if a is not cx else -0.42, 1.04 if a is not cx else 1.01, l, transform=a.transAxes, fontsize=11, fontweight="bold", color=INK)
    for ext in ("png", "pdf"): fig.savefig(f"{out}/{stem}.{ext}")
    plt.close(fig)

draw("blinded", "FigS_dosage_agreement_blinded")
draw("original", "FigS_dosage_agreement_original_names")
print(per_gen[["genotype", "blinded", "pct_lt0.5", "pct_discrete_exact", "mean_abs_diff"]].to_string(index=False))

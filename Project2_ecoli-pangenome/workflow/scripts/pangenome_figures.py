import os, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from Bio import Phylo

import argparse
ap = argparse.ArgumentParser(description="Pangenome composition, accumulation curves and tree figure")
ap.add_argument("--rtab", default="results/panaroo/gene_presence_absence.Rtab")
ap.add_argument("--tree", default="results/tree/core_tree.treefile")
ap.add_argument("--mlst", default="results/typing/mlst.tsv")
ap.add_argument("--outdir", default="figures")
args = ap.parse_args()
OUT = args.outdir
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})

def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(f"{OUT}/{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------- data ----------
M = pd.read_csv(args.rtab, sep="\t", index_col=0).astype(int)
n = M.shape[1]
cnt = M.sum(1)

# ---------- 1. composition + accumulation ----------
core = cnt >= 0.99 * n
soft = (cnt >= 0.95 * n) & ~core
shell = (cnt >= 0.15 * n) & (cnt < 0.95 * n)
cloud = cnt < 0.15 * n
cats = {"Core\n(99-100%)": core.sum(), "Soft core\n(95-99%)": soft.sum(),
        "Shell\n(15-95%)": shell.sum(), "Cloud\n(<15%)": cloud.sum()}
print(cats, "total genes:", len(M))

rng = np.random.default_rng(1)
A = M.values.astype(bool)
R = 200
pan, cor = np.zeros((R, n)), np.zeros((R, n))
for r in range(R):
    cum = np.cumsum(A[:, rng.permutation(n)], axis=1)
    pan[r] = (cum > 0).sum(0)
    cor[r] = (cum == np.arange(1, n + 1)).sum(0)

ns = np.arange(2, n + 1)
new = np.diff(pan.mean(0))                       # new genes added by the n-th genome
slope, _ = np.polyfit(np.log(ns), np.log(new), 1)
alpha = -slope                                   # alpha < 1 -> open pangenome
print(f"Heaps' alpha = {alpha:.3f} ->", "open" if alpha < 1 else "closed")

fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4), gridspec_kw={"width_ratios": [1, 1.3]})
cols = ["#1b4965", "#5fa8d3", "#bee9e8", "#f4a261"]
bars = a1.bar(list(cats), list(cats.values()), color=cols, edgecolor="k", lw=.6)
for b, v in zip(bars, cats.values()):
    a1.text(b.get_x() + b.get_width() / 2, v, f"{v:,}\n({100*v/len(M):.1f}%)", ha="center", va="bottom", fontsize=8)
a1.set_ylim(0, max(cats.values()) * 1.2)
a1.set_ylabel("Number of gene clusters")
a1.set_title("Pangenome composition", loc="center")

x = np.arange(1, n + 1)
for d, c, lab in ((pan, "#f4a261", "Pangenome"), (cor, "#1b4965", "Core genome")):
    a2.fill_between(x, d.min(0), d.max(0), color=c, alpha=.25, lw=0)
    a2.plot(x, d.mean(0), color=c, lw=2, label=lab)
a2.set_xlabel("Number of genomes"); a2.set_ylabel("Number of gene clusters")
a2.set_title("Accumulation curves (200 permutations)", loc="center")
a2.legend(frameon=False, loc="center right")
a2.text(.03, .95, f"Heaps' $\\alpha$ = {alpha:.2f} ({'open' if alpha < 1 else 'closed'})",
        transform=a2.transAxes, ha="left", va="top", fontsize=9)
fig.suptitle(f"E. coli pangenome ({n} genomes)", y=1.02)
fig.tight_layout()
save(fig, "pangenome_composition_accumulation")

# ---------- 2. tree + accessory heatmap (+ MLST strip if available) ----------
tree = Phylo.read(args.tree, "newick")
tree.root_at_midpoint(); tree.ladderize()
leaves = tree.get_terminals()
names = [l.name for l in leaves]
miss = [t for t in names if t not in M.columns]
if miss:
    print("WARNING: tips not found in Rtab columns:", miss[:5])
names_ok = [t for t in names if t in M.columns]

y = {l: i for i, l in enumerate(leaves)}
for c in tree.get_nonterminals(order="postorder"):
    y[c] = np.mean([y[k] for k in c.clades])
depth = tree.depths()

acc = M[cnt < 0.99 * n]
acc = acc.loc[acc.sum(1).sort_values(ascending=False).index]
X = acc[names_ok].T.values

# MLST strip
st_col = None
mlf = args.mlst
if os.path.exists(mlf):
    ml = pd.read_csv(mlf, sep="\t", header=None, usecols=[0, 2], names=["f", "st"])
    ml["id"] = ml.f.map(lambda p: os.path.basename(p).rsplit(".fna", 1)[0])
    stmap = dict(zip(ml.id, ml.st.astype(str)))
    sts = [next((v for k, v in stmap.items() if k.startswith(t) or t.startswith(k)), "NA") for t in names_ok]
    uniq = sorted(set(sts))
    pal = dict(zip(uniq, plt.cm.tab20(np.linspace(0, 1, max(len(uniq), 2)))))
    st_col = np.array([[pal[s]] for s in sts])

ratios = [3, 0.3, 8] if st_col is not None else [3, 8]
fig = plt.figure(figsize=(11, 8))
gs = GridSpec(1, len(ratios), width_ratios=ratios, wspace=0.03)
at = fig.add_subplot(gs[0])
for c in tree.get_nonterminals():
    kids = c.clades
    at.plot([depth[c]] * 2, [y[kids[0]], y[kids[-1]]], color="k", lw=.8)
    for k in kids:
        at.plot([depth[c], depth[k]], [y[k]] * 2, color="k", lw=.8)
at.set_ylim(len(names_ok) - .5, -.5); at.axis("off")
at.set_title("Core-genome tree", loc="center")

i = 1
if st_col is not None:
    ast = fig.add_subplot(gs[i]); i += 1
    ast.imshow(st_col, aspect="auto"); ast.axis("off")
    ast.set_title("ST", loc="center", fontsize=8)
ah = fig.add_subplot(gs[i])
ah.imshow(X, aspect="auto", cmap="Blues", vmin=0, vmax=1)
ah.set_xticks([]); ah.yaxis.tick_right()
ah.set_yticks(range(len(names_ok))); ah.set_yticklabels(names_ok, fontsize=6)
ah.set_xlabel(f"Accessory gene clusters (n = {X.shape[1]:,}, sorted by frequency)")
ah.set_title("Gene presence (dark) / absence (white)", loc="center")
for s in ah.spines.values(): s.set_visible(False)
if st_col is not None:
    fig.legend(handles=[Patch(color=pal[s], label=f"ST {s}") for s in uniq], loc="lower center",
               ncol=min(len(uniq), 8), frameon=False, fontsize=7, bbox_to_anchor=(.5, -.02))
save(fig, "tree_accessory_heatmap")
print("saved to", OUT)
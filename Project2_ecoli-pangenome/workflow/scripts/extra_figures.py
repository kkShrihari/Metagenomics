"""Extra figures and tables for the detailed report (ANI, gene-frequency spectrum, Heaps' law fit,
gene content vs phylogeny, tree with phylogroups, resistance, virulence, typing)."""
import argparse, os, re
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from Bio import Phylo
from scipy.stats import spearmanr
from sklearn.decomposition import PCA

ap = argparse.ArgumentParser()
ap.add_argument("--rtab", default="results/panaroo/gene_presence_absence.Rtab")
ap.add_argument("--ani", default="results/ani/ani_edges.tsv")
ap.add_argument("--tree", default="results/tree/core_tree.treefile")
ap.add_argument("--genomes", default="results/summary/genome_table.tsv")
ap.add_argument("--amr", default="results/typing/amr.tsv")
ap.add_argument("--vf", default="results/typing/virulence.tsv")
ap.add_argument("--iqtree", default="results/tree/core_tree.iqtree")
ap.add_argument("--figdir", default="figures")
ap.add_argument("--outdir", default="results/summary")
a = ap.parse_args()
os.makedirs(a.figdir, exist_ok=True); os.makedirs(a.outdir, exist_ok=True)
gid = lambda p: os.path.basename(str(p)).rsplit(".fna", 1)[0]
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
PGC = {"A": "#4C78A8", "B1": "#72B7B2", "B2": "#E45756", "C": "#F2CF5B", "D": "#54A24B", "E": "#B279A2", "F": "#FF9DA6", "G": "#9D755D"}


def save(fig, name):
    fig.savefig(f"{a.figdir}/{name}.png", dpi=220, bbox_inches="tight")
    fig.savefig(f"{a.figdir}/{name}.pdf", bbox_inches="tight"); plt.close(fig)


def pg_legend(ax, loc="best", **kw):
    ax.legend(handles=[Patch(color=c, label=p) for p, c in PGC.items()], title="Phylogroup", frameon=False, fontsize=7, title_fontsize=8, loc=loc, **kw)


G = pd.read_csv(a.genomes, sep="\t", dtype={"ST": str}).set_index("id")
M = pd.read_csv(a.rtab, sep="\t", index_col=0).astype(int)
n = M.shape[1]; cnt = M.sum(1)
tree = Phylo.read(a.tree, "newick")
dist = {}
leaves0 = [t.name for t in tree.get_terminals()]
for i, x in enumerate(leaves0):
    for y in leaves0[i + 1:]:
        dist[(x, y)] = tree.distance(x, y)
sup0 = [c.confidence for c in tree.get_nonterminals() if c.confidence is not None]
tree.root_at_midpoint(); tree.ladderize()
order = [t.name for t in tree.get_terminals()]
pg = G.phylogroup.to_dict()
E = {}   # extra numbers
E["min_support"] = int(min(sup0))

# ---------- 1. ANI overview
ani = pd.read_csv(a.ani, sep="\t")
ani["a"] = ani.Ref_file.map(gid); ani["b"] = ani.Query_file.map(gid)
A = pd.DataFrame(100.0, index=order, columns=order)
for r in ani.itertuples():
    A.loc[r.a, r.b] = r.ANI; A.loc[r.b, r.a] = r.ANI
fig, (h, m) = plt.subplots(1, 2, figsize=(13, 6.2), gridspec_kw={"width_ratios": [1, 1.7]})
h.hist(ani.ANI, bins=30, color="#4C78A8", edgecolor="white"); h.axvline(95, color="#E45756", ls="--")
h.set_xlim(94.5, 100.2); h.text(95.12, h.get_ylim()[1] * .96, "species cutoff\n95% ANI", color="#E45756", fontsize=8, va="top")
h.set_xlabel("Pairwise ANI (%)"); h.set_ylabel("Number of genome pairs"); h.set_title(f"ANI distribution ({len(ani)} pairs)")
im = m.imshow(A.values, vmin=96, vmax=100, cmap="viridis")
lab = [f"{i}  ({pg[i]}, ST{G.loc[i, 'ST']})" for i in order]
m.set_xticks(range(n)); m.set_yticks(range(n)); m.set_xticklabels(lab, rotation=90, fontsize=5.5); m.set_yticklabels(lab, fontsize=5.5)
for l, i in zip(m.get_xticklabels(), order): l.set_color(PGC[pg[i]])
for l, i in zip(m.get_yticklabels(), order): l.set_color(PGC[pg[i]])
m.set_title("ANI matrix (genomes in core-tree order)"); fig.colorbar(im, ax=m, shrink=.7, label="ANI (%)")
for s in m.spines.values(): s.set_visible(False)
fig.tight_layout(); save(fig, "ani_overview")
low = ani.sort_values("ANI").head(6)[["a", "b", "ANI", "Align_fraction_ref", "Align_fraction_query"]].copy()
low["phylogroup_a"] = low.a.map(pg); low["phylogroup_b"] = low.b.map(pg)
low.to_csv(f"{a.outdir}/ani_lowest_pairs.tsv", sep="\t", index=False)
E["ani_median"] = float(ani.ANI.median())
E["ani_pairs_ge99"] = int((ani.ANI >= 99).sum())

# ---------- 2. gene-frequency spectrum + per-genome content
spec = cnt.value_counts().reindex(range(1, n + 1), fill_value=0)
core = cnt >= 0.99 * n; soft = (cnt >= 0.95 * n) & ~core; shell = (cnt >= 0.15 * n) & (cnt < 0.95 * n); cloud = cnt < 0.15 * n
cat = pd.Series(np.where(core, "Core", np.where(soft, "Soft core", np.where(shell, "Shell", "Cloud"))), index=M.index)
CC = {"Core": "#1b4965", "Soft core": "#5fa8d3", "Shell": "#bee9e8", "Cloud": "#f4a261"}
fig, (s1, s2) = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"width_ratios": [1, 1.2]})
cols = [CC[cat[cnt == k].iloc[0]] if (cnt == k).any() else "#ccc" for k in spec.index]
s1.bar(spec.index, spec.values, color=cols, edgecolor="k", lw=.3); s1.set_yscale("log")
s1.set_xlabel("Number of genomes containing the gene cluster"); s1.set_ylabel("Number of gene clusters (log scale)")
s1.set_title("Gene-frequency spectrum"); s1.legend(handles=[Patch(color=c, label=k) for k, c in CC.items()], frameon=False, fontsize=8)
for x, v in spec.items():
    if v > 0 and (x in (1, 2, n) or v == spec.max()): s1.text(x, v * 1.12, f"{v:,}", ha="center", fontsize=7)
s1.set_ylim(top=spec.max() * 3)
comp = pd.DataFrame({c: M[cat == c].sum(0) for c in CC}).loc[order]
left = np.zeros(n)
for c in CC:
    s2.barh(range(n), comp[c], left=left, color=CC[c], edgecolor="white", lw=.3, label=c); left += comp[c].values
s2.set_yticks(range(n)); s2.set_yticklabels([f"{i} ({pg[i]})" for i in order], fontsize=6.5); s2.invert_yaxis()
for l, i in zip(s2.get_yticklabels(), order): l.set_color(PGC[pg[i]])
s2.set_xlabel("Gene clusters present in the genome"); s2.set_title("Gene content per genome by category (tree order)")
fig.tight_layout(); save(fig, "gene_frequency_spectrum")
comp.assign(total=comp.sum(1)).rename_axis("id").to_csv(f"{a.outdir}/gene_content_per_genome.tsv", sep="\t")
E["singleton_clusters"] = int(spec.loc[1]); E["clusters_in_all_genomes"] = int(spec.loc[n])
E["genome_total_clusters_min"] = int(comp.sum(1).min()); E["genome_total_clusters_max"] = int(comp.sum(1).max())

# ---------- 3. accumulation table + Heaps' law fit (same permutations/seed as the other scripts)
rng = np.random.default_rng(1); Abool = M.values.astype(bool); R = 200
pan = np.zeros((R, n)); cor = np.zeros((R, n))
for r in range(R):
    cum = np.cumsum(Abool[:, rng.permutation(n)], axis=1)
    pan[r] = (cum > 0).sum(0); cor[r] = (cum == np.arange(1, n + 1)).sum(0)
newg = np.diff(pan, axis=1); ns = np.arange(2, n + 1)
mean_new = newg.mean(0)
slope, icpt = np.polyfit(np.log(ns), np.log(mean_new), 1)
pred = icpt + slope * np.log(ns); ss = ((np.log(mean_new) - pred) ** 2).sum(); st = ((np.log(mean_new) - np.log(mean_new).mean()) ** 2).sum()
r2 = 1 - ss / st
pd.DataFrame([{"k": round(float(np.exp(icpt)), 1), "alpha": round(-slope, 3), "R2": round(r2, 3), "points": len(ns), "permutations": R}]).to_csv(f"{a.outdir}/heaps_fit.tsv", sep="\t", index=False)
pts = [1, 2, 3, 5, 10, 15, 20, 25, 30]
rows = []
for N in pts:
    rows.append({"genomes": N, "pangenome_mean": round(pan[:, N - 1].mean()), "pangenome_min": int(pan[:, N - 1].min()), "pangenome_max": int(pan[:, N - 1].max()),
                 "core_mean": round(cor[:, N - 1].mean()), "new_genes_added": "" if N == 1 else round(mean_new[N - 2])})
pd.DataFrame(rows).to_csv(f"{a.outdir}/accumulation_table.tsv", sep="\t", index=False)
fig, (f1, f2) = plt.subplots(1, 2, figsize=(11, 4.2))
f1.fill_between(ns, np.percentile(newg, 5, axis=0), np.percentile(newg, 95, axis=0), color="#f4a261", alpha=.3, lw=0)
f1.plot(ns, mean_new, color="#e76f51", lw=2); f1.set_xlabel("Genome number added (N)"); f1.set_ylabel("New gene clusters added")
f1.set_title("Gene clusters added by each new genome")
f2.scatter(ns, mean_new, s=18, color="#1b4965", zorder=3, label="mean over permutations")
f2.plot(ns, np.exp(pred), "--", color="#e76f51", label=f"fit: k N$^{{-\\alpha}}$, $\\alpha$ = {-slope:.2f}, R$^2$ = {r2:.2f}")
f2.set_xscale("log"); f2.set_yscale("log"); f2.set_xticks([2, 3, 5, 10, 20, 30]); f2.set_xticklabels(["2", "3", "5", "10", "20", "30"]); f2.minorticks_off(); f2.set_xlabel("Genome number (N, log)"); f2.set_ylabel("New gene clusters (log)")
f2.set_title("Heaps' law fit"); f2.legend(frameon=False, fontsize=8)
fig.tight_layout(); save(fig, "heaps_law_fit")

# ---------- 4. gene content vs phylogeny (PCA + Jaccard vs patristic distance)
accm = M[cnt < n].T.loc[order]
pca = PCA(n_components=2); Z = pca.fit_transform(accm.values.astype(float))
X = accm.values.astype(float); inter = X @ X.T; sz = X.sum(1)
J = 1 - inter / (sz[:, None] + sz[None, :] - inter)
Jd = pd.DataFrame(J, index=order, columns=order)
pairs = [(x, y, dist[(x, y)] if (x, y) in dist else dist[(y, x)], Jd.loc[x, y]) for i, x in enumerate(order) for y in order[i + 1:]]
P = pd.DataFrame(pairs, columns=["a", "b", "patristic", "jaccard"]); P["same_pg"] = P.a.map(pg) == P.b.map(pg)
rho, pval = spearmanr(P.patristic, P.jaccard)
fig, (p1, p2) = plt.subplots(1, 2, figsize=(12, 5))
p1.scatter(Z[:, 0], Z[:, 1], c=[PGC[pg[i]] for i in order], s=55, edgecolor="k", lw=.5)
p1.set_xlabel(f"PC1 ({100 * pca.explained_variance_ratio_[0]:.1f}% of variance)"); p1.set_ylabel(f"PC2 ({100 * pca.explained_variance_ratio_[1]:.1f}%)")
p1.set_title("PCA of accessory gene presence/absence"); pg_legend(p1, loc="best")
for flag, col, lab_ in ((False, "#bbbbbb", "different phylogroups"), (True, "#1b4965", "same phylogroup")):
    q = P[P.same_pg == flag]; p2.scatter(q.patristic, q.jaccard, s=12, color=col, alpha=.75, label=lab_)
p2.set_xlabel("Core-genome patristic distance (substitutions/site)"); p2.set_ylabel("Accessory-gene Jaccard distance")
p2.set_title(f"Gene content vs phylogeny (Spearman $\\rho$ = {rho:.2f})"); p2.legend(frameon=False, fontsize=8)
fig.tight_layout(); save(fig, "gene_content_vs_phylogeny")
E.update({"pca_pc1_pct": round(100 * pca.explained_variance_ratio_[0], 1), "pca_pc2_pct": round(100 * pca.explained_variance_ratio_[1], 1),
          "spearman_jaccard_vs_patristic": round(float(rho), 2), "spearman_p": float(pval),
          "jaccard_same_pg_median": round(float(P[P.same_pg].jaccard.median()), 2), "jaccard_diff_pg_median": round(float(P[~P.same_pg].jaccard.median()), 2)})

# ---------- 5. core tree with phylogroups, ST and support
depth = tree.depths(); ypos = {l: i for i, l in enumerate(tree.get_terminals())}
for c in tree.get_nonterminals(order="postorder"): ypos[c] = np.mean([ypos[k] for k in c.clades])
xmax = max(depth.values())
fig, ax = plt.subplots(figsize=(10, 8.5))
lowsup = 0
for c in tree.get_nonterminals():
    ks = c.clades; ax.plot([depth[c]] * 2, [ypos[ks[0]], ypos[ks[-1]]], color="k", lw=.9)
    for k in ks: ax.plot([depth[c], depth[k]], [ypos[k]] * 2, color="k", lw=.9)
    if c.confidence is not None and c.confidence < 95:
        lowsup += 1; ax.scatter([depth[c]], [ypos[c]], s=28, color="#E45756", zorder=4)
for l in tree.get_terminals():
    ax.scatter([depth[l]], [ypos[l]], s=26, color=PGC[pg[l.name]], edgecolor="k", lw=.4, zorder=4)
    ax.text(xmax * 1.02, ypos[l], f"{l.name}   ST{G.loc[l.name, 'ST']}   {pg[l.name]}", va="center", fontsize=7.5, color="#222")
ax.plot([0, 0.01], [n + .3, n + .3], color="k", lw=2); ax.text(0.005, n + .75, "0.01", ha="center", fontsize=8)
ax.set_xlim(-xmax * .02, xmax * 1.55); ax.set_ylim(n + 1.2, -1); ax.axis("off")
ax.legend(handles=[Patch(color=c, label=f"Phylogroup {p}") for p, c in PGC.items()],
          frameon=False, fontsize=8, loc="lower left", bbox_to_anchor=(0, .05))
ax.set_title(f"Midpoint-rooted core-genome tree (bootstrap support {E['min_support']}-100 on every internal branch)", loc="center")
fig.tight_layout(); save(fig, "tree_phylogroups")
E["nodes_support_lt95"] = lowsup; E["tree_length"] = None

# ---------- 6. acquired resistance
am = pd.read_csv(a.amr, sep="\t"); am["id"] = am["#FILE"].map(gid); am = am[~am.GENE.str.startswith("blaEC")]
am["cls"] = am.RESISTANCE.fillna("").str.split(";").str[0]
gene_cls = am.drop_duplicates("GENE").set_index("GENE").cls
mat = pd.crosstab(am.id, am.GENE).clip(upper=1)
rows_ = [i for i in order if i in mat.index]
freq = mat.sum().sort_values(ascending=False)
gorder = sorted(freq.index, key=lambda g_: (gene_cls[g_], -freq[g_], g_))
mat = mat.loc[rows_, gorder]
fig, (r1, r2_) = plt.subplots(1, 2, figsize=(14, 6), gridspec_kw={"width_ratios": [3.6, 1]})
r1.imshow(mat.values, cmap="Greys", aspect="auto", vmin=0, vmax=1.2)
r1.set_xticks(range(mat.shape[1])); r1.set_xticklabels([f"{g_}  ({gene_cls[g_].title()})" for g_ in mat.columns], rotation=90, fontsize=6.5)
r1.set_yticks(range(len(rows_))); r1.set_yticklabels([f"{i} ({pg[i]}, ST{G.loc[i, 'ST']})" for i in rows_], fontsize=7.5)
for l, i in zip(r1.get_yticklabels(), rows_): l.set_color(PGC[pg[i]])
r1.set_title("Acquired resistance genes in the genomes that carry any (dark = present)")
r1.set_xticks(np.arange(-.5, mat.shape[1], 1), minor=True); r1.set_yticks(np.arange(-.5, len(rows_), 1), minor=True)
r1.grid(which="minor", color="white", lw=.6); r1.tick_params(which="minor", length=0)
gen_cls = am.assign(c=am.RESISTANCE.fillna("").str.split(";")).explode("c").drop_duplicates(["id", "c"]).c.value_counts()
r2_.barh(range(len(gen_cls)), gen_cls.values, color="#4C78A8"); r2_.set_yticks(range(len(gen_cls))); r2_.set_yticklabels([x.title() for x in gen_cls.index], fontsize=7)
r2_.invert_yaxis(); r2_.set_xlabel("Genomes with >= 1 gene"); r2_.set_title("Drug classes")
r2_.set_xlim(0, gen_cls.max() * 1.15)
for i, v in enumerate(gen_cls.values): r2_.text(v + .1, i, str(v), va="center", fontsize=7)
fig.tight_layout(); save(fig, "amr_overview")
tab = am.groupby("GENE").agg(drug_class=("RESISTANCE", "first"), n_genomes=("id", "nunique"), genomes=("id", lambda s: ";".join(sorted(set(s))))).sort_values("n_genomes", ascending=False)
tab.reset_index().to_csv(f"{a.outdir}/amr_gene_table.tsv", sep="\t", index=False)
E["acquired_amr_distinct_genes"] = int(tab.shape[0])

# ---------- 7. virulence vs phylogroup, genome size vs accessory genes
fig, (v1, v2) = plt.subplots(1, 2, figsize=(12, 4.8))
pgs = [p for p in PGC if p in set(G.phylogroup)]
for i, p in enumerate(pgs):
    y_ = G[G.phylogroup == p].virulence_genes.values; x_ = i + (np.random.default_rng(2).random(len(y_)) - .5) * .35
    v1.scatter(x_, y_, s=40, color=PGC[p], edgecolor="k", lw=.5, zorder=3); v1.hlines(np.median(y_), i - .3, i + .3, color="k", lw=1.5)
v1.set_xticks(range(len(pgs))); v1.set_xticklabels([f"{p}\n(n={int((G.phylogroup == p).sum())})" for p in pgs]); v1.set_ylabel("Distinct VFDB genes per genome")
v1.set_title("Virulence-gene content by phylogroup (bar = median)")
rho2, p2v = spearmanr(G.genome_bp, G.accessory_clusters)
v2.scatter(G.genome_bp / 1e6, G.accessory_clusters, c=[PGC[x] for x in G.phylogroup], s=55, edgecolor="k", lw=.5)
v2.set_xlabel("Genome size (Mb)"); v2.set_ylabel("Accessory gene clusters per genome"); v2.set_title(f"Genome size vs accessory genes (Spearman $\\rho$ = {rho2:.2f})")
pg_legend(v2, loc="upper left")
fig.tight_layout(); save(fig, "virulence_and_genome_size")
E["spearman_size_accessory"] = round(float(rho2), 2); E["spearman_size_accessory_p"] = float(p2v)
vf = pd.read_csv(a.vf, sep="\t"); vf["id"] = vf["#FILE"].map(gid)
vc = vf.groupby("GENE").id.nunique()
E.update({"vfdb_distinct_genes": int(vc.size), "vfdb_genes_in_all_genomes": int((vc == n).sum()), "vfdb_genes_in_one_genome": int((vc == 1).sum())})

# ---------- 8. typing overview
fig, (t1, t2) = plt.subplots(1, 2, figsize=(11, 4))
pc = G.phylogroup.value_counts().reindex(list(PGC)).dropna()
t1.bar(pc.index, pc.values, color=[PGC[p] for p in pc.index], edgecolor="k", lw=.5)
for i, v in enumerate(pc.values): t1.text(i, v + .15, str(int(v)), ha="center", fontsize=8)
t1.set_ylabel("Genomes"); t1.set_title("Clermont phylogroups")
sc = G.ST.value_counts(); rep = sc[sc > 1]
stp = G.drop_duplicates("ST").set_index("ST").phylogroup
t2.bar([f"ST{s}" for s in rep.index], rep.values, color=[PGC[stp[s]] for s in rep.index], edgecolor="k", lw=.5)
t2.set_ylabel("Genomes"); t2.set_yticks(range(0, int(rep.max()) + 1)); t2.set_title(f"Repeated sequence types ({int((sc == 1).sum())} further STs occur once)")
fig.tight_layout(); save(fig, "typing_overview")

# ---------- tables
st_tab = (G.reset_index().groupby("ST").agg(phylogroup=("phylogroup", "first"), n_genomes=("id", "size"), genomes=("id", lambda s: ";".join(sorted(s))))
          .reset_index().sort_values(["n_genomes", "ST"], ascending=[False, True]))
st_tab.to_csv(f"{a.outdir}/st_table.tsv", sep="\t", index=False)
ps = G.groupby("phylogroup").agg(genomes=("ST", "size"), distinct_STs=("ST", "nunique"), genome_Mb=("genome_bp", lambda s: s.mean() / 1e6), CDS=("cds", "mean"),
                                 accessory_clusters=("accessory_clusters", "mean"), acquired_AMR=("amr_acquired", "mean"), virulence_genes=("virulence_genes", "mean")).round(2)
ps.reindex(list(PGC)).dropna().reset_index().to_csv(f"{a.outdir}/phylogroup_summary.tsv", sep="\t", index=False)

txt = open(a.iqtree).read()
g_ = lambda pat: re.search(pat, txt).group(1)
E.update({"constant_sites_pct": float(g_(r"Number of constant sites: \S+ \(= ([\d.]+)%")), "parsimony_informative_sites": int(g_(r"parsimony informative sites: (\d+)")),
          "distinct_site_patterns": int(g_(r"distinct site patterns: (\d+)")), "gamma_shape": float(g_(r"Gamma shape alpha: ([\d.]+)")),
          "tree_length": float(g_(r"Total tree length \(sum of branch lengths\): ([\d.]+)"))})
pd.Series(E).rename_axis("key").reset_index(name="value").to_csv(f"{a.outdir}/extra_numbers.tsv", sep="\t", index=False)
for k_, v_ in E.items(): print(f"{k_}\t{v_}")

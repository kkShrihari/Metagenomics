"""Collect every number used in the README and the answer sheet into small tables."""
import argparse, os, re, numpy as np, pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--rtab", default="results/panaroo/gene_presence_absence.Rtab")
ap.add_argument("--ani", default="results/ani/ani_edges.tsv")
ap.add_argument("--mlst", default="results/typing/mlst.tsv")
ap.add_argument("--phylo", default="results/typing/phylogroups.tsv")
ap.add_argument("--amr", default="results/typing/amr.tsv")
ap.add_argument("--vf", default="results/typing/virulence.tsv")
ap.add_argument("--iqtree", default="results/tree/core_tree.iqtree")
ap.add_argument("--prokka", default="results/prokka")
ap.add_argument("--outdir", default="results/summary")
a = ap.parse_args()
os.makedirs(a.outdir, exist_ok=True)
gid = lambda p: os.path.basename(str(p)).rsplit(".fna", 1)[0]

# ---- pangenome composition + Heaps' law (same permutations/seed as the figure script)
M = pd.read_csv(a.rtab, sep="\t", index_col=0).astype(int)
n = M.shape[1]; cnt = M.sum(1)
core = cnt >= 0.99 * n; soft = (cnt >= 0.95 * n) & ~core
shell = (cnt >= 0.15 * n) & (cnt < 0.95 * n); cloud = cnt < 0.15 * n
rng = np.random.default_rng(1); A = M.values.astype(bool); R = 200
pan = np.zeros((R, n)); cor = np.zeros((R, n))
for r in range(R):
    cum = np.cumsum(A[:, rng.permutation(n)], axis=1)
    pan[r] = (cum > 0).sum(0); cor[r] = (cum == np.arange(1, n + 1)).sum(0)
ns = np.arange(2, n + 1); new = np.diff(pan.mean(0))
alpha = -np.polyfit(np.log(ns), np.log(new), 1)[0]

# ---- ANI
ani = pd.read_csv(a.ani, sep="\t")

# ---- typing tables
ml = pd.read_csv(a.mlst, sep="\t", header=None, usecols=[0, 1, 2], names=["f", "scheme", "ST"])
ml["id"] = ml.f.map(gid); ml["ST"] = ml.ST.astype(str)
rows = [l.split() for l in open(a.phylo) if l.strip()]
ph = pd.DataFrame({"id": [gid(r[0]) for r in rows], "phylogroup": [r[-1] for r in rows]})
am = pd.read_csv(a.amr, sep="\t"); am["id"] = am["#FILE"].map(gid)
am["intrinsic"] = am.GENE.str.startswith("blaEC")
vf = pd.read_csv(a.vf, sep="\t"); vf["id"] = vf["#FILE"].map(gid)
g = ml[["id", "ST"]].merge(ph[["id", "phylogroup"]], on="id", how="left")
g["amr_hits_total"] = g.id.map(am.groupby("id").size()).fillna(0).astype(int)
g["amr_acquired"] = g.id.map(am[~am.intrinsic].groupby("id").size()).fillna(0).astype(int)
g["virulence_genes"] = g.id.map(vf.groupby("id").GENE.nunique()).fillna(0).astype(int)
g["accessory_clusters"] = g.id.map(M[cnt < 0.99 * n].sum(0))
g.sort_values(["phylogroup", "ST", "id"]).to_csv(f"{a.outdir}/genome_table.tsv", sep="\t", index=False)
cls = am[~am.intrinsic].RESISTANCE.str.split(";").explode().value_counts()
cls.rename_axis("drug_class").reset_index(name="n_hits").to_csv(f"{a.outdir}/amr_by_class.tsv", sep="\t", index=False)

txt = open(a.iqtree).read()
sites = int(re.search(r"(\d+) sequences with (\d+) nucleotide sites", txt).group(2))
model = re.search(r"Model of substitution: (\S+)", txt).group(1)
ll = float(re.search(r"Log-likelihood of the tree: (-?[\d.]+)", txt).group(1))

def prokka_stat(i, key):
    for l in open(f"{a.prokka}/{i}/{i}.txt"):
        if l.startswith(key + ":"):
            return int(l.split(":")[1])
    return np.nan
g["cds"] = g.id.map(lambda i: prokka_stat(i, "CDS")); g["genome_bp"] = g.id.map(lambda i: prokka_stat(i, "bases"))
g.sort_values(["phylogroup", "ST", "id"]).to_csv(f"{a.outdir}/genome_table.tsv", sep="\t", index=False)

K = {
 "prokka_cds_min": int(g.cds.min()), "prokka_cds_max": int(g.cds.max()), "prokka_cds_median": int(g.cds.median()),
 "genome_mb_min": round(g.genome_bp.min() / 1e6, 2), "genome_mb_max": round(g.genome_bp.max() / 1e6, 2),
 "genome_mb_total": round(g.genome_bp.sum() / 1e6, 1),
 "genomes": n, "gene_clusters": len(M),
 "core_99_100": int(core.sum()), "soft_core_95_99": int(soft.sum()),
 "shell_15_95": int(shell.sum()), "cloud_lt15": int(cloud.sum()),
 "cloud_pct": round(100 * cloud.sum() / len(M), 1),
 "heaps_alpha": round(alpha, 3), "pangenome_open": bool(alpha < 1),
 "pan_size_at_n": int(pan.mean(0)[-1].round()), "core_size_at_n": int(cor.mean(0)[-1].round()),
 "new_genes_genome_2": int(round(new[0])), "new_genes_last_genome": int(round(new[-1])),
 "ani_pairs": len(ani), "ani_min": float(ani.ANI.min()), "ani_max": float(ani.ANI.max()),
 "n_ST": g.ST.nunique(), "n_phylogroups": g.phylogroup.nunique(),
 "amr_genomes_acquired_0": int((g.amr_acquired == 0).sum()),
 "amr_genomes_acquired_ge1": int((g.amr_acquired >= 1).sum()),
 "amr_genomes_acquired_ge3": int((g.amr_acquired >= 3).sum()),
 "amr_acquired_max": int(g.amr_acquired.max()),
 "virulence_min": int(g.virulence_genes.min()), "virulence_max": int(g.virulence_genes.max()),
 "core_alignment_sites": sites, "iqtree_model": model, "iqtree_logL": ll,
}
pd.Series(K).rename_axis("key").reset_index(name="value").to_csv(f"{a.outdir}/key_numbers.tsv", sep="\t", index=False)
pd.DataFrame({"genomes": np.arange(1, n + 1), "pan_mean": pan.mean(0), "core_mean": cor.mean(0)}).round(1)\
  .to_csv(f"{a.outdir}/accumulation_curve.tsv", sep="\t", index=False)
for k, v in K.items(): print(f"{k}\t{v}")

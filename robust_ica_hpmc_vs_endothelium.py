#!/usr/bin/env python3
"""
robust_ica_hpmc_vs_endothelium.py

Exploratory, supplementary analysis (not part of the project form): robust independent
component analysis (RobustICA; Anglada-Girotto et al., BMC Bioinformatics 2022) of the
control samples used in the main analysis (HPMC vs cultured endothelium) and the ex vivo
validation set.

Why: PCA mixes sources of variation in one axis (our PC1 = technology + biology). ICA
looks for statistically independent components, so it may separate a "technology"
component from an "HPMC vs endothelium" component. A component is considered a candidate
biological signal only if it separates HPMC from endothelium WITHIN microarrays AND WITHIN
RNA-seq (same direction), i.e. it cannot be explained by measurement technology.

Input: the gene-level files used by the main analysis (same as the PCA in qc_etap1.R):
  processed_data_eksp/  (HPMC, without donor duplicates)
  processed_data/       (endothelium)
Data: common genes; within-sample z-score (main-analysis input); genes centred.

Run (from the project folder):
  pip install robustica          # once
  python3 robust_ica_hpmc_vs_endothelium.py            # default: 10 components, 100 runs
  python3 robust_ica_hpmc_vs_endothelium.py 12 200     # n_components, robust_runs

Output: ica_results/
  ica_component_summary.csv   per component: stability, variance explained by cell type /
                              technology / dataset (eta^2), direction within each technology
  ica_sample_weights.csv      A matrix (samples x components)
  ica_gene_weights.csv        S matrix (genes x components)
  ica_top_genes_<IC>.csv      top 50 genes on each side of the best cell-type component(s)
  ica_figures.pdf             overview heatmap, sample weights per dataset, top genes, markers
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

N_COMP = int(sys.argv[1]) if len(sys.argv) > 1 else 10
RUNS = int(sys.argv[2]) if len(sys.argv) > 2 else 100
SEED = 2024
OUT = "ica_results"
os.makedirs(OUT, exist_ok=True)

# dataset, cell type, technology, role, file
DATASETS = [
    ("E-MTAB-7485", "HPMC",  "microarray", "main",       "exp_affy_A.csv"),
    ("E-MTAB-6351", "HPMC",  "microarray", "main",       "exp_agilent_B_6351.csv"),
    ("GSE121372",   "HPMC",  "microarray", "main",       "exp_illumina_GSE121372.csv"),
    ("GSE92453",    "HPMC",  "microarray", "main",       "exp_agilent_ARM5_GSE92453.csv"),
    ("GSE146955",   "HPMC",  "RNA-seq",    "main",       "exp_rnaseq_ARM7.csv"),
    ("GSE87295",    "HUVEC", "microarray", "main",       "exp_illumina_ARM10_GSE87295.csv"),
    ("GSE116428",   "HUVEC", "RNA-seq",    "main",       "exp_rnaseq_ARM11_GSE116428.csv"),
    ("GSE219078",   "HDMEC", "RNA-seq",    "main",       "exp_rnaseq_ARM13_GSE219078.csv"),
    ("E-MEXP-455",  "BEC",   "microarray", "validation", "exp_affy_ARM12_E-MEXP-455.csv"),
]
MARKERS_HPMC = ["MSLN", "UPK3B", "KRT8", "KRT18", "KRT19", "CALB2", "WT1", "PDPN"]
MARKERS_ENDO = ["PECAM1", "CDH5", "VWF", "KDR", "TEK", "CLDN5", "ESAM"]
CT_COL = {"HPMC": "#D55E00", "HUVEC": "#0072B2", "HDMEC": "#009E73", "BEC": "#CC79A7"}  # Okabe-Ito, colour-blind safe
COL_HPMC_SIDE, COL_ENDO_SIDE = "#D55E00", "#0072B2"
TECH_MARK = {"microarray": "o", "RNA-seq": "^"}


def pick(fname):
    for d in ("processed_data_eksp", "processed_data"):
        p = os.path.join(d, fname)
        if os.path.exists(p):
            return p
    return None


def read_matrix(path):
    df = pd.read_csv(path)
    df = df.rename(columns={df.columns[0]: "SYMBOL"}).dropna(subset=["SYMBOL"])
    df = df.groupby("SYMBOL").mean(numeric_only=True)
    m = df.astype(float)
    if np.nanmax(m.values) > 100:            # linear scale -> log2
        m = np.log2(m.clip(lower=0) + 1)
    return m


# ── 1. data ───────────────────────────────────────────────────────
mats, meta = [], []
for ds, ct, tech, role, f in DATASETS:
    p = pick(f)
    if p is None:
        print(f"!!! missing file for {ds} ({f}); dataset skipped")
        continue
    m = read_matrix(p)
    m.columns = [f"{ds}:{c}" for c in m.columns]
    mats.append(m)
    for c in m.columns:
        meta.append({"sample": c, "dataset": ds, "cell_type": ct,
                     "group": "HPMC" if ct == "HPMC" else "endothelium",
                     "technology": tech, "role": role})
common = sorted(set.intersection(*[set(m.index) for m in mats]))
X = pd.concat([m.loc[common] for m in mats], axis=1)
X = X.loc[X.notna().all(axis=1)]
meta = pd.DataFrame(meta).set_index("sample").loc[X.columns]
print(f"Samples: {X.shape[1]} from {meta.dataset.nunique()} datasets; common genes: {X.shape[0]}")

Z = (X - X.mean(axis=0)) / X.std(axis=0, ddof=1)       # within-sample z-score
Z = Z.sub(Z.mean(axis=1), axis=0)                       # centre genes
Z = Z.loc[Z.std(axis=1) > 0]

# ── 2. RobustICA ──────────────────────────────────────────────────
from robustica import RobustICA
rica = RobustICA(n_components=N_COMP, robust_runs=RUNS, random_state=SEED, verbose=False)
S, A = rica.fit_transform(Z.values)                   # S: genes x k, A: samples x k
k = S.shape[1]
ics = [f"IC{i + 1}" for i in range(k)]
S = pd.DataFrame(S, index=Z.index, columns=ics)
A = pd.DataFrame(A, index=Z.columns, columns=ics)
for ic in ics:                                         # orient: positive weight = higher in HPMC
    if A.loc[meta.group == "HPMC", ic].mean() < A.loc[meta.group == "endothelium", ic].mean():
        A[ic] *= -1; S[ic] *= -1
print(f"Robust components: {k} (requested {N_COMP}, runs {RUNS})")

stab = None
try:
    stab = pd.DataFrame(rica.clustering.stats_).reset_index(drop=True)   # one row per component, same order as S
except Exception as e:
    print("(component stability statistics not available:", e, ")")


# ── 3. association of components with cell type / technology / dataset ──
def eta2(values, groups):
    v = np.asarray(values, float); g = np.asarray(groups)
    ss_t = ((v - v.mean()) ** 2).sum()
    ss_b = sum(((v[g == u].mean() - v.mean()) ** 2) * (g == u).sum() for u in np.unique(g))
    return ss_b / ss_t if ss_t > 0 else np.nan


rows = []
main = meta.role == "main"
for i, ic in enumerate(ics):
    a = A[ic]
    r = {"component": ic,
         "eta2_cell_group": eta2(a[main], meta.group[main]),
         "eta2_technology": eta2(a[main], meta.technology[main]),
         "eta2_dataset": eta2(a[main], meta.dataset[main])}
    # within each technology: dataset means; complete separation HPMC vs endothelium?
    for tech in ("microarray", "RNA-seq"):
        sel = main & (meta.technology == tech)
        dm = a[sel].groupby(meta.dataset[sel]).mean()
        grp = meta[sel].groupby("dataset").group.first()
        h, e = dm[grp == "HPMC"], dm[grp == "endothelium"]
        r[f"diff_{tech}"] = h.mean() - e.mean() if len(h) and len(e) else np.nan
        r[f"separates_{tech}"] = bool(len(h) and len(e) and h.min() > e.max())
    va = meta.dataset == "E-MEXP-455"
    hp_arr = main & (meta.group == "HPMC") & (meta.technology == "microarray")
    r["ex_vivo_BEC_below_HPMC"] = bool(va.any() and a[va].mean() < a[hp_arr].groupby(meta.dataset[hp_arr]).mean().min())
    r["explained_var_pct"] = 100 * np.var(np.outer(S[ic], A[ic])) / np.var(Z.values) if np.var(Z.values) > 0 else np.nan
    rows.append(r)
summ = pd.DataFrame(rows)
summ["stable"] = True
if stab is not None and len(stab) == k:
    summ["cluster_id"] = stab["cluster_id"].values
    summ["runs_found_pct"] = 100 * stab["cluster_size"].values / RUNS     # in how many ICA runs the component appeared
    # cluster -1 = DBSCAN noise (not a reproducible component); require presence in >= 50% of runs
    summ["stable"] = (summ.cluster_id >= 0) & (summ.runs_found_pct >= 50)
summ["candidate_biological"] = summ.separates_microarray & summ["separates_RNA-seq"] & summ.stable
summ.to_csv(os.path.join(OUT, "ica_component_summary.csv"), index=False, float_format="%.3f")
A.join(meta).to_csv(os.path.join(OUT, "ica_sample_weights.csv"), float_format="%.4f")
S.to_csv(os.path.join(OUT, "ica_gene_weights.csv"), float_format="%.4f")

pd.set_option("display.width", 200)
print("\nComponent summary (eta2 = share of component variance explained by the factor):")
print(summ[["component"] + (["runs_found_pct"] if "runs_found_pct" in summ else []) + ["stable", "eta2_cell_group", "eta2_technology", "eta2_dataset",
            "separates_microarray", "separates_RNA-seq", "ex_vivo_BEC_below_HPMC",
            "candidate_biological"]].round(2).to_string(index=False))

cand = summ[summ.candidate_biological].sort_values("eta2_cell_group", ascending=False)
best = list(cand.component) if len(cand) else [summ.sort_values("eta2_cell_group", ascending=False).component.iloc[0]]
if not len(cand):
    print("\nNo component separates HPMC from endothelium within BOTH technologies; "
          "showing the component most associated with cell group instead.")
for ic in best[:3]:
    s = S[ic].sort_values()
    top = pd.DataFrame({"higher_in_HPMC": s.index[::-1][:50], "weight_HPMC": s.values[::-1][:50],
                        "higher_in_endothelium": s.index[:50], "weight_endothelium": s.values[:50]})
    top.to_csv(os.path.join(OUT, f"ica_top_genes_{ic}.csv"), index=False, float_format="%.3f")

# ── 4. figures (colour: Okabe-Ito, English) ───────────────────────────────
order = (meta.drop_duplicates("dataset")
         .assign(o1=lambda d: d.group.map({"HPMC": 0, "endothelium": 1}),
                 o2=lambda d: d.technology.map({"microarray": 0, "RNA-seq": 1}),
                 o3=lambda d: (d.role == "validation").astype(int))
         .sort_values(["o3", "o1", "o2"]).dataset.tolist())

with PdfPages(os.path.join(OUT, "ica_figures.pdf")) as pdf:
    # page 1: overview
    fig, ax = plt.subplots(figsize=(8.5, 0.45 * k + 2.2))
    H = summ.set_index("component")[["eta2_cell_group", "eta2_technology", "eta2_dataset"]]
    im = ax.imshow(H.values, cmap="Greys", vmin=0, vmax=1, aspect="auto")
    for (i, j), v in np.ndenumerate(H.values):
        ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=8, color="white" if v > 0.55 else "black")
    ax.set_xticks(range(3), ["HPMC vs\nendothelium", "technology", "dataset"])
    lab = [f"{c}{'  [x]' if summ.candidate_biological.iloc[i] else ''}{'' if summ.stable.iloc[i] else '  (unstable)'}" for i, c in enumerate(H.index)]
    ax.set_yticks(range(k), lab)
    ax.set_title("Robust ICA: share of each component's sample weights explained by each factor\n"
                 "([x] = stable and separates HPMC from endothelium within microarrays and within RNA-seq)", fontsize=9)
    fig.colorbar(im, ax=ax, fraction=0.04, label="eta²")
    fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

    # pages 2+: sample weights of the best component(s)
    for ic in best[:3]:
        fig, ax = plt.subplots(figsize=(11, 5))
        rng = np.random.default_rng(1)
        for xi, ds in enumerate(order):
            sel = meta.dataset == ds
            m0 = meta[sel].iloc[0]
            ax.scatter(xi + rng.uniform(-0.15, 0.15, sel.sum()), A.loc[sel, ic],
                       c=CT_COL[m0.cell_type], marker=TECH_MARK[m0.technology], s=45,
                       edgecolors="black", linewidths=0.4)
        ax.axhline(0, color="grey", lw=0.8, ls=":")
        ax.set_xticks(range(len(order)), [f"{d}\n{meta[meta.dataset == d].cell_type.iloc[0]}" for d in order], fontsize=7)
        r = summ.set_index("component").loc[ic]
        ax.set_ylabel(f"{ic} sample weight (positive = HPMC side)")
        ax.set_title(f"{ic}: eta² cell group {r.eta2_cell_group:.2f}, technology {r.eta2_technology:.2f}; "
                     f"separates within microarrays: {r.separates_microarray}, within RNA-seq: {r['separates_RNA-seq']}",
                     fontsize=9)
        hs = [plt.Line2D([], [], marker="s", ls="", color=CT_COL[c], label=c) for c in CT_COL] + \
             [plt.Line2D([], [], marker=TECH_MARK[t], ls="", color="white", markeredgecolor="black", label=t) for t in TECH_MARK]
        ax.legend(handles=hs, fontsize=7, ncol=6, loc="upper center", bbox_to_anchor=(0.5, -0.18), frameon=False)
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

        # top genes and marker check
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 7))
        s = S[ic].sort_values()
        top = pd.concat([s.head(15), s.tail(15)])
        a1.barh(range(len(top)), top.values, color=[COL_ENDO_SIDE] * 15 + [COL_HPMC_SIDE] * 15)
        a1.set_yticks(range(len(top)), top.index, fontsize=7); a1.axvline(0, color="black", lw=0.6)
        a1.set_title(f"{ic}: top 15 genes on each side\n(orange = HPMC side, blue = endothelium side)", fontsize=9)
        a1.set_xlabel("gene weight")
        mk = [g for g in MARKERS_HPMC + MARKERS_ENDO if g in S.index]
        pct = S[ic].rank(pct=True)
        a2.barh(range(len(mk)), [pct[g] * 100 for g in mk],
                color=[COL_HPMC_SIDE if g in MARKERS_HPMC else COL_ENDO_SIDE for g in mk])
        a2.set_yticks(range(len(mk)), mk, fontsize=8); a2.axvline(50, color="black", lw=0.6, ls=":")
        a2.set_xlim(0, 100); a2.set_xlabel("percentile of gene weight (100 = most HPMC-like)")
        miss = [g for g in MARKERS_HPMC + MARKERS_ENDO if g not in S.index]
        a2.set_title("Marker genes (orange = HPMC markers, blue = endothelial markers)"
                     + (f"\nnot among common genes: {', '.join(miss)}" if miss else ""), fontsize=9)
        fig.tight_layout(); pdf.savefig(fig); plt.close(fig)

print(f"\nDone: {OUT}/")

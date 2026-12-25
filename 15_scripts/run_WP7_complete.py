from pathlib import Path
import time
import hashlib
import itertools
import numpy as np
import pandas as pd

from scipy.spatial.distance import pdist, squareform
from scipy.cluster.hierarchy import linkage, dendrogram
from scipy.stats import rankdata, spearmanr, fisher_exact

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

START = time.time()
ROOT = Path.cwd()

OUT = ROOT / "11_statistics/WP7_integrative"
FIG = ROOT / "13_figures/WP7_integrative"

OUT.mkdir(parents=True, exist_ok=True)

for fmt in ["PDF", "SVG", "PNG"]:
    (FIG / fmt).mkdir(parents=True, exist_ok=True)

CLADES = ["1-a", "1-b", "2-a", "2-b", "3-a", "3-b"]

COLORS = dict(zip(
    CLADES,
    ["#4477AA", "#66CCEE", "#228833",
     "#CCBB44", "#EE6677", "#AA3377"]
))

COLORS["unassigned"] = "#888888"

SEED = 42
N_PERM = 9999
rng = np.random.default_rng(SEED)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white"
})

exports = []
figures = []

def save(df, name, index=False):
    p = OUT / (name + ".tsv")
    df.to_csv(p, sep="\t", index=index)
    exports.append(p)
    print("EXPORT:", p.name, "|", len(df), "rows")

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

def boolean(s):
    return s.astype(str).str.lower().isin(
        ["true", "1", "1.0", "yes"]
    )

def figure(name):
    plt.tight_layout()
    for fmt in ["PDF", "SVG", "PNG"]:
        plt.savefig(
            FIG / fmt / (name + "." + fmt.lower()),
            dpi=600,
            bbox_inches="tight"
        )
    plt.close()
    figures.append(name)
    print("FIGURE:", name)

def bh(p):
    p = np.asarray(p, dtype=float)
    q = np.full(len(p), np.nan)
    valid = np.flatnonzero(np.isfinite(p))

    if not len(valid):
        return q

    order = valid[np.argsort(p[valid])]
    m = len(order)

    v = p[order] * m / np.arange(1, m+1)
    v = np.minimum.accumulate(v[::-1])[::-1]

    q[order] = np.minimum(v, 1)
    return q

# ====================================================
# WP7.01 - INPUT VALIDATION
# ====================================================

print("="*70)
print("WP7.01 - INPUT VALIDATION")
print("="*70)

paths = {
    "metadata":
        ROOT / "08_functional_annotation/WP4_01_profiles/FUNC_genome_metadata.tsv",
    "pan":
        ROOT / "07_pangenome/final_exports/tables/PAN_final_presence_matrix.tsv",
    "cazy":
        ROOT / "10_puls/WP6_inputs/PUL_CAZyme_primary_evidence.tsv",
    "cazy_concordant":
        ROOT / "10_puls/WP6_inputs/PUL_CAZyme_concordant_evidence.tsv",
    "pul":
        ROOT / "10_puls/WP6_03_05_reconstruction/PUL_primary_candidate_loci.tsv",
    "substrates":
        ROOT / "10_puls/WP6_06_09_substrates/PUL_combined_substrate_signatures.tsv",
    "validation":
        ROOT / "10_puls/WP6_10_validation/VAL_signature_sensitivity_details.tsv",
    "ani":
        ROOT / "06_ani/matrix/ANI_symmetric_mean_matrix.tsv",
    "af":
        ROOT / "06_ani/matrix/AF_symmetric_min_matrix.tsv",
    "functional":
        ROOT / "08_functional_annotation/WP4_02_enrichment/ENR_targeted_genome_profiles.tsv",
    "cazy_tests":
        ROOT / "09_cazymes/WP5_04_08_analysis/CAZY_family_statistical_tests.tsv"
}

for key, p in paths.items():
    assert p.is_file(), f"Missing input: {p}"

hashes = {k: sha(p) for k,p in paths.items()}

meta = read(paths["metadata"])

assert len(meta) == 48
assert meta.genome_name.is_unique

for c in ["is_MAG", "pass_filtered", "pass_strict"]:
    meta[c] = boolean(meta[c])

meta = meta.set_index("genome_name", drop=False)
names = meta.index.tolist()

assert (meta.genome_size_Mbp > 0).all()
assert (meta.total_proteins > 0).all()

pan = pd.read_csv(
    paths["pan"], sep="\t", index_col=0
)

assert pan.shape == (9312,48)
assert set(pan.columns) == set(names)

pan = pan[names].T.astype(float)

assert np.isin(pan.values, [0,1]).all()

cazy = read(paths["cazy"])
conc = read(paths["cazy_concordant"])
pul = read(paths["pul"])
sub = read(paths["substrates"])
val = read(paths["validation"])

assert len(pul) == 144
assert pul.PUL_id.is_unique

assert cazy.protein_id.nunique() == 3688
assert conc.protein_id.nunique() == 3291

assert cazy.family.nunique() == 138

assert set(sub.PUL_id).issubset(set(pul.PUL_id))

print("PASS: INPUT VALIDATION")

# ====================================================
# WP7.02 - FEATURE MATRICES
# ====================================================

print("="*70)
print("WP7.02 - FEATURE MATRICES")
print("="*70)

def count_matrix(df, feature, identifier):
    return (
        df.groupby(["genome_name", feature])[identifier]
        .nunique()
        .unstack(fill_value=0)
        .reindex(names, fill_value=0)
        .astype(float)
    )

def density(mat):
    return mat.div(meta.genome_size_Mbp, axis=0)

cazy_count = count_matrix(
    cazy, "family", "protein_id"
)

conc_count = count_matrix(
    conc, "family", "protein_id"
).reindex(
    columns=cazy_count.columns,
    fill_value=0
)

deg = cazy[
    cazy.CAZyme_class.isin(["GH","PL","CE"])
]

deg_count = count_matrix(
    deg, "family", "protein_id"
)

sub = sub.drop(
    columns=["genome_name"], errors="ignore"
).merge(
    pul[["PUL_id","genome_name"]],
    on="PUL_id",
    validate="many_to_one"
)

sub_count = count_matrix(
    sub, "signature", "PUL_id"
)

val["expanded_screen"] = boolean(
    val.expanded_screen
)

expanded = count_matrix(
    val[val.expanded_screen],
    "signature", "PUL_id"
).reindex(
    columns=sub_count.columns,
    fill_value=0
)

pul_total = (
    pul.groupby("genome_name").PUL_id.nunique()
    .reindex(names, fill_value=0)
    .to_frame("PUL_total")
)

pul_sulf = (
    pul[pul.sulfatase_proteins > 0]
    .groupby("genome_name").PUL_id.nunique()
    .reindex(names, fill_value=0)
    .to_frame("PUL_sulfatase")
)

matrices = {
    "Pangenome_presence": pan,
    "CAZyme_presence": (cazy_count > 0).astype(float),
    "CAZyme_density": density(cazy_count),
    "CAZyme_concordant_density": density(conc_count),
    "Degradative_density": density(deg_count),
    "PUL_substrate_density": density(sub_count),
    "PUL_expanded_density": density(expanded)
}

for name, mat in matrices.items():
    assert mat.index.tolist() == names
    assert np.isfinite(mat.values).all()
    assert (mat.values >= 0).all()
    save(mat, "STAT_matrix_"+name, index=True)

integrated = pd.concat([
    meta[[
        "clade", "genome_type",
        "completeness", "redundancy",
        "genome_size_Mbp", "total_proteins"
    ]],
    density(cazy_count).add_prefix("CAZY_"),
    density(sub_count).add_prefix("SUB_"),
    density(pul_total),
    density(pul_sulf)
], axis=1)

save(integrated, "STAT_integrated_genome_profiles",
     index=True)

print("PASS: WP7.02")

# ====================================================
# WP7.03 - DATASETS AND ANI DEREPLICATION
# ====================================================

print("="*70)
print("WP7.03 - DATASETS AND ANI")
print("="*70)

datasets = {
    "Global48": names,
    "MAG41": meta.loc[
        meta.is_MAG & meta.clade.isin(CLADES)
    ].index.tolist(),
    "MAGfiltered36": meta.loc[
        meta.is_MAG & meta.pass_filtered
        & meta.clade.isin(CLADES)
    ].index.tolist(),
    "MAGstrict20": meta.loc[
        meta.is_MAG & meta.pass_strict
        & meta.clade.isin(CLADES)
    ].index.tolist(),
    "Assigned44": meta.loc[
        meta.clade.isin(CLADES)
    ].index.tolist()
}

assert len(datasets["MAG41"]) == 41
assert len(datasets["MAGfiltered36"]) == 36
assert len(datasets["MAGstrict20"]) == 20
assert len(datasets["Assigned44"]) == 44

def load_square(path):
    d = pd.read_csv(path, sep="\t", index_col=0)

    lookup = dict(zip(meta.genome_id, meta.genome_name))

    d = d.rename(index=lookup, columns=lookup)

    assert set(d.index) == set(names)
    assert set(d.columns) == set(names)

    d = d.loc[names,names].astype(float)

    assert np.isfinite(d.values).all()
    assert np.allclose(d.values,d.values.T)

    return d

ani = load_square(paths["ani"])
af = load_square(paths["af"])

# Greedy representative selection.
# Every removed genome must match a retained
# representative directly, not just transitively.

derep_rows = []

for threshold, af_threshold in [
    (99.0,80.0),
    (99.0,90.0),
    (99.5,80.0)
]:

    representatives = []

    for clade in CLADES:

        group = meta.loc[datasets["MAG41"]]
        group = group[group.clade == clade]

        group = group.sort_values(
            ["completeness","redundancy","genome_size_Mbp"],
            ascending=[False,True,False]
        )

        retained = []

        for genome in group.index:

            hits = [
                r for r in retained
                if ani.loc[genome,r] >= threshold
                and af.loc[genome,r] >= af_threshold
            ]

            if hits:
                rep = max(
                    hits,
                    key=lambda r: ani.loc[genome,r]
                )
            else:
                rep = genome
                retained.append(genome)

            derep_rows.append({
                "ANI_threshold": threshold,
                "AF_threshold": af_threshold,
                "clade": clade,
                "genome_name": genome,
                "representative": rep,
                "retained": genome == rep,
                "ANI_to_representative":
                    100 if genome == rep
                    else ani.loc[genome,rep],
                "AF_to_representative":
                    100 if genome == rep
                    else af.loc[genome,rep]
            })

        representatives.extend(retained)

    label = f"Derep_ANI{threshold}_AF{af_threshold}"
    datasets[label] = representatives

save(pd.DataFrame(derep_rows),
     "STAT_ANI_dereplication")

dataset_rows = []

for label, ids in datasets.items():

    for clade, n in meta.loc[ids].clade.value_counts().items():

        dataset_rows.append({
            "dataset": label,
            "clade": clade,
            "genomes": n,
            "dataset_total": len(ids)
        })

save(pd.DataFrame(dataset_rows),
     "STAT_dataset_inventory")

print(pd.DataFrame(dataset_rows).to_string(index=False))

print("PASS: WP7.03")

# ====================================================
# WP7.04 - DISTANCES AND PCOA
# ====================================================

print("="*70)
print("WP7.04 - DISTANCES AND PCOA")
print("="*70)

def distance(mat, metric):

    x = mat.to_numpy(dtype=float)

    d = squareform(pdist(x, metric=metric))

    # Bray-Curtis between two all-zero profiles
    # is defined here as zero dissimilarity.

    d = np.nan_to_num(d, nan=0.0)

    assert np.allclose(d,d.T)
    assert (d >= 0).all()

    return d

def gower(d):

    n = len(d)
    H = np.eye(n) - np.ones((n,n))/n

    return -0.5 * H @ (d**2) @ H

def pcoa(d):

    G = gower(d)

    eig, vec = np.linalg.eigh(G)

    order = np.argsort(eig)[::-1]
    eig = eig[order]
    vec = vec[:,order]

    tol = max(1.0,np.max(np.abs(eig)))*1e-10

    pos = eig > tol
    neg = eig < -tol

    xp = vec[:,pos]*np.sqrt(eig[pos])
    xn = vec[:,neg]*np.sqrt(-eig[neg])

    positive_sum = eig[pos].sum()

    explained = (
        eig[pos]/positive_sum*100
        if positive_sum > 0
        else np.array([])
    )

    negative_fraction = (
        np.abs(eig[neg]).sum()
        / np.abs(eig).sum()
        if np.abs(eig).sum() > 0
        else 0
    )

    return xp,xn,explained,negative_fraction

distances = {}
ordination_rows = []

for label, mat in matrices.items():

    metric = (
        "jaccard" if label.endswith("presence")
        else "braycurtis"
    )

    d = distance(mat,metric)
    distances[label] = d

    save(pd.DataFrame(
        d,index=names,columns=names
    ), "STAT_distance_"+label, index=True)

    xp,xn,explained,neg = pcoa(d)

    for i, genome in enumerate(names):

        ordination_rows.append({
            "matrix": label,
            "genome_name": genome,
            "clade": meta.loc[genome,"clade"],
            "PCo1": xp[i,0] if xp.shape[1] else 0,
            "PCo2": xp[i,1] if xp.shape[1]>1 else 0,
            "PCo1_positive_inertia_pct":
                explained[0] if len(explained) else 0,
            "PCo2_positive_inertia_pct":
                explained[1] if len(explained)>1 else 0,
            "negative_eigenvalue_fraction": neg
        })

ordination = pd.DataFrame(ordination_rows)

save(ordination,"STAT_PCoA_coordinates")

print("PASS: WP7.04")

# ====================================================
# WP7.05 - PERMANOVA AND PERMDISP
# ====================================================

print("="*70)
print("WP7.05 - MULTIVARIATE TESTS")
print("="*70)

def permanova(d, labels, permutations):

    n = len(labels)
    groups = np.unique(labels)
    k = len(groups)

    G = gower(d)
    total = np.trace(G)

    def stat(lab):

        between = 0.0

        for g in groups:

            ix = np.flatnonzero(lab == g)

            between += G[np.ix_(ix,ix)].sum()/len(ix)

        within = total-between

        if within <= 1e-12:
            return np.inf if between > 0 else np.nan, np.nan

        F = (between/(k-1))/(within/(n-k))
        R2 = between/total if total>0 else np.nan

        return F,R2

    F,R2 = stat(labels)

    if not np.isfinite(F):
        return F,R2,np.nan

    exceed = 0

    for lab in permutations:

        f,_ = stat(lab)
        exceed += f >= F-1e-12

    p = (exceed+1)/(len(permutations)+1)

    return F,R2,p

def permdisp(d, labels, permutations):

    xp,xn,_,neg = pcoa(d)
    groups = np.unique(labels)
    n = len(labels)
    k = len(groups)

    def stat(lab):

        z = np.zeros(n)

        for g in groups:

            ix = np.flatnonzero(lab == g)

            a = (
                (xp[ix]-xp[ix].mean(axis=0))**2
            ).sum(axis=1)

            b = (
                (xn[ix]-xn[ix].mean(axis=0))**2
            ).sum(axis=1)

            z[ix] = np.sqrt(np.maximum(a-b,0))

            # Small-group bias adjustment.
            z[ix] *= np.sqrt(len(ix)/(len(ix)-1))

        grand = z.mean()

        ssb = sum(
            (lab==g).sum()
            * (z[lab==g].mean()-grand)**2
            for g in groups
        )

        ssw = sum(
            ((z[lab==g]-z[lab==g].mean())**2).sum()
            for g in groups
        )

        if ssw <= 1e-12:
            return np.nan

        return (ssb/(k-1))/(ssw/(n-k))

    F = stat(labels)

    if not np.isfinite(F):
        return F,np.nan,neg

    null = np.array([stat(lab) for lab in permutations])
    valid = np.isfinite(null)

    p = (
        (1+np.sum(null[valid]>=F-1e-12))
        /(1+valid.sum())
    )

    return F,p,neg

multi = []

for dataset, ids in datasets.items():

    if dataset == "Global48":
        continue

    labels = meta.loc[ids,"clade"].to_numpy()

    counts = pd.Series(labels).value_counts()

    if len(counts)<2 or len(ids)<=len(counts):
        continue

    idx = [names.index(g) for g in ids]

    permutations = np.array([
        rng.permutation(labels)
        for _ in range(N_PERM)
    ])

    for label, full_d in distances.items():

        d = full_d[np.ix_(idx,idx)]

        F,R2,p = permanova(
            d,labels,permutations
        )

        if counts.min() >= 2:

            Fd,pdsp,neg = permdisp(
                d,labels,permutations
            )

        else:

            Fd,pdsp,neg = np.nan,np.nan,np.nan

        multi.append({
            "dataset":dataset,
            "matrix":label,
            "genomes":len(ids),
            "clades":len(counts),
            "minimum_clade_size":counts.min(),
            "PERMANOVA_F":F,
            "PERMANOVA_R2":R2,
            "PERMANOVA_p":p,
            "PERMDISP_F":Fd,
            "PERMDISP_p":pdsp,
            "negative_eigenvalue_fraction":neg,
            "permutations":N_PERM
        })

        print(
            dataset,label,
            "R2=",round(R2,4),
            "p=",p,
            "dispersion_p=",pdsp,
            flush=True
        )

multi = pd.DataFrame(multi)

multi["PERMANOVA_q"] = (
    multi.groupby("dataset").PERMANOVA_p
    .transform(bh)
)

multi["PERMDISP_q"] = (
    multi.groupby("dataset").PERMDISP_p
    .transform(bh)
)

save(multi,"STAT_multivariate_tests")

print("PASS: WP7.05")

# ====================================================
# WP7.06 - TIE-AWARE PERMUTATION TESTS
# ====================================================

print("="*70)
print("WP7.06 - UNIVARIATE TESTS")
print("="*70)

univariate = []

test_matrices = {
    "CAZyme_primary":density(cazy_count),
    "CAZyme_concordant":density(conc_count),
    "PUL_substrate":density(sub_count),
    "PUL_total":density(pul_total),
    "PUL_sulfatase":density(pul_sulf)
}

for dataset, ids in datasets.items():

    if dataset == "Global48":
        continue

    labels = meta.loc[ids,"clade"].to_numpy()

    for clade in CLADES:

        mask = labels == clade
        n1 = int(mask.sum())
        n2 = len(ids)-n1

        if min(n1,n2)<2:
            continue

        # Shared permutation masks for all features.
        P = np.zeros((N_PERM,len(ids)),dtype=float)

        for i in range(N_PERM):
            P[i,rng.choice(
                len(ids),n1,replace=False
            )] = 1

        for block,mat in test_matrices.items():

            X = mat.loc[ids].to_numpy(dtype=float)

            R = rankdata(X,axis=0)

            observed = R[mask].sum(axis=0)

            expected = n1*(len(ids)+1)/2

            null = P @ R

            p = (
                1+(
                    np.abs(null-expected)
                    >= np.abs(observed-expected)-1e-12
                ).sum(axis=0)
            )/(N_PERM+1)

            U = observed-n1*(n1+1)/2
            delta = 2*U/(n1*n2)-1

            for j,feature in enumerate(mat.columns):

                x = X[mask,j]
                y = X[~mask,j]

                a = int((x>0).sum())
                b = int((y>0).sum())

                if a+b < 2:
                    continue

                _,pf = fisher_exact([
                    [a,n1-a],
                    [b,n2-b]
                ])

                univariate.append({
                    "dataset":dataset,
                    "block":block,
                    "clade":clade,
                    "feature":feature,
                    "n_clade":n1,
                    "n_other":n2,
                    "present_clade":a,
                    "present_other":b,
                    "mean_density_clade":x.mean(),
                    "mean_density_other":y.mean(),
                    "density_difference":x.mean()-y.mean(),
                    "prevalence_difference":a/n1-b/n2,
                    "cliff_delta":delta[j],
                    "p_permutation":p[j],
                    "p_fisher":pf
                })

uni = pd.DataFrame(univariate)

uni["q_permutation"] = (
    uni.groupby(["dataset","block"])
    .p_permutation.transform(bh)
)

uni["q_fisher"] = (
    uni.groupby(["dataset","block"])
    .p_fisher.transform(bh)
)

uni["density_enriched"] = (
    (uni.q_permutation<0.05)
    & (uni.cliff_delta>0)
    & (uni.density_difference>0)
)

uni["prevalence_enriched"] = (
    (uni.q_fisher<0.05)
    & (uni.prevalence_difference>0)
)

save(uni,"STAT_univariate_permutation_tests")

primary = uni[
    (uni.dataset=="MAG41")
    & (
        uni.density_enriched
        | uni.prevalence_enriched
    )
].copy()

save(primary,"STAT_primary_enriched_features")

print("Primary enriched contrasts:",len(primary))

# Compare previous asymptotic CAZyme tests
# with the new permutation-based results.

old = read(paths["cazy_tests"])

old = old[
    (old.dataset=="MAG41")
    if "MAG41" in set(old.dataset)
    else (old.dataset=="MAG_41")
].copy()

old = old.rename(columns={
    "q_mannwhitney":"previous_q_MW"
})

if "evidence" in old.columns:
    print("Previous evidence labels:",
          old.evidence.unique())

new = uni[
    (uni.dataset=="MAG41")
    & (uni.block=="CAZyme_primary")
]

comparison = old.merge(
    new[[
        "clade","feature","q_permutation",
        "cliff_delta","density_enriched"
    ]],
    on=["clade","feature"],
    how="inner",
    suffixes=("_previous","_permutation")
)

save(comparison,"STAT_previous_test_comparison")

print("PASS: WP7.06")

# ====================================================
# WP7.07 - GENETIC DISTANCE SENSITIVITY
# ====================================================

print("="*70)
print("WP7.07 - GENETIC DISTANCE SENSITIVITY")
print("="*70)

# Descriptive association with ANI distance.
# Pairwise observations are not independent.
# No ordinary Spearman p-value is reported.

ids = datasets["MAG41"]
idx = [names.index(g) for g in ids]

genetic = 1-ani.loc[ids,ids].to_numpy()/100

tri = np.triu_indices(len(ids),k=1)

genetic_rows = []

for label,full_d in distances.items():

    d = full_d[np.ix_(idx,idx)]

    rho = spearmanr(
        genetic[tri],d[tri]
    ).statistic

    genetic_rows.append({
        "matrix":label,
        "genomes":len(ids),
        "pairs":len(tri[0]),
        "spearman_rho_descriptive":rho,
        "independent_pairs":False
    })

save(pd.DataFrame(genetic_rows),
     "STAT_genetic_functional_distance")

print("PASS: WP7.07")

# ====================================================
# WP7.08 - ROBUSTNESS
# ====================================================

print("="*70)
print("WP7.08 - ROBUSTNESS")
print("="*70)

keys = primary[[
    "block","clade","feature"
]].drop_duplicates()

robust = uni.merge(
    keys,
    on=["block","clade","feature"],
    how="inner"
)

save(robust,"STAT_enrichment_robustness")

quality = []

for block,mat in test_matrices.items():

    total = mat.loc[ids].sum(axis=1)

    for variable in [
        "completeness","redundancy","genome_size_Mbp"
    ]:

        rho = spearmanr(
            total,
            meta.loc[ids,variable]
        ).statistic

        quality.append({
            "block":block,
            "variable":variable,
            "spearman_rho_descriptive":rho,
            "genomes":len(ids)
        })

save(pd.DataFrame(quality),
     "STAT_quality_associations")

print("PASS: WP7.08")

# ====================================================
# WP7.09 - FIGURES
# ====================================================

print("="*70)
print("WP7.09 - FIGURES AND AUDIT")
print("="*70)

# F01-F04: PCoA restricted to the primary MAG dataset.

for i,label in enumerate([
    "Pangenome_presence",
    "CAZyme_density",
    "Degradative_density",
    "PUL_substrate_density"
],start=1):

    d = distances[label][np.ix_(idx,idx)]

    xp,xn,explained,neg = pcoa(d)

    plt.figure(figsize=(7,6))

    x = xp[:,0] if xp.shape[1] else np.zeros(len(ids))
    y = xp[:,1] if xp.shape[1]>1 else np.zeros(len(ids))

    labs = meta.loc[ids,"clade"].to_numpy()

    for clade in CLADES:

        m = labs==clade

        plt.scatter(
            x[m],y[m],
            label=clade,
            color=COLORS[clade],
            s=65,
            edgecolor="black",
            linewidth=0.4
        )

    e1 = explained[0] if len(explained) else 0
    e2 = explained[1] if len(explained)>1 else 0

    plt.xlabel(f"PCo1 ({e1:.1f}% positive inertia)")
    plt.ylabel(f"PCo2 ({e2:.1f}% positive inertia)")
    plt.title(label.replace("_"," "))
    plt.legend(title="Clade",ncol=2)

    figure(f"WP7_F{i:02d}_PCoA_{label}")

# F05: CAZyme hierarchical clustering.

d = distances["CAZyme_density"][np.ix_(idx,idx)]

Z = linkage(
    squareform(d,checks=False),
    method="average"
)

plt.figure(figsize=(15,6))

dendrogram(
    Z,
    labels=[
        meta.loc[g,"clade"]+" | "+g
        for g in ids
    ],
    leaf_rotation=90,
    leaf_font_size=7
)

plt.ylabel("Bray-Curtis dissimilarity")

figure("WP7_F05_CAZyme_clustering")

# F06: PERMANOVA effect sizes.

d = multi[multi.dataset=="MAG41"]

plt.figure(figsize=(9,5))

plt.barh(
    d.matrix.str.replace("_"," "),
    d.PERMANOVA_R2,
    color="#4477AA"
)

plt.xlabel("PERMANOVA R²")
plt.xlim(0,1)

figure("WP7_F06_multivariate_effect_sizes")

# F07: Robustness of multivariate effects.

m = multi.pivot(
    index="matrix",
    columns="dataset",
    values="PERMANOVA_R2"
)

fig,ax = plt.subplots(figsize=(12,6))

im = ax.imshow(
    m.values,cmap="YlGnBu",
    vmin=0,vmax=1,aspect="auto"
)

ax.set_xticks(range(len(m.columns)))
ax.set_xticklabels(
    m.columns,rotation=55,ha="right"
)

ax.set_yticks(range(len(m.index)))
ax.set_yticklabels(m.index)

for i in range(len(m.index)):
    for j in range(len(m.columns)):

        v = m.iloc[i,j]

        if pd.notna(v):
            ax.text(
                j,i,f"{v:.2f}",
                ha="center",va="center",
                color="white" if v>0.6 else "black"
            )

fig.colorbar(im,ax=ax,label="PERMANOVA R²")

figure("WP7_F07_multivariate_robustness")

# F08: Primary CAZyme effect sizes.

d = primary[
    primary.block=="CAZyme_primary"
].copy()

if len(d):

    d["strength"] = d.cliff_delta.abs()

    d = d.sort_values(
        "strength",ascending=False
    ).head(30).sort_values("cliff_delta")

    plt.figure(figsize=(9,10))

    plt.barh(
        d.clade+" | "+d.feature,
        d.cliff_delta,
        color=[COLORS[c] for c in d.clade]
    )

    plt.xlabel("Cliff's delta")
    plt.xlim(-1,1)

    figure("WP7_F08_CAZyme_effect_sizes")

# F09: Genetic vs functional distance.

plt.figure(figsize=(7,6))

d = distances["CAZyme_density"][np.ix_(idx,idx)]

plt.scatter(
    genetic[tri],d[tri],
    alpha=0.4,s=18,color="#4477AA"
)

plt.xlabel("1 - ANI / 100")
plt.ylabel("CAZyme Bray-Curtis dissimilarity")

figure("WP7_F09_genetic_functional_distance")

# F10: CAZyme density heatmap.

d = density(cazy_count).loc[ids]

top = d.var().sort_values(
    ascending=False
).head(30).index

d = d[top]

order = meta.loc[ids].sort_values(
    ["clade","completeness"],
    ascending=[True,False]
).index

d = d.loc[order]

fig,ax = plt.subplots(figsize=(12,11))

im = ax.imshow(
    d.values,cmap="YlGnBu",aspect="auto"
)

ax.set_xticks(range(len(top)))
ax.set_xticklabels(top,rotation=90)

ax.set_yticks(range(len(order)))
ax.set_yticklabels([
    meta.loc[g,"clade"]+" | "+g
    for g in order
],fontsize=6)

fig.colorbar(im,ax=ax,label="Proteins per Mbp")

figure("WP7_F10_CAZyme_density_heatmap")

# Final integrity check.

for key,path in paths.items():
    assert sha(path)==hashes[key]

save(pd.DataFrame([
    {
        "input":key,
        "path":str(path),
        "sha256":hashes[key]
    }
    for key,path in paths.items()
]),"STAT_input_manifest")

audit = pd.DataFrame([
    ("Genomes",len(meta)),
    ("Primary_MAGs",len(datasets["MAG41"])),
    ("Feature_matrices",len(matrices)),
    ("Datasets",len(datasets)),
    ("Permutations",N_PERM),
    ("Random_seed",SEED),
    ("Multivariate_tests",len(multi)),
    ("Univariate_contrasts",len(uni)),
    ("Primary_enriched_contrasts",len(primary)),
    ("Figures",len(figures)),
    ("Figure_files",len(figures)*3),
    ("ANI_dereplication","PERFORMED"),
    ("Tie_aware_permutation_tests","PERFORMED"),
    ("Formal_phylogenetic_correction","NOT_PERFORMED"),
    ("Permutation_exchangeability","ASSUMPTION_LIMITED"),
    ("Visual_inspection","PENDING"),
    ("Input_integrity","PASS")
],columns=["metric","value"])

save(audit,"STAT_WP7_final_audit")

print("="*70)
print("PRIMARY MULTIVARIATE RESULTS")
print("="*70)

print(
    multi[multi.dataset=="MAG41"]
    .to_string(index=False)
)

print("="*70)
print("FINAL AUDIT")
print("="*70)

print(audit.to_string(index=False))

print("TSV exports:",len(exports))
print("Execution seconds:",round(time.time()-START,2))

print("PASS: WP7 COMPLETE")


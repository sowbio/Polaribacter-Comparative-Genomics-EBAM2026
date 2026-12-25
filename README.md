# Comparative genomics of *Polaribacter*: investigating potential glycan niche differentiation across six clades

**An independent reanalysis of 48 marine bacterial genomes — EBAME 2026**  
**Ousmane SOW** · MSc in Fundamental and Applied Microbiology · Université de Bretagne Occidentale (France)

## Project overview

During spring phytoplankton blooms, marine heterotrophic bacteria encounter a changing mixture of algal polysaccharides. Members of the genus *Polaribacter* (Bacteroidota) are well equipped to process this material, but the presence of a carbohydrate-active enzyme does not necessarily mean that a bacterium can access or use a particular polysaccharide. The genomic context of that enzyme, especially its association with SusC/SusD-like transport systems, also matters.

I developed this comparative-genomics project to examine whether six previously described *Polaribacter* clades differ in their gene repertoires, carbohydrate-active enzymes (CAZymes) and candidate polysaccharide utilization loci (PULs). I also wanted to test how strongly those patterns hold up when I account for genome incompleteness, fragmentation, closely related genomes and the criteria used to reconstruct PULs.

The starting point was the publicly available genomic dataset associated with **Avcı et al. (2020)**. The six clade labels come from that study; I did not discover them de novo. My contribution was to reprocess the genome set and carry out a connected series of quality-control, phylogenomic, ANI, pangenomic, functional, CAZyme, PUL, statistical and structural analyses. I did **not** perform the original study's CARD-FISH, in situ metaproteomic or ecological time-series experiments.

**Main question:** To what extent do the genomic and PUL repertoires of these six clades support distinct, potentially overlapping capacities for algal-polysaccharide utilization?

## Dataset and analysis design

I started with **48 publicly available genomes**: **41 metagenome-assembled genomes (MAGs)** from ENA project [PRJEB28156](https://www.ebi.ac.uk/ena/browser/view/PRJEB28156), plus **seven isolate genomes**. The principal between-clade functional comparisons were based on the 41 MAGs.

| Reference clade | MAGs in the main comparisons | Additional isolates in the dataset |
|---|---:|---:|
| 1-a | 9 | 0 |
| 1-b | 5 | 0 |
| 2-a | 11 | 0 |
| 2-b | 4 | 0 |
| 3-a | 6 | 3 |
| 3-b | 6 | 0 |
| Not assigned in the working classification | 0 | 4 |
| **Total** | **41** | **7** |

To check the sensitivity of the conclusions, I considered the complete set of 48 genomes, quality-filtered sets of 43 and 27 genomes, the 41 MAGs and their filtered subsets of 36 and 20 MAGs, and a set of 44 genomes assigned to a clade. I also used ANI-based dereplicated sets. These datasets serve different purposes and should not be treated as independent biological replicates.

## Workflow: from genomes to biological interpretation

### WP1 — Genome acquisition, preparation and quality assessment

I downloaded and organized the genome assemblies, checked file integrity and compiled assembly and quality metrics, including genome length, number of contigs, N50, estimated completeness, redundancy and taxonomic assignments. The goal was to identify genomes likely to bias gene absence and locus reconstruction.

Across the 48 genomes, **mean estimated completeness was 87.53%**, with a minimum of **49.30%**. **Five genomes** failed the first quality filter. Rather than discard all lower-quality assemblies at the outset, I retained several well-defined subsets for sensitivity analyses later in the workflow.

**Outputs:** genome metadata, assembly-quality tables and quality-control plots in `00_metadata/`, `04_quality_control/` and `13_figures/WP1_QC/`.

### WP2 — Phylogenomics, genome similarity and dereplication

I selected conserved single-copy marker genes, aligned and concatenated two marker sets (**32** and **16** markers), and inferred maximum-likelihood phylogenies using **IQ-TREE 2**. I then compared the resulting tree groupings with the published clade labels, rather than using those labels to force the tree structure. In parallel, I examined pairwise average nucleotide identity (ANI) and aligned fraction (AF) to detect very similar genomes and build dereplicated comparison sets.

Both trees contained 48 genome tips and recovered the six reference groups, with reported clade support between **99.8 and 100/100**. Their normalized Robinson–Foulds distance was **0.40**, indicating differences in internal branching despite agreement on the main groups. This supports the consistency of the reference clades, **not an independent discovery of six new clades**.

**Outputs:** `05_phylogenomics/`, `06_ani/`, `13_figures/WP2_phylogenomics/` and `13_figures/WP2_ANI/`.

### WP3 — Global and clade-level pangenomes

Using **anvi'o v9**, I compared predicted protein sequences with **DIAMOND** and clustered homologous genes using **MCL** (minbit **0.5**; inflation **2**). I classified gene clusters by their prevalence, reconstructed six additional clade-specific pangenomes, and examined the sensitivity of the core genome to dataset composition. I also used rarefaction analyses with **1,000 permutations** and fitted Heaps' law.

The 48 genomes contained **106,541 predicted proteins**, of which **106,539** were assigned to **9,312 gene clusters**. The global pangenome included **270 strict-core clusters**, with **76 single-copy core clusters**. The remaining categories comprised **598 exclusive soft-core**, **2,176 shell**, **2,158 exclusive cloud** and **4,110 genome-specific clusters**.

The strict core increased from **270 clusters** in the full 48-genome set to **415** in the 43-genome set and **916** in the 27-genome strict subset. This difference is important: both genome quality and sample composition affect estimates of the shared gene repertoire. A fitted **Heaps' alpha of 0.585** was consistent with an open pangenome for the sampled genomes.

| Clade | Clade pangenome (clusters) | Clade core (clusters) |
|---|---:|---:|
| 1-a | 3,134 | 762 |
| 1-b | 2,213 | 1,411 |
| 2-a | 2,390 | 1,258 |
| 2-b | 2,020 | 1,688 |
| 3-a | 2,945 | 2,301 |
| 3-b | 2,612 | 1,382 |

**Note:** the clade 3-a pangenome includes three isolates in addition to its six MAGs. Core sizes are calculated on different clade populations and cannot be interpreted as a direct ranking of evolutionary conservation.

**Outputs:** `07_pangenome/` and the WP3 figure groups in `13_figures/`.

### WP4 — Functional annotation and enrichment

I linked protein- and gene-cluster-level results to **COG24** and **KOfam/KEGG** annotations, assembled genome and clade functional profiles, and compared functional categories across the MAG clades. I used Fisher's exact tests and rank-based comparisons, correcting for multiple testing with the false-discovery-rate procedure.

The functional annotation tables contained **342,172 annotation records**, and **83,834 proteins** received a COG or KOfam annotation. The analysis covered **22,056 functional contrasts per testing approach**, including **2,431 FDR-selected candidates**. These associations point to functional differences worth investigating; they do not establish that the encoded functions are expressed or active during blooms.

**Outputs:** `08_functional_annotation/` and `13_figures/WP4_*/`.

### WP5 — CAZyme repertoire analysis

I screened the predicted proteins with **dbCAN HMM** and **dbCAN-sub** profiles. I distinguished glycoside hydrolases (GH), polysaccharide lyases (PL) and carbohydrate esterases (CE) from other CAZyme classes, summarized family richness and density per megabase, and linked CAZyme annotations to pangenomic gene clusters. **The DIAMOND step of the full dbCAN pipeline was not run**; annotations should therefore be interpreted in the context of the HMM-based workflow used here.

I identified **3,688 primary CAZyme-annotated proteins** distributed among **138 families**. Of these, **3,291** had concordant annotations, while **2,156** belonged to the GH/PL/CE degradative classes. I linked **486 pangenome clusters** to CAZymes, including **46 clusters** meeting the robustness criteria, and detected **84 enriched family contrasts** in the primary analysis.

| Clade | Mean primary CAZyme density (proteins/Mbp) |
|---|---:|
| 1-a | 31.47 |
| 1-b | 29.82 |
| 2-a | 26.53 |
| 2-b | 28.42 |
| 3-a | 32.20 |
| 3-b | 38.01 |

The highest mean CAZyme density occurred in clade **3-b**; this is a density normalized by assembly size, not necessarily the greatest absolute number of enzymes or the highest measured degradation rate. The six-clade means are calculated from the **41 MAGs**.

**Outputs:** `09_cazymes/` and `13_figures/WP5_CAZymes/`.

### WP6 — Candidate PUL reconstruction and substrate signatures

I investigated **SusC/SusD-like pairs** and their surrounding genes, integrating predicted transporters, CAZyme families and sulfatases. I compared gene neighborhoods within windows of **±5, ±10, ±15 and ±20 genes**. I then used explicit family-combination rules to assign exploratory labels such as *laminarin-like*, *xylan-like* and *alginate-like* to candidate loci. The suffix **“-like”** is deliberate: these are genomic signatures, not experimentally validated substrate specificities.

From **256 initial SusC/SusD candidate pairs**, I retained **144 candidate PULs**. **63** had one combined substrate signature, **23** had multiple signatures and **58** could not be assigned by my rules: in total, **86** had at least one predicted signature. **Twenty** loci were associated with sulfatases.

Selected signature frequencies across the 41 MAGs illustrate both differences and overlap:

| Clade | Examples of detected signatures in MAGs |
|---|---|
| 1-a (n=9) | Laminarin-like **5/9**; xylan-like **4/9**; alginate-like **5/9**; alpha-mannan-like **5/9** |
| 1-b (n=5) | Laminarin-like **4/5**; xylan-like **3/5**; beta-1,3-glucan-like **4/5** |
| 2-a (n=11) | Alpha-glucan-like **4/11**; strict laminarin-like **0/11** |
| 2-b (n=4) | Alginate-like **2/4**; alpha-glucan-like **1/4** |
| 3-a (n=6) | Laminarin-like **6/6**; alpha-glucan-like **6/6**; beta-1,3-glucan-like **6/6** |
| 3-b (n=6) | Laminarin-like **3/6**; xylan-like **3/6**; sulfated-glycan potential **5/6** |

These categories are **not mutually exclusive**. A zero indicates that a signature was **not detected under the specified rules**; it cannot be taken as proof that the genome lacks the ability to process that substrate.

**Outputs:** `10_puls/`, `13_figures/WP6_PUL_reconstruction/`, `13_figures/WP6_substrate_analysis/` and `13_figures/WP6_validation/`.

### WP7 — Multivariate comparisons and robustness

I compared gene-cluster, CAZyme and PUL profiles using **principal coordinates analysis (PCoA)** and **PERMANOVA** with **9,999 permutations**. I also ran **PERMDISP**, since significant group differences may reflect dispersion as well as shifts between group centroids. I repeated the comparisons using quality-filtered and ANI-dereplicated genome sets, including **ANI ≥99%** with **AF ≥80%** or **≥90%**.

For the 41 MAGs, the main PERMANOVA results were:

| Profile | PERMANOVA R² | p-value |
|---|---:|---:|
| Pangenome gene-cluster presence | **0.7808** | 0.0001 |
| CAZyme presence | **0.6850** | 0.0001 |
| CAZyme density | **0.7078** | 0.0001 |
| Degradative CAZyme density | **0.7095** | 0.0001 |
| Main PUL substrate signatures | **0.3706** | 0.0001 |
| Expanded PUL substrate signatures | **0.5497** | 0.0001 |

These results suggest stronger clade-associated structure in the overall gene repertoire and CAZyme profiles than in the main PUL signatures. However, **PERMDISP was also significant** for several profiles (pangenome **p=0.0021**; CAZyme density **p=0.0001**; PULs **p=0.019**). After dereplication at ANI ≥99% and AF ≥80%, the main PUL association was **no longer significant** (**R²=0.3062; p=0.0897**).

An additional annotation check found explicit agreement between the exploratory rules and dbCAN-sub for **22 of 112** evaluated signature associations. This is a comparison between annotation approaches, **not a measured accuracy rate against experimental ground truth**.

**Outputs:** `11_statistics/`, `EBAM_figure_inputs/` and `13_figures/WP7_integrative/`.

### WP8 — Targeted structural validation

Finally, I inspected selected PUL neighborhoods in clades **2-a, 3-a and 3-b** to test whether an apparently absent signature could result from a narrow search window or an interrupted assembly.

**Clade 2-a:** The strict laminarin-like rule detected **0/11 MAGs**, even though **GH3 and GH16** occurred in **11/11**, **GH17 and GH30** in **10/11**, and **CBM4** in **11/11**. Extending neighborhoods to **±15 genes** revealed related architectures in five closely related MAGs, including **CBM4, CBM103, GH158, GH149, GH17 and GH30**. Four loci retained **32/32 compared homologous positions**; the fifth was truncated. None of three tested inter-contig junctions could be physically confirmed from the available evidence. I therefore treated these as supported *homologies*, not fully reconstructed continuous PULs.

**Clade 3-a:** Two of **27** MAG SusC/SusD neighborhoods combined **GH92, GH99 and a sulfatase**. These targeted associations are different from the primary rule-based substrate assignments.

**Clade 3-b:** Two of **26** neighborhoods combined **GH10, GH3 and a sulfatase**. At the ±15-gene scale, **18/27** neighborhoods in 3-a and **25/26** in 3-b were truncated, highlighting the impact of fragmented assemblies. The six 3-a MAGs also collapsed into a single ANI group at the stringent 99% ANI / 90% AF threshold, which limits the independence of their apparent agreement.

These checks changed my interpretation of negative PUL calls: missing a rule-defined signature is not equivalent to demonstrating biological absence.

**Outputs:** `14_wp8_reference_validation/` and `16_rapport_final/`.

## Main figures

The six panels below summarize the main stages of the analysis. Detailed per-work-package plots are available under [`13_figures/`](13_figures/) and in the [complete figure gallery](FIGURES.md).

### Figure 1 — Pangenome and phylogenomics

![Pangenome and phylogenomics](16_rapport_final/MES_6_FIGURES/01_PANGENOME_PHYLOGENIE.png)

### Figure 2 — CAZyme repertoire differentiation

![CAZyme repertoires](16_rapport_final/MES_6_FIGURES/02_CAZYMES.png)

### Figure 3 — Candidate PULs and substrate signatures

![PUL and substrate signatures](16_rapport_final/MES_6_FIGURES/03_PUL_SUBSTRATS.png)

### Figure 4 — Candidate PUL gene architectures

![PUL gene architectures](16_rapport_final/MES_6_FIGURES/04_ARCHITECTURES.png)

### Figure 5 — Statistical robustness and sensitivity

![Robustness analyses](16_rapport_final/MES_6_FIGURES/05_ROBUSTESSE.png)

### Figure 6 — Comparative synteny and structural checks

![Comparative synteny](16_rapport_final/MES_6_FIGURES/06_SYNTENIES.png)

## What I conclude from this analysis

The six reference clades show reproducible differences in their **gene content** and **predicted CAZyme repertoires**. Candidate PUL neighborhoods provide additional, but less stable, evidence for partly differentiated glycan-acquisition strategies. Their signatures overlap across clades, and some apparent absences change when I extend the genomic windows or inspect fragmented contigs. Removing very similar genomes also weakens certain between-clade PUL associations.

My interpretation is therefore **potential and partial glycan niche differentiation**, rather than a claim that each clade has a unique, experimentally demonstrated substrate. Testing that stronger claim would require substrate-dependent growth and enzyme assays, gene-expression or proteomic evidence, and ecological time-series measurements. Those experiments belong to future work, not to this reanalysis.

## Repository structure and reproducibility

This repository follows the project chronology rather than hiding the intermediate steps:

```text
00_metadata/                 Genome metadata and sample definitions
01_raw_genomes/              Original genome files included in the repository copy
02_clean_genomes/            Preprocessed assemblies
04_quality_control/          Genome quality analyses
05_phylogenomics/             Marker-based phylogenies and alignments
06_ani/                      ANI and alignment-fraction analyses
07_pangenome/                Global and clade-specific pangenomes
08_functional_annotation/    COG, KOfam/KEGG and enrichment results
09_cazymes/                  dbCAN-HMM and dbCAN-sub analyses
10_puls/                     SusC/SusD neighborhoods and substrate signatures
11_statistics/               PCoA, PERMANOVA, PERMDISP and robustness
13_figures/                  Full work-package figure collection
14_wp8_reference_validation/ Targeted synteny and validation
15_scripts/                  Python and shell scripts
16_rapport_final/            Mini-article figures and assembled panels
EBAM_figure_inputs/          Source tables for selected figures
```

The code and processed outputs document the computational work, but this is **not yet a fully portable one-command workflow**. Several scripts refer to local paths, and large reference databases, anvi'o SQLite databases, and selected intermediate files are intentionally excluded from Git. Before rerunning an analysis, check the script inputs, environment, database versions and path assumptions. The presence of an output table or figure does not by itself prove a clean rerun from raw data.

### Software used

**Ubuntu/WSL2, anvi'o v9, Python, Bash, DIAMOND, MCL, IQ-TREE 2, HMMER, dbCAN HMM/dbCAN-sub, COG24 and KOfam/KEGG.** The exact package versions and installation commands should be taken from the relevant local environments before claiming environment-level reproducibility.

## Scope and limitations

- MAG incompleteness and contig fragmentation can inflate apparent gene or PUL absence.
- Highly similar MAGs are not independent evolutionary observations.
- Differences in multivariate dispersion complicate a centroid-only interpretation of PERMANOVA.
- CAZyme family membership and proximity to SusC/SusD do not establish a unique substrate or in vivo activity.
- The six clades are defined by the reference study; my phylogenies test their coherence rather than discover them from scratch.
- The ecological abundance measurements, CARD-FISH and in situ metaproteomics of Avcı *et al.* were **not** generated in this project.

## References and data provenance

1. Avcı, B. *et al.* (2020). Polysaccharide niche partitioning of distinct *Polaribacter* clades during North Sea spring algal blooms. *The ISME Journal*, **14**, 1369–1383. https://doi.org/10.1038/s41396-020-0601-y
2. Minh, B. Q. *et al.* (2020). IQ-TREE 2: New models and efficient methods for phylogenetic inference in the genomic era. *Molecular Biology and Evolution*, **37**, 1530–1534. https://doi.org/10.1093/molbev/msaa015
3. Eren, A. M. *et al.* (2015). Anvi'o: an advanced analysis and visualization platform for 'omics data. *PeerJ*, **3**, e1319. https://doi.org/10.7717/peerj.1319
4. Zheng, J. *et al.* (2023). dbCAN3: automated carbohydrate-active enzyme and substrate annotation. *Nucleic Acids Research*, **51**, W115–W121. https://doi.org/10.1093/nar/gkad328
5. Anderson, M. J. (2001). A new method for non-parametric multivariate analysis of variance. *Austral Ecology*, **26**, 32–46.
6. Anderson, M. J. (2006). Distance-based tests for homogeneity of multivariate dispersions. *Biometrics*, **62**, 245–253.

**Data source:** [ENA PRJEB28156](https://www.ebi.ac.uk/ena/browser/view/PRJEB28156) and the isolate genome sources documented in the project metadata. The starting sequences and reference clade assignments are attributed to their original providers. Redistribution of downloaded genomes and third-party annotations must respect their applicable terms.

---

**Author:** [Ousmane SOW](https://github.com/sowbio)  
**Context:** EBAME 2026, MSc Fundamental and Applied Microbiology, Université de Bretagne Occidentale, France.

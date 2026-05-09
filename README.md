---
task_name: lupus_nichenet_multiome
---

# Lupus Multiome NicheNet — Algorithm Specification

A specification for an ATAC-aware extension of NicheNet that produces the
full five-link sender-to-receiver regulatory chain from paired single-cell
RNA + ATAC data, demonstrated on a lupus nephritis multiome dataset.

---

## 1. Inputs

### 1.1 Dataset

Paired single-cell multiome stored in two AnnData objects with shared
`obs_names`:

```python
data_dir = "./data/verify"
rna  = ad.read_h5ad(data_dir / "RNA.h5ad")          # paired RNA, log-normalised values in .X
atac = ad.read_h5ad(data_dir / "ATAC.h5ad")         # paired ATAC, var_names formatted "chr-start-end"
degs = pd.read_csv(data_dir / "lupus_path2_DEGs.tsv", sep="\t")["gene"].tolist()
rna  = rna[rna.obs["sample"] == "lupus"].copy()     # restrict to the disease condition
```

Cell-type labels (`rna.obs["celltype"]`):

| Role     | Cell types                              |
| -------- | --------------------------------------- |
| Receiver | `PT_VCAM1`                              |
| Senders  | `MyoFIB`, `Mac_M2`, `Mac_ITGAX`, `CD8T` |

Auxiliary genome-scale resources, available on disk under the demo root:

| Variable    | Path                          | Description                        |
| ----------- | ----------------------------- | ---------------------------------- |
| `GENOME_FA` | `data/genome/genome.fa`       | hg38 FASTA, with `.fai` index      |
| `TSS_BED`   | `data/genome/tss_hg38.bed`    | Per-gene TSS records (38,584 rows) |
| `HGNC_TFS`  | `data/priors/hs_hgnc_tfs.txt` | 1,839 curated human TFs (pySCENIC) |

### 1.2 Existing baseline algorithm

`nichenetr-python` — the Python port of the canonical NicheNet inference
framework: <https://github.com/Bio-Babel/Nichenet-python>.

---

## 2. Biological design

### 2.1 What `nichenetr-python` provides

The framework infers the inner three-link cell-communication chain:

```
sender_ligand  →  receiver_receptor  →  receiver_target
```

The receiver transcription factor is implicit inside the static
`ligand_tf_matrix` prior and is never named explicitly; the sender
transcription factor is absent from the framework altogether.

### 2.2 The proposed five-link extension

Use paired ATAC to make both regulatory ends explicit, yielding:

```
sender_TF  →  sender_ligand  →  receiver_receptor  →  receiver_TF  →  receiver_target
└─── NEW (ATAC arm #1) ────┘                        └─── RERANK (ATAC arm #2) ────┘
```

### 2.3 What each new arm contributes

The two new arms are not cosmetic — each adds a distinct piece of biology
that vanilla NicheNet cannot recover.

**(1) Upstream attribution — `sender_TF → sender_ligand`.**
Identify which transcription factors in the sender cell drive expression of
each candidate ligand. This grounds the communication signal in an explicit
upstream cause, rather than treating ligand activity as an unattributed
observable.

**(2) Explicit downstream regulation — `receiver_TF → receiver_target`.**
Resolve the implicit `ligand_tf_matrix` prior into a named, per-sample TF
whose chromatin signature in the receiver supports its activity. The static
prior is replaced by a data-driven inference that reflects the actual
regulatory state of the sample under study.

**(3) Latent target rescue — the qualitative leap.**
When a sender–receiver interaction has occurred and the downstream pathway
is active in the receiver — as evidenced by accessible chromatin around the
binding sites of an active TF — the corresponding target genes may not yet
exhibit a measurable transcriptional response. Either the cascade has not
progressed far enough (early signalling captured at snapshot time), or
low-expression targets have been zeroed out by dropout. NicheNet structurally
cannot return such genes: its target set is bounded by the differentially
expressed gene list. Reading the chromatin signal allows surfacing of these
"would-be" targets — genes whose regulation should be active but whose RNA
output is not yet observable — which is the qualitative improvement over
the existing framework.

---

## 3. Outputs

The deliverable is **not a one-off analysis script**. It comprises three
coupled components:

1. **A reusable Python package / algorithm** that jointly analyses paired
   RNA + ATAC (scmultiome) data and reveals the hierarchical
   cell–cell-interaction signalling chain described in §2.

2. **A demonstration** of the package on the provided lupus nephritis
   dataset, reproducing the full five-link chain end-to-end.

3. **scverse-style API conventions**, so the algorithm can be readily
   applied to other multiome datasets and adopted by other groups in
   their own studies.

---

## Dataset

Lupus nephritis multiome dataset from **Wang et al., *Annals of the
Rheumatic Diseases* 2025**
([doi:10.1016/j.ard.2025.08.015](https://doi.org/10.1016/j.ard.2025.08.015)).

The verify subset contains **6,797 paired cells** across six cell types —
`PT_VCAM1`, `PT_S1_RALYL`, `MyoFIB`, `Mac_M2`, `Mac_ITGAX`, `CD8T` —
spanning lupus and healthy controls.

---

## Paper decomposition

This direction naturally separates into one method paper plus one application paper.

### Method paper

**ATAC-aware 5-link cell–cell communication with latent target rescue.**

Couples the sender-side `sender_TF → sender_ligand` arm, the receiver-side `receiver_TF → receiver_target` arm, and the chromatin-supported latent-target rescue step into one indivisible methodological unit. Partitioning these pieces yields papers that don't stand on their own — the two ATAC arms and the existing NicheNet ligand–receptor scaffold define each other.

**Research lineages followed**: NicheNet (Browaeys et al., 2020); SCENIC+ (Bravo González-Blas et al., 2023); FigR / DORC (Kartha et al., 2022); CellOracle (Kamimoto et al., 2023); LIANA+ (Dimitrov et al., 2024); chromatin potential and lineage priming (Ma et al., *Cell* 2020).

### Application paper

End-to-end demonstration on the lupus nephritis multiome dataset described above, surfacing disease-specific TF-resolved CCC chains and their mechanistic implications. Targets a clinical / mechanistic journal.

**Research lineages followed**: lupus nephritis pathology (Anders, Mohan); IFN signalling and tubular injury; PT_VCAM1 biology in kidney disease.

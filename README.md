<p align="center">
  <a href="https://bigdataieee.org/BigData2026/">
    <picture>
      <source media="(prefers-color-scheme: dark)" srcset="https://bigdataieee.org/BigData2026/ieee-bigdata-logo.png">
      <img src="https://bigdataieee.org/BigData2026/logo2.png" alt="IEEE BigData 2026, December 14 to 17, Phoenix, Arizona" height="110">
    </picture>
  </a>
</p>

<h1 align="center">Sensitivity of Expression-Derived Domains to Analysis Choices in Three Visium Sections</h1>

<p align="center">
  Sparsh Roy<sup>1,2</sup>, Kevin Zhou<sup>2</sup>, Adharv Pemmasani<sup>2</sup>, Arhaan Shah<sup>3</sup>, Samuel Girmachew<sup>2</sup>,<br>
  William Langille<sup>2</sup>, Aarush Verma<sup>4</sup>, Ishant Ghimiray<sup>5</sup>, Fayzan Khan<sup>6</sup>
</p>

<p align="center">
  <sub><sup>1</sup>Massachusetts Institute of Technology, <sup>2</sup>Hopewell Valley Central High School, <sup>3</sup>Paradise Valley High School,<br>
  <sup>4</sup>Windermere High School, <sup>5</sup>Columbus State Community College, <sup>6</sup>Summit High School</sub>
</p>

<p align="center">
  <a href="https://sites.mit.edu/visiumsensitivity/">Website</a>,
  <a href="https://imspxrsh.github.io/visium-pipeline-sensitivity/">Interactive companion</a>,
  <a href="https://arxiv.org/abs/2612.13346">arXiv:2612.13346</a>,
  <a href="paper_ieee/main.pdf">PDF</a><br>
  Accepted at the Workshop on AI in Big Data Analytics for Healthcare, <a href="https://bigdataieee.org/BigData2026/">IEEE BigData 2026</a>
</p>

<p align="center">
  <a href="https://github.com/ImSpxrsh/visium-pipeline-sensitivity/actions/workflows/ci.yml"><img src="https://github.com/ImSpxrsh/visium-pipeline-sensitivity/actions/workflows/ci.yml/badge.svg" alt="CI status"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-green" alt="MIT license"></a>
</p>

A spatial transcriptomics analysis involves many reasonable choices, from normalization to clustering resolution,
and a study usually reports the output of one pipeline. This repository contains the code and aggregate results of
a study that holds the tissue fixed and varies the pipeline. We ran 30 curated pipelines on three public 10x Visium
sections (two mouse brain, one human breast cancer) and all 864 combinations of the listed options on two of them.

On the mouse-brain H&E section, the curated pipelines return between 8 and 23 domains, with a mean pairwise
adjusted Rand index (ARI) of 0.68.

<p align="center">
  <img src="results/figures/fig1_spec_montage.png" alt="The same mouse-brain section under five pipelines, which return 10, 12, 14, 8 and 18 domains, and a map of per-spot agreement" width="820"><br>
  <sub>One mouse-brain section under five curated pipelines (A to E). Panel F shows per-spot agreement across all 30.</sub>
</p>

Clustering resolution accounts for most of the variance in domain count: 81% in brain and 63% in tumor across the
864-pipeline factorial. The size of the neighbor graph comes next, at 10% and 8%.

<p align="center">
  <img src="results/figures/08_variance_decomposition.png" alt="Share of variance in domain count by analysis choice, with resolution at 80 percent and neighbor count at 10 percent" width="640"><br>
  <sub>Variance shares for the 30 curated pipelines on the mouse-brain H&E section, with 95% bootstrap intervals.</sub>
</p>

## Results

| | Brain, H&E | Brain, fluorescence | Breast cancer | Brain, H&E | Breast cancer |
|---|---|---|---|---|---|
| Pipelines | 30 | 30 | 30 | 864 | 864 |
| Spots | 2,688 | 2,800 | 3,798 | 2,688 | 3,798 |
| Domains, range | 8 to 23 | 8 to 17 | 6 to 22 | 7 to 30 | 3 to 32 |
| Domains, mean ± SD | 13.8 ± 4.0 | 11.7 ± 2.7 | 10.8 ± 3.4 | 15.3 ± 4.9 | 12.9 ± 5.5 |
| Mean pairwise ARI | 0.68 | 0.68 | 0.61 | 0.63 | 0.51 |
| Mean per-spot S³ | 0.78 | 0.80 | 0.81 | 0.73 | 0.73 |
| Spots with S³ below 0.5 | 14% | 10% | 6% | 19% | 17% |
| Variance share of resolution | 80% | not computed | 73% | 81% | 63% |

- **Reference anatomy.** Single curated pipelines agree with the 15-region annotation of the H&E section at a mean
  ARI of 0.66 (best 0.77).
- **Sequencing depth.** S³ is weakly correlated with depth in brain (r = −0.13) and more strongly in the
  breast-cancer section (r = 0.45).
- **Pathology regions.** In the breast-cancer section, mean S³ is 0.87 in the invasive region, 0.85 in tumor in situ,
  0.74 in healthy tissue and 0.71 in the region labeled "Surrounding tumor".
- **Downstream classifier.** The accuracy of an anatomical-region classifier ranges from 0.89 to 0.94 depending on the
  pipeline that produced its input, and its Brier score from 0.089 to 0.159.
- **Exploratory.** A consensus over pipelines, selected without the reference, reaches an ARI of 0.78. A predictor of
  low-agreement spots from a single pipeline reaches a ROC AUC of 0.75 with random splits and 0.68 with buffered
  spatial blocks.

## The agreement score

S³ is reported at three levels, all defined in [`mosaic/stability.py`](mosaic/stability.py).

| Level | Definition |
|---|---|
| Spot | Fraction of pipelines that give the spot its most common label, after matching labels to the canonical pipeline with the Hungarian algorithm |
| Gene | Fraction of pipelines that call the gene spatially variable (Moran's I, FDR < 0.05) |
| Summary statistic | Mean, standard deviation and range across pipelines, for example of the number of domains |

Pairwise ARI is reported alongside S³ because it needs no label matching.

## Pipeline space

| Stage | Options |
|---|---|
| Normalization | Total count to 10⁴, then log(1+x), √x or no transform |
| Feature selection | Seurat or Cell Ranger flavor; 2,000, 3,000 or 5,000 genes |
| Dimensionality reduction | PCA with 30 or 50 components |
| Neighbor graph | k-nearest neighbors in PCA space, k of 6, 10 or 15 |
| Clustering | Leiden or Louvain; resolution 0.3, 0.5, 0.8 or 1.2 |
| Spatially variable genes | Moran's I (fixed) |

The curated set is in [`configs/multiverse_spec.yaml`](configs/multiverse_spec.yaml) and the factorial in
[`configs/multiverse_full.yaml`](configs/multiverse_full.yaml). Clustering uses expression only, and no spatially
aware clustering method is included.

## Limitations

- The study describes three sections. The breast-cancer section comes from one patient, and the public metadata do not
  say whether the two brain sections come from the same animal.
- Per-spot S³ depends on the reference pipeline. Maps built from different references correlate at 0.71 on average.
- One-to-one label matching handles split and merged clusters poorly.
- The permutation tests and bootstrap intervals ignore spatial dependence, and no correction was made for multiple
  comparisons.
- The variance shares come from a main-effects model. Interactions remain in the residual (6% in brain and 20% in
  tumor for the factorial).
- "Surrounding tumor" is a dataset label and has not been verified as a surgical margin.
- Each pipeline ran with one random seed.

## Repository

```
mosaic/             core library
  pipeline.py         one specification in, labels and gene calls out
  stability.py        S³, label matching and ARI
  statistics.py       permutation tests, variance shares, bootstrap, depth correlation
  consensus.py        co-association consensus; consensus_selection.py picks settings without the reference
  predict_fragility.py   prediction of low-agreement spots from one pipeline
  downstream.py       region classifier trained on each pipeline's embedding
scripts/            sweep, analysis and figure entry points
  slurm/              batch jobs for the 864-pipeline sweeps
configs/            the curated and factorial pipeline specifications
data/               dataset manifest and pathology annotations
results/            aggregate tables and figures
  aggregate/          brain H&E, curated
  visium_fluo/        brain fluorescence, curated
  breast_cancer/      breast cancer, curated
  full_hne/           brain H&E, factorial
  full_breast_cancer/ breast cancer, factorial
paper_ieee/         manuscript source; numbers.tex holds the reported values
tests/              unit tests
```

The aggregate tables and figures are tracked here. Per-pipeline outputs are not, because one factorial sweep takes
about 127 GB for brain and 38 GB for breast cancer.

## Figures

| Paper figure | File | Produced by |
|---|---|---|
| Domain maps under five pipelines | [`fig1_spec_montage.png`](results/figures/fig1_spec_montage.png) | `scripts/redraw_paper_maps.py` |
| Region classifier across pipelines | [`12_downstream_ml.png`](results/figures/12_downstream_ml.png) | `mosaic/downstream.py` |
| Variance in domain count | [`08_variance_decomposition.png`](results/figures/08_variance_decomposition.png) | `scripts/variance_categorical.py` |
| S³ by pathology region | [`16_pathology_stakes.png`](results/breast_cancer/figures/16_pathology_stakes.png) | `scripts/analyze_pathology.py` |
| Consensus against single pipelines | [`15_consensus_recovery.png`](results/figures/15_consensus_recovery.png) | `mosaic/consensus.py` |
| Predicted low-agreement spots | [`17_fragility_prediction.png`](results/figures/17_fragility_prediction.png) | `scripts/redraw_paper_maps.py` |

## 1. Check the reported results on a laptop

This needs Python 3.12 and no data download.

```bash
git clone https://github.com/ImSpxrsh/visium-pipeline-sensitivity.git
cd visium-pipeline-sensitivity
python3.12 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt -c constraints.txt
python -m pytest -m "not network" -q
```

Keep the `-c constraints.txt`. Newer versions of pandas and statsmodels make the variance decomposition return NaN.

The variance shares can be recomputed from the committed tables in about a minute:

```bash
PYTHONPATH=. python scripts/variance_categorical.py \
    results/aggregate/specification_curves.json \
    results/breast_cancer/aggregate/specification_curves.json \
    results/full_hne/aggregate/specification_curves.json \
    results/full_breast_cancer/aggregate/specification_curves.json
```

## 2. Rerun the curated sweep

The data download automatically. The 30-pipeline brain sweep takes about 3.5 hours on a laptop.

```bash
make data          # download the mouse-brain H&E section
make sweep         # 30 pipelines
make analyses      # figures, statistics, classifier and paper values
```

For the other two sections:

```bash
PYTHONPATH=. python scripts/main.py --dataset visium_fluo
PYTHONPATH=. python scripts/main.py --dataset breast_cancer
PYTHONPATH=. python scripts/analyze_dataset.py --dataset breast_cancer
PYTHONPATH=. python scripts/analyze_pathology.py
```

The consensus and prediction analyses use the finished brain sweep:

```bash
python -m mosaic.consensus
python -m mosaic.consensus_selection
python -m mosaic.predict_fragility
python -m mosaic.reference_robustness
```

All random steps use seed 42. Repeated runs with the same package versions give identical labels. Across machines with
different versions, the mean domain count moved by at most 0.04 and the mean ARI by at most 0.003.

## 3. Run the full factorial on a cluster

The 864-pipeline sweeps ran under Slurm on the MIT ORCD Engaging cluster, at a median of about two minutes per
pipeline. [COMPUTE.md](COMPUTE.md) covers setup, storage and job submission.

## Data

All three sections are public 10x Genomics datasets.

| Key | Section | Annotation |
|---|---|---|
| `visium_hne` | Mouse brain, coronal, H&E | 15 anatomical regions, from Squidpy |
| `visium_fluo` | Mouse brain, coronal, fluorescence | 15 anatomical regions, from Squidpy |
| `breast_cancer` | Human invasive ductal carcinoma, Block A Section 1 | 4 pathology regions, from the [SEDR study](https://github.com/JinmiaoChenLab/SEDR_analyses) |

[data/datasets_manifest.md](data/datasets_manifest.md) gives sources and accessions.

## Citation

```bibtex
@misc{roy2026sensitivity,
  title = {Sensitivity of Expression-Derived Domains to Analysis Choices in Three Visium Sections},
  author = {Roy, Sparsh and Zhou, Kevin and Pemmasani, Adharv and Shah, Arhaan and Girmachew, Samuel and Langille, William and Verma, Aarush and Ghimiray, Ishant and Khan, Fayzan},
  year = {2026},
  eprint = {2612.13346},
  archivePrefix = {arXiv},
  primaryClass = {q-bio.GN},
  doi = {10.48550/arXiv.2612.13346},
  url = {https://arxiv.org/abs/2612.13346}
}
```

## Acknowledgments

The authors acknowledge the MIT Office of Research Computing and Data for providing high performance computing
resources that have contributed to the research results reported within the paper.

## License

Code is released under the [MIT License](LICENSE). The datasets and annotations are available from their original
sources under their own terms.

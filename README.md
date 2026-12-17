# Endometriosis mRNA signature

Machine learning on endometrial gene-expression data (GEO **GSE51981**, Affymetrix GPL570) to find a small set of genes that separates women with and without endometriosis. Four-week project; this repo currently holds **Week 1**.

**Baseline to beat in Week 3:** 5-fold cross-validated ROC AUC = **0.71 ± 0.08** (StandardScaler + LogisticRegression on all 22,880 genes).

## Layout
```
data/raw/          # GEO download (git-ignored)
data/processed/    # X.csv (148 samples x 22,880 genes), y.csv, phase.csv (git-ignored)
notebooks/
  00_pandas_numpy_practice.ipynb   Days 1-2
  01_breast_cancer_practice.ipynb  Days 4-5
  02_load_GSE51981.ipynb           Day 6: download, label, probes -> genes
  03_eda_baseline.ipynb            Day 7: log2 check, boxplots, PCA, baseline
figures/           # figures used in REPORT.md
src/               # reusable functions (from Week 2)
REPORT.md          # Week 1 report
```

## Reproduce
```bash
conda create -n endo-ml python=3.11 -y
conda activate endo-ml
pip install pandas numpy scipy matplotlib seaborn statsmodels scikit-learn gseapy GEOparse jupyterlab
cd notebooks && jupyter lab     # run 02 then 03
```
`02_load_GSE51981.ipynb` downloads about 70 MB from GEO on first run.

## Results log
| Week | Model | Genes | CV ROC AUC |
|---|---|---|---|
| 1 | StandardScaler + LogisticRegression | 22,880 (all) | 0.71 ± 0.08 |

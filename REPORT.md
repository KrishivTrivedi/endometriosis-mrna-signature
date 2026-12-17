# Endometriosis mRNA signature — Week 1 report

**Name:** Krishiv Ashish Trivedi  
**Roll number:** 24B1275  
**Dataset:** GEO GSE51981 (Tamaresis et al., 2014), 148 endometrium biopsies, Affymetrix GPL570

## Summary
- Built a clean expression matrix **X = 148 samples × 22,880 genes** and labels **y = 77 endometriosis / 71 no endometriosis** (the 71 include 37 women with other uterine/pelvic conditions, labelled 0).
- Values are already log2 (max 16.5); per-sample distributions are similar (medians 3.79–4.28).
- PCA: PC1 explains 29.3% of variance, PC2 8.1%. PC1 mainly separates the 34 controls **without** other pathology (mean PC1 82.0) from endometriosis (−23.5) and other-pathology controls (−26.4). Cycle phase shows mostly along PC2.
- **Baseline** (StandardScaler + LogisticRegression, all genes, 5-fold stratified CV): **ROC AUC 0.71 ± 0.08** (folds: 0.71, 0.85, 0.69, 0.70, 0.61). Same CV split, default 0.5 threshold: accuracy 0.73, sensitivity 0.66, specificity 0.80.

## Days 1–5: practice
- Day 2: a random 20 × 1,000 matrix; computed per-column mean, variance and log2 (`00_pandas_numpy_practice.ipynb`).
- Day 4: breast-cancer data (569 samples, malignant = positive class), logistic regression with 5-fold CV: accuracy 0.974, sensitivity 0.943, specificity 0.992, ROC AUC 0.995.
- Day 5: PCA of the breast-cancer data (PC1 44.3%, PC2 19.0%) and a note on p ≫ n (`01_breast_cancer_practice.ipynb`).

## Day 6: loading the data
```python
gse = GEOparse.get_GEO(geo="GSE51981", destdir="../data/raw")
meta = gse.phenotype_data
status_col = "characteristics_ch1.1.endometriosis/no endometriosis"
y = meta[status_col].map({"Endometriosis": 1}).fillna(0).astype(int)

expr = gse.pivot_samples("VALUE")                       # 54,675 probes x 148 samples
gpl = gse.gpls["GPL570"].table[["ID", "Gene Symbol"]].dropna()
gpl["Gene Symbol"] = gpl["Gene Symbol"].str.split(" /// ").str[0]
expr_g = expr.join(gpl.set_index("ID")).groupby("Gene Symbol").mean()
X = expr_g.T.loc[y.index]                                # 148 x 22,880
```
All checks passed: 148 rows, X and y in the same order, 77/71 classes, no missing labels or values.

## Day 7: exploration and baseline

![Per-sample expression distributions](figures/fig1_sample_boxplots.png)

**Figure 1.** One box per sample (quartiles; whiskers 1.5 × IQR; outliers hidden), sorted by label. All 148 samples have similar distributions, so no sample needs removing at this stage.

![PCA of the 148 samples](figures/fig2_pca.png)

**Figure 2.** PCA on standardised genes. (a) by disease label, (b) by menstrual-cycle phase from GEO, (c) with controls split by whether they have another uterine/pelvic condition. Controls without pathology sit in a tight group at high PC1; endometriosis and other-pathology samples spread across PC1. Mid-secretory samples sit low on PC2 and proliferative ones high.

```python
model = make_pipeline(StandardScaler(), LogisticRegression(max_iter=5000))
cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
auc = cross_val_score(model, X, y, cv=cv, scoring="roc_auc")   # 0.71 +/- 0.08
```

### Why the scaler goes inside the pipeline
The scaler learns each gene's mean and SD. Fitting it on all of X first would let those numbers include the test fold, so the model gets a peek at data it is later scored on (data leakage) and the CV score becomes optimistic. Inside the pipeline, the scaler is refit on the training folds only, and the held-out fold is treated like a new patient. This matters most for later steps such as choosing top genes.

## Observations and plan for Week 2
1. **The PC1 split needs checking.** The no-pathology controls form their own tight cluster. That could be real biology, but it could also be a batch or collection difference. If it is batch, a classifier could learn "which batch" instead of "which disease". Week 2 QC should look at this before differential expression.
2. **Cycle phase is a confounder.** Phase mixes differ a little between groups (e.g. proliferative 35 controls vs 29 cases), and phase drives PC2. Differential expression should include phase as a covariate (statsmodels).
3. **p ≫ n.** 22,880 genes vs 148 samples: expect overfitting and many chance "significant" genes; use FDR correction and keep any gene selection inside cross-validation.

## Sources
- GSE51981, NCBI GEO. NCBI disclaimer: https://www.ncbi.nlm.nih.gov/home/about/policies/
- Tamaresis JS et al., *Endocrinology* 2014 — https://pmc.ncbi.nlm.nih.gov/articles/PMC4239429

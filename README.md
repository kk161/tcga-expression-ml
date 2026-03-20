# TCGA BRCA Molecular Subtype Classification

## Project Overview
This project builds a baseline machine learning pipeline for breast cancer molecular subtype classification using TCGA BRCA RNA-seq expression data.

The goal is to predict **PAM50 molecular subtypes** from gene expression profiles and establish a clean, leakage-aware baseline for future model comparison.

本项目使用 TCGA BRCA 的 RNA-seq 表达数据，构建一个用于乳腺癌分子亚型分类的 baseline 机器学习流程。

项目目标是根据基因表达谱预测 **PAM50 分子亚型**，并建立一个流程清晰、注意避免 data leakage 的基线模型，作为后续模型比较的起点。

---

## Dataset
- **Source / 数据来源:** UCSC Xena / TCGA BRCA
- **Expression data / 表达数据:** RNA-seq gene expression matrix
- **Phenotype data / 表型数据:** sample-level clinical and subtype annotation table
- **Target label / 目标标签:** `PAM50Call_RNAseq`

After aligning expression and phenotype tables and removing missing subtype labels:
- **956 labeled samples** were retained for modeling

在完成 expression 与 phenotype 表的样本对齐，并去除缺失 subtype 标签的样本后：
- 最终保留 **956 个带标签样本** 用于建模

---

## Objective
The main objective of this project is to test whether breast cancer molecular subtypes can be predicted from RNA-seq expression data using a simple and interpretable baseline model.

This project also emphasizes:
- proper sample alignment
- handling missing labels
- train/test separation before feature selection
- avoiding data leakage
- baseline performance evaluation with cross-validation and test-set metrics

本项目的核心目标，是检验是否可以使用一个简单且可解释的 baseline 模型，根据 RNA-seq 表达数据预测乳腺癌分子亚型。

同时，本项目也强调以下机器学习流程意识：
- 正确进行样本对齐
- 处理缺失标签
- 在特征选择之前先划分 train/test
- 避免 data leakage
- 使用交叉验证和独立测试集进行 baseline 性能评估

---

## Workflow
The pipeline includes the following steps:

1. Load RNA-seq expression data and phenotype table  
2. Transpose the expression matrix from **genes × samples** to **samples × genes**  
3. Check duplicated sample IDs  
4. Align samples shared by expression and phenotype tables  
5. Select `PAM50Call_RNAseq` as the classification label  
6. Remove samples with missing subtype labels  
7. Split data into training and test sets using **stratified sampling**  
8. Perform feature selection using **training-set-only variance filtering**  
9. Train a **multinomial logistic regression** baseline model  
10. Evaluate performance with train accuracy, test accuracy, classification report, and confusion matrix  
11. Perform **5-fold cross-validation** on the training set  
12. Tune regularization strength (`C`)  
13. Refit the best baseline model  
14. Compare non-standardized and standardized logistic regression  

本项目的流程包括：

1. 读取 RNA-seq expression 数据和 phenotype 表  
2. 将 expression 矩阵从 **genes × samples** 转置为 **samples × genes**  
3. 检查重复样本 ID  
4. 对齐 expression 与 phenotype 中共有的样本  
5. 选择 `PAM50Call_RNAseq` 作为分类标签  
6. 去除缺失 subtype 标签的样本  
7. 使用**分层抽样**划分训练集和测试集  
8. 仅基于训练集做**方差筛选**进行特征选择  
9. 训练 **multinomial logistic regression** baseline 模型  
10. 使用 train accuracy、test accuracy、classification report 和 confusion matrix 评估模型  
11. 在训练集上进行 **5-fold cross-validation**  
12. 调节正则化强度参数 `C`  
13. 使用最佳参数重新训练 baseline 模型  
14. 比较未标准化与标准化后的 logistic regression 表现  

---

## Modeling Strategy

### Baseline Model
A multinomial logistic regression model was used as the baseline classifier:

- `solver = "lbfgs"`
- `multi_class = "multinomial"`
- `max_iter = 3000`

使用 multinomial logistic regression 作为 baseline 分类器，核心参数为：

- `solver = "lbfgs"`
- `multi_class = "multinomial"`
- `max_iter = 3000`

### Feature Selection
Because the gene-expression matrix is high-dimensional, variance-based feature selection was applied.

Important design choice:
- feature selection was performed **using the training set only**
- the top **1000 highest-variance genes** were selected
- the same selected genes were then applied to the test set

This helps reduce dimensionality while minimizing the risk of **data leakage**.

由于基因表达矩阵维度很高，本项目采用了基于方差的特征选择方法。

关键设计点：
- 特征选择**只在训练集上进行**
- 选取方差最高的 **top 1000 genes**
- 再将相同基因集合应用到测试集

这样既能降低维度，也能尽量避免 **data leakage**。

### Model Tuning
Regularization strength was tuned by comparing:

- `C = 0.01`
- `C = 0.1`
- `C = 1`
- `C = 10`

The best-performing baseline model in this project used:
- **Logistic Regression with `C = 0.01`**

本项目通过比较以下参数来调节正则化强度：

- `C = 0.01`
- `C = 0.1`
- `C = 1`
- `C = 10`

最终表现最好的 baseline 模型为：
- **`C = 0.01` 的 Logistic Regression**

### Standardization Comparison
A standardized version of logistic regression was also tested using `StandardScaler`, with the scaler fitted on the training set only.

此外，本项目还测试了标准化后的 logistic regression，并使用 `StandardScaler` 且**只在训练集上拟合 scaler**。

---

## Results

### Data Summary
- Total overlapping samples before label filtering: **1218**
- Samples removed due to missing subtype labels: **262**
- Final labeled samples used for modeling: **956**

数据概况如下：
- 去除缺失标签前，共有重叠样本 **1218**
- 因 subtype 标签缺失而移除样本 **262**
- 最终用于建模的带标签样本数为 **956**

### Baseline Performance
- 5-fold cross-validation accuracy: **~0.85**
- Best test accuracy: **~0.891** (with `C = 0.01`)

基线模型结果如下：
- 5 折交叉验证准确率约为 **0.85**
- 最佳测试集准确率约为 **0.891**（对应 `C = 0.01`）

These results suggest that TCGA BRCA RNA-seq expression data contains stable signal for distinguishing PAM50 molecular subtypes, even with a relatively simple baseline model.

这些结果说明：即使使用相对简单的 baseline 模型，TCGA BRCA 的 RNA-seq 表达数据中仍然包含较稳定的 PAM50 亚型区分信号。

---

## Why This Project Matters
This project demonstrates several important machine learning practices in bioinformatics:

- working with real public cancer genomics data
- aligning multi-table biological datasets
- preventing data leakage in feature selection
- building a reproducible baseline ML pipeline
- evaluating multi-class classification performance systematically

Rather than immediately using a more complex model, this project first establishes a reliable baseline that can serve as a reference point for future model improvements.

这个项目体现了生物信息与机器学习中一些重要的实践能力：

- 处理真实公开癌症组学数据
- 对齐多张生物数据表
- 在特征选择中避免 data leakage
- 搭建可复现的 baseline ML pipeline
- 系统评估多分类模型性能

相比一开始就上更复杂的模型，本项目先建立了一个可靠的 baseline，便于后续做更高级模型时进行比较。

---

## Project Structure
```bash
tcga-expression-ml/
│
├── data/
│   └── raw/
│       ├── Expression
│       └── Phenotype.sampleMap_BRCA_clinicalMatrix
│
├── baseline_logistic_regression.py
└── README.md
```

---

## How to Run

### 1. Install dependencies
```bash
pip install pandas numpy scikit-learn
```

### 2. Prepare data
Place the following files under `data/raw/`:
- `Expression`
- `Phenotype.sampleMap_BRCA_clinicalMatrix`

将以下数据文件放入 `data/raw/` 目录下：
- `Expression`
- `Phenotype.sampleMap_BRCA_clinicalMatrix`

### 3. Run the script
```bash
python baseline_logistic_regression.py
```

---

## Result Summary

| Model | Description | Performance |
|------|-------------|-------------|
| Logistic Regression | Baseline multinomial logistic regression | Baseline test accuracy evaluated |
| Logistic Regression (`C=0.01`) | Best-tuned baseline model | **~0.891 test accuracy** |
| Standardized Logistic Regression | Logistic regression after `StandardScaler` | Compared against non-standardized version |

| 模型 | 说明 | 表现 |
|------|------|------|
| Logistic Regression | baseline 多分类逻辑回归 | 已完成 baseline 测试 |
| Logistic Regression (`C=0.01`) | 调参后表现最好的 baseline 模型 | **测试集准确率约 0.891** |
| Standardized Logistic Regression | 标准化后的逻辑回归模型 | 已与未标准化版本进行比较 |

---

## Key Takeaways
- A simple multinomial logistic regression model can already achieve strong subtype classification performance on TCGA BRCA expression data  
- Proper train/test separation before feature selection is critical for avoiding leakage  
- Variance-based filtering provides a reasonable dimensionality reduction baseline in high-dimensional gene-expression settings  
- This project provides a clean benchmark for future comparison with more advanced models  

本项目的主要结论包括：

- 简单的 multinomial logistic regression 已经可以在 TCGA BRCA 表达数据上取得较强的亚型分类效果  
- 在特征选择之前先划分 train/test，对避免 leakage 非常重要  
- 基于方差的筛选，是高维基因表达数据中的一个合理 baseline 降维方法  
- 本项目为后续更复杂模型提供了一个清晰的比较基准  

---

## Future Improvements
Possible next steps include:

- PCA-based dimensionality reduction
- model comparison with SVM, Random Forest, XGBoost, or neural networks
- class imbalance handling
- biomarker interpretation of important genes
- feature importance analysis
- hyperparameter tuning with nested cross-validation

后续可拓展方向包括：

- 使用 PCA 做降维
- 与 SVM、Random Forest、XGBoost、神经网络等模型比较
- 处理类别不平衡问题
- 对重要基因进行生物标志物解释
- 做 feature importance 分析
- 使用 nested cross-validation 做更严格的调参

---

## Tech Stack
- Python
- Pandas
- NumPy
- scikit-learn

---

## Author
This project was developed as part of a self-driven machine learning and bioinformatics learning pipeline focused on cancer transcriptomics and subtype classification.

本项目属于个人自主推进的机器学习与生物信息学习项目，主题聚焦于癌症转录组数据分析与分子亚型分类。

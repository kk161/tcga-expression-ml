import pandas as pd

# 1️⃣ 读取 expression
expr = pd.read_csv(
    "data/raw/Expression",
    sep="\t",
    index_col=0
)

print("expr shape (genes x samples):", expr.shape)

# 2️⃣ 转置（变成 samples x genes）
expr_t = expr.T
# 检查 expression 是否有重复样本
print("expr duplicate samples:", expr_t.index.duplicated().sum())
print("expr shape after transpose (samples x genes):", expr_t.shape)
print("expr sample examples:", list(expr_t.index[:5]))


# 3️⃣ 再读取 phenotype
pheno = pd.read_csv(
    "data/raw/Phenotype.sampleMap_BRCA_clinicalMatrix",
    sep="\t",
    index_col=0
)
# 检查 phenotype 是否有重复样本
print("pheno duplicate samples:", pheno.index.duplicated().sum())
print("pheno shape:", pheno.shape)
print("pheno sample examples:", list(pheno.index[:5]))

# 4️⃣ 样本对齐检查
overlap = sorted(set(expr_t.index) & set(pheno.index))
print("overlap samples:", len(overlap))

# 5️⃣ 查找 subtype 列
pam_cols = [c for c in pheno.columns if "PAM50" in c.upper() or "SUBTYPE" in c.upper()]
print("possible subtype columns:", pam_cols[:20])

# 6️⃣ 选择目标标签列
label_col = "PAM50Call_RNAseq"

if label_col not in pheno.columns:
    raise ValueError(f"{label_col} not found in phenotype table")

# 只保留对齐样本
expr_aligned = expr_t.loc[overlap].sort_index()
pheno_aligned = pheno.loc[overlap].sort_index()

# 再次确认顺序一致
assert (expr_aligned.index == pheno_aligned.index).all()

# 提取 y
y = pheno_aligned[label_col]

print("y shape:", y.shape)
print("missing labels:", y.isna().sum())
print("class distribution:\n", y.value_counts())

# 7️⃣ 丢掉缺失标签样本，定稿 X/y
mask = y.notna()
X = expr_aligned.loc[mask]
y = y.loc[mask]

print("final X shape:", X.shape)
print("final y shape:", y.shape)
print("final class distribution:\n", y.value_counts())

# 8️⃣ train / test split
from sklearn.model_selection import train_test_split

X_train, X_test, y_train, y_test = train_test_split(
    X,
    y,
    test_size=0.2,
    random_state=42,
    stratify=y
)

print("X_train:", X_train.shape)
print("X_test:", X_test.shape)
print("y_train:", y_train.shape)
print("y_test:", y_test.shape)

# 9️⃣ feature selection (train only)

import numpy as np

# 计算训练集每个基因的方差
gene_var = X_train.var(axis=0)

# 选前 1000 个高方差基因
top_genes = gene_var.sort_values(ascending=False).head(1000).index

# 应用到 train 和 test
X_train_sel = X_train[top_genes]
X_test_sel = X_test[top_genes]

print("X_train_sel:", X_train_sel.shape)
print("X_test_sel:", X_test_sel.shape)

# 1️⃣0️⃣ Baseline model + evaluation (train/test accuracy + report + confusion matrix)

from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, confusion_matrix
import pandas as pd

# Baseline model（先不加 class_weight="balanced"，保持“纯 baseline”）
model = LogisticRegression(
    max_iter=3000,
    solver="lbfgs",
    multi_class="multinomial"
)

# Train
model.fit(X_train_sel, y_train)

# Predict
y_pred = model.predict(X_test_sel)

# 10.1 Train/Test accuracy（诊断过拟合/欠拟合）
print("Train accuracy:", model.score(X_train_sel, y_train))
print("Test accuracy:", model.score(X_test_sel, y_test))

# 10.2 Classification report（zero_division=0：避免某类完全没被预测时的警告）
print("\nClassification report:")
print(classification_report(y_test, y_pred, zero_division=0))

# 10.3 Confusion matrix（看具体混淆结构）
cm = confusion_matrix(y_test, y_pred, labels=model.classes_)
cm_df = pd.DataFrame(cm, index=model.classes_, columns=model.classes_)

print("\nConfusion Matrix:")
print(cm_df)

# 1️⃣1️⃣ 5-fold Cross-Validation (training set only)

from sklearn.model_selection import StratifiedKFold, cross_val_score

cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)

cv_scores = cross_val_score(
    model,            # 直接用你上面训练用的 model
    X_train_sel,
    y_train,
    cv=cv,
    scoring="accuracy"
)

print("\nStep 11 - CV scores:", cv_scores)
print("Step 11 - CV mean:", cv_scores.mean())
print("Step 11 - CV std:", cv_scores.std())

# 1️⃣2️⃣ Tune regularization strength (C)

for c in [0.01, 0.1, 1, 10]:
    model = LogisticRegression(
        max_iter=3000,
        solver="lbfgs",
        multi_class="multinomial",
        C=c
    )
    
    model.fit(X_train_sel, y_train)
    
    train_acc = model.score(X_train_sel, y_train)
    test_acc = model.score(X_test_sel, y_test)
    
    print(f"C={c} | Train={train_acc:.3f} | Test={test_acc:.3f}")

# 1️⃣3️⃣ Final evaluation of the best baseline model (C=0.01)

from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, confusion_matrix
import pandas as pd

# 13.1 Train the best model
best_model = LogisticRegression(
    max_iter=3000,
    solver="lbfgs",
    multi_class="multinomial",
    C=0.01
)

best_model.fit(X_train_sel, y_train)

# 13.2 Predict on test set
y_pred_best = best_model.predict(X_test_sel)

# 13.3 Train / Test accuracy
print("Best model train accuracy:", best_model.score(X_train_sel, y_train))
print("Best model test accuracy:", best_model.score(X_test_sel, y_test))

# 13.4 Classification report
print("\nClassification Report:")
print(classification_report(y_test, y_pred_best, zero_division=0))

# 13.5 Confusion matrix
cm = confusion_matrix(y_test, y_pred_best)
cm_df = pd.DataFrame(
    cm,
    index=best_model.classes_,
    columns=best_model.classes_
)

print("\nConfusion Matrix:")
print(cm_df)

# 1️⃣4️⃣ Standardized Logistic Regression

from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import classification_report, confusion_matrix
import pandas as pd

# 14.1 Fit scaler on training set only
scaler = StandardScaler()
X_train_std = scaler.fit_transform(X_train_sel)
X_test_std = scaler.transform(X_test_sel)

# 14.2 Train Logistic Regression with the best C
model_std = LogisticRegression(
    max_iter=3000,
    solver="lbfgs",
    multi_class="multinomial",
    C=0.01
)

model_std.fit(X_train_std, y_train)

# 14.3 Predict
y_pred_std = model_std.predict(X_test_std)

# 14.4 Train / Test accuracy
print("Standardized model train accuracy:", model_std.score(X_train_std, y_train))
print("Standardized model test accuracy:", model_std.score(X_test_std, y_test))

# 14.5 Classification report
print("\nStandardized Classification Report:")
print(classification_report(y_test, y_pred_std, zero_division=0))

# 14.6 Confusion matrix
cm_std = confusion_matrix(y_test, y_pred_std, labels=model_std.classes_)
cm_std_df = pd.DataFrame(cm_std, index=model_std.classes_, columns=model_std.classes_)

print("\nStandardized Confusion Matrix:")
print(cm_std_df)
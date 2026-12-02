import pandas as pd 
from sklearn.model_selection import cross_validate

# --------------------------------------------------------------------------------------------------
# Обучение модели  и подсчёт метрик  
def evaluate_model(model, X, y, feature_cols, cv):
    scores = cross_validate(
        model,
        X[feature_cols],
        y,
        cv=cv,
        scoring=["f1_macro", "balanced_accuracy", "precision_macro"],
        n_jobs=-1,
        return_train_score=True
    )
    
    dct_metrics = {
        "train_f1_macro": scores["train_f1_macro"].mean(),
        "f1_macro_mean": scores["test_f1_macro"].mean(),
        "f1_macro_std": scores["test_f1_macro"].std(),
        "balanced_accuracy_mean": scores["test_balanced_accuracy"].mean(),
        "balanced_accuracy_std": scores["test_balanced_accuracy"].std(),
        "precision_macro_mean": scores["test_precision_macro"].mean(),
        "precision_macro_std": scores["test_precision_macro"].std()
    }
    return dct_metrics
import numpy as np
import pandas as pd

from src.amino_acid_features import AMINO_LST, gravy
from src.protein_feature import (
    segment_features, group_fraction, max_window_gravy,
    count_hydrophobic_windows, max_hydrophobic_run,
    nls_like_features, er_retention_features,
    tm_like_features, signal_peptide_features,
)

HYDROPHOBIC = "AVILMFWYC"

# --------------------------------------------------------------------------------------------------
# Расчёт всех признаков модели
def basic_features(seq):
    n = len(seq)
    f = {
        "length": n,
        "log_length": float(np.log1p(n)),
        "full_gravy": gravy(seq),
    }
    for aa in AMINO_LST:
        f[f"freq_{aa}"] = seq.count(aa) / n

    f["freq_KR"] = group_fraction(seq, "KR")
    f["freq_DE"] = group_fraction(seq, "DE")
    f["balance"] = f["freq_KR"] - f["freq_DE"]
    f["hydrophobic_frac"] = group_fraction(seq, HYDROPHOBIC)
    f["polar_frac"] = group_fraction(seq, "STNQ")
    f["charged_frac"] = group_fraction(seq, "KRDE")
    f["aromatic_frac"] = group_fraction(seq, "FWY")

    f.update(segment_features(seq[:30], "n30"))
    f["n50_hydrophobic_frac"] = group_fraction(seq[:50], HYDROPHOBIC)
    f["n100_gravy"] = gravy(seq[:100])
    f["n100_hydrophobic_frac"] = group_fraction(seq[:100], HYDROPHOBIC)

    f.update(segment_features(seq[-30:], "c30"))
    f["c50_gravy"] = gravy(seq[-50:])
    f["c50_hydrophobic_frac"] = group_fraction(seq[-50:], HYDROPHOBIC)
    f["c100_gravy"] = gravy(seq[-100:])
    f["c100_hydrophobic_frac"] = group_fraction(seq[-100:], HYDROPHOBIC)

    n_windows = max(1, n - 20 + 1)
    f["max_window_gravy20"] = max_window_gravy(seq, 20)
    f["hydrophobic_run_max"] = max_hydrophobic_run(seq)
    f["hydrophobic_window_frac"] = count_hydrophobic_windows(seq, 20, 1.0) / n_windows
    return f

# --------------------------------------------------------------------------------------------------
# Промежуточная обработка
def _norm(name):
    return name.replace("_", "").lower()

# --------------------------------------------------------------------------------------------------
# Содание dataframe базовых признаков
def build_features(seq, columns):
    row = {}
    row.update(basic_features(seq))
    row.update(nls_like_features(seq, window=20))
    row.update(er_retention_features(seq))
    row.update(tm_like_features(seq, window=19, threshold=1.6))
    row.update(signal_peptide_features(seq, head=40, h=9))

    by_name = {_norm(k): v for k, v in row.items()}
    values = [by_name[_norm(c)] for c in columns]
    return pd.DataFrame([values], columns=columns)
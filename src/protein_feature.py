from src.amino_acid_features import gravy
from collections import Counter
import re

# --------------------------------------------------------------------------------------------------
# Подсчёт GRAVY для каждого окна последовательности
def window_gravy(seq, window=20):
    values = []
    for i in range(0, max(1, len(seq) - window + 1)):
        values.append(gravy(seq[i:i + window]))
        
    return values

# --------------------------------------------------------------------------------------------------
# Максимальное значение GRAVY из всех окон последовательности      
def max_window_gravy(seq, window=20):
    values = window_gravy(seq, window)
    
    return max(values) if values else 0

# --------------------------------------------------------------------------------------------------
# Подсчёт GRAVY выше порога 
def count_hydrophobic_windows(seq, window=20, threshold=1.0):
    values = window_gravy(seq, window)
    
    cnt = 0
    for val in values:
        if val > threshold:
            cnt += 1
        
    return cnt

# --------------------------------------------------------------------------------------------------
# Поиск самой длинной подряд идущей серии гидрофобных аминокислот (A, V, I, L, M, F, W, Y, C)
def max_hydrophobic_run(seq, hydrophobic="AVILMFWYC"):
    cnt_aa = 0
    lst_run = []
    
    for aa in seq:
        if aa in hydrophobic:
            cnt_aa += 1
        else:
            lst_run.append(cnt_aa)
            cnt_aa = 0
            
    lst_run.append(cnt_aa)
    
    return max(lst_run)

# --------------------------------------------------------------------------------------------------
# Подсчёт доли аминокислот из заданной группы в последовательности
def group_fraction(seq, letters):
    if len(seq) == 0:
        return 0
    
    counts = Counter(seq)
    
    return sum(counts[a] for a in letters) / len(seq)

# --------------------------------------------------------------------------------------------------
# Подсчёт стандартного набора признаков для любого куска последовательности
def segment_features(seq, prefix):
    hydrophobic = "AVILMFWYC"
    charged_pos = "KR"
    charged_neg = "DE"
    total = len(seq)
    counts = Counter(seq)

    return {
        f"{prefix}_gravy": gravy(seq),
        f"{prefix}_hydrophobic_frac": group_fraction(seq, hydrophobic),
        f"{prefix}_KR_frac": group_fraction(seq, charged_pos),
        f"{prefix}_DE_frac": group_fraction(seq, charged_neg),
        f"{prefix}_KR_minus_DE": (group_fraction(seq, charged_pos) - group_fraction(seq, charged_neg)),
        f"{prefix}_C_frac": counts.get("C", 0) / total,
        f"{prefix}_P_frac": counts.get("P", 0) / total,
        f"{prefix}_R_frac": counts.get("R", 0) / total,
        f"{prefix}_K_frac": counts.get("K", 0) / total,
    }
    
def nls_like_features(seq, window=10):
    kr = [1 if a in "KR" else 0 for a in seq]
    best = max(sum(kr[i:i + window]) for i in range(max(1, len(seq) - window + 1)))
    return {
        "max_KR_in_window10": best,
        "has_monopartite_like": int(bool(re.search(r"K[KR].[KR]", seq))),
        "has_four_basic": int(bool(re.search(r"[KR]{4}", seq))),
    }

def er_retention_features(seq):
    tail4, tail5 = seq[-4:], seq[-5:]
    return {
        "has_KDEL_HDEL": int(tail4 in {"KDEL", "HDEL"}),
        "has_KKXX": int(bool(re.match(r"^.KK..$", tail5)) or bool(re.match(r"^K.K..$", tail5))),
        "has_RR_nterm": int(bool(re.match(r"^.{0,5}RR", seq[:10]))),
    }
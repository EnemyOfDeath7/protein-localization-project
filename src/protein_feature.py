from src.amino_acid_features import gravy
from collections import Counter
import re
import numpy as np 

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

# --------------------------------------------------------------------------------------------------
# Подсчёт NLS-кластеров последовательности   
def nls_like_features(seq, window=10):
    kr = [1 if a in "KR" else 0 for a in seq]
    best = max(sum(kr[i:i + window]) for i in range(max(1, len(seq) - window + 1)))
    
    return {
        "max_KR_in_window10": best,
        "has_monopartite_like": int(bool(re.search(r"K[KR].[KR]", seq))),
        "has_four_basic": int(bool(re.search(r"[KR]{4}", seq))),
    }

# --------------------------------------------------------------------------------------------------
# Подсчёт концевых кластеров KDEL/KKXX последовательности   
def er_retention_features(seq):
    tail4, tail5 = seq[-4:], seq[-5:]
    
    return {
        "has_KDEL_HDEL": int(tail4 in {"KDEL", "HDEL"}),
        "has_KKXX": int(bool(re.match(r"^.KK..$", tail5)) or bool(re.match(r"^K.K..$", tail5))),
        "has_RR_nterm": int(bool(re.match(r"^.{0,5}RR", seq[:10]))),
    }

# --------------------------------------------------------------------------------------------------
# Подсчёт трансмембранных признаков пептида оконным сдвигом
def tm_like_features(seq, window=19, threshold=1.6):
    scores = np.array([gravy(seq[i:i + window]) for i in range(max(1, len(seq) - window + 1))])
    above = scores > threshold
    n_segments = int(above[0]) + int(np.sum(above[1:] & ~above[:-1]))
    
    return {
        "max_gravy_w19": scores.max(),
        "n_tm_segments": n_segments,
        "frac_windows_above_1_6": above.mean(),
        "pos_of_max_w19_rel": scores.argmax() / max(1, len(seq)),
        "max_gravy_w19_first40": scores[:max(1, 40 - window + 1)].max(),
    }

# --------------------------------------------------------------------------------------------------
# Подсчёт сигнальных признаков пептида
def signal_peptide_features(seq, head=40, h=9):
    seg = seq[:head]
    scores = [gravy(seg[i:i + h]) for i in range(max(1, len(seg) - h + 1))]
    
    i = int(np.argmax(scores))
    before, after = seg[:i], seg[i + h:i + h + 6]
    
    return {
        "sp_h_gravy": scores[i],
        "sp_h_start": i,
        "sp_n_KR": sum(a in "KR" for a in before),
        "sp_c_polar_frac": sum(a in "STNQ" for a in after) / max(1, len(after)),
    }
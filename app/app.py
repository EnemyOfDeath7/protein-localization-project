import base64
import json
from pathlib import Path

import joblib
import pandas as pd
import streamlit as st

import sys

BASE = Path(__file__).parent
ROOT = BASE.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.basic_features import build_features

st.set_page_config(page_title="Предсказатель органоида", page_icon="🧬", layout="wide")

AMINO = set("ACDEFGHIKLMNPQRSTVWY")

NAMES = {
    "cellmembrane": ("Клеточная мембрана", "🧱"),
    "cytoplasm": ("Цитоплазма", "💧"),
    "endoplasmicreticulum": ("Эндоплазматический ретикулум", "🕸️"),
    "mitochondrion": ("Митохондрия", "⚡"),
    "nucleus": ("Ядро", "🧬"),
    "secreted": ("Секретируемый белок", "📤"),
}


def pretty(label):
    key = label.replace("_", "").replace(" ", "").lower()
    return NAMES.get(key, (label, "🔬"))


@st.cache_resource
def load_model():
    return joblib.load(ROOT / "models" / "best_test_model_hist_gb.joblib")


@st.cache_data
def load_columns():
    cfg = json.loads((ROOT / "reports" / "best_config_test.json").read_text(encoding="utf-8"))
    return cfg["features"]


def set_style(path):
    img = base64.b64encode(Path(path).read_bytes()).decode()
    st.markdown(f"""
    <style>
    .stApp {{
        background-image: url("data:image/jpeg;base64,{img}");
        background-size: cover;
        background-attachment: fixed;
    }}
    header[data-testid="stHeader"] {{ background: transparent; }}
    .title {{ text-align: center; font-size: 3rem; font-weight: 800; color: #4B2A8A; }}
    .subtitle {{ text-align: center; font-size: 1.3rem; font-weight: 600;
                 color: #2B1B4A; margin: 2rem 0 .5rem; }}
    .stTextArea textarea {{
        border-radius: 16px; border: 2px solid #7B4FBF;
        background: #FFFFFF !important; color: #2B1B4A !important;
        -webkit-text-fill-color: #2B1B4A !important;
        font-family: monospace; font-size: 1.1rem;
    }}
    .card {{
        background: rgba(255,255,255,.95); border: 2px solid #7B4FBF;
        border-radius: 20px; padding: 1.5rem; text-align: center; margin-top: 1rem;
    }}
    .card .emoji {{ font-size: 4rem; }}
    .card .name {{ font-size: 1.8rem; font-weight: 800; color: #4B2A8A; }}
    .card .prob {{ font-size: 1.2rem; color: #2B1B4A; }}
    [data-testid="stMainBlockContainer"], .block-container {{
    padding-top: 14vh !important;
    }}

    .stTextArea textarea::placeholder {{
        color: #C4C4C4 !important;
        -webkit-text-fill-color: #C4C4C4 !important;
        opacity: 1 !important;
    }}
    .card-mini {{
        background: rgba(255,255,255,.9);
        border: 1.5px solid #B9A5E0;
        border-radius: 14px;
        padding: .8rem 1.2rem;
        text-align: center;
        margin-top: .8rem;
    }}
    .mini-title {{
        display: block;
        font-size: .85rem;
        color: #7A6B99;
    }}
    .mini-value {{
        font-size: 1.1rem;
        font-weight: 700;
        color: #4B2A8A;
    }}
    </style>
    """, unsafe_allow_html=True)


set_style(BASE / "assets" / "background.jpg")
model = load_model()

st.markdown('<div class="title">🔮 Предсказатель органоида</div>', unsafe_allow_html=True)

_, center, _ = st.columns([1, 2, 1])

with center:
    st.markdown('<div class="subtitle">Введи последовательность своего белка</div>',
                unsafe_allow_html=True)
    raw = st.text_area("seq", height=200, placeholder="MKTAYIAKQRQISFVKSHFSRQ...",
                       label_visibility="collapsed")

    if st.button("Предсказать", type="primary", use_container_width=True):
        seq = "".join(raw.split()).upper()
        bad = sorted(set(seq) - AMINO)

        if len(seq) < 30:
            st.warning("Нужно минимум 30 аминокислот.")
        elif bad:
            st.error(f"Недопустимые символы: {', '.join(bad)}")
        else:
            X = build_features(seq, load_columns())
            proba = pd.Series(model.predict_proba(X)[0], index=model.classes_)
            proba = proba.sort_values(ascending=False)

            name, emoji = pretty(proba.index[0])
            st.markdown(f"""
            <div class="card">
                <div class="emoji">{emoji}</div>
                <div class="name">{name}</div>
                <div class="prob">Уверенность модели: {proba.iloc[0]:.1%}</div>
            </div>
            """, unsafe_allow_html=True)

            second_name, second_emoji = pretty(proba.index[1])
            st.markdown(f"""
            <div class="card-mini">
                <span class="mini-title">Второй вариант</span>
                <span class="mini-value">{second_emoji} {second_name} — {proba.iloc[1]:.1%}</span>
            </div>
            """, unsafe_allow_html=True)
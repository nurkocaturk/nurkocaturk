import streamlit as st

st.set_page_config(page_title="Degradation & Potency Toolkit", page_icon="🧬", layout="wide")

st.title("🧬 Degradation, Potency & Proteomics Toolkit")

st.markdown(
    """
A small Streamlit toolkit for exploring targeted protein degradation (TPD) and potency data:
upload your own CSV/Excel exports, or tick **"Use bundled example data"** on any page to try it
out immediately with synthetic example data.

Use the page navigation in the sidebar to jump between:

- **Dose-Response Curves** — fit degradation/inhibition assay data to a sigmoidal dose-response
  model and extract DC50 / IC50, Dmax, and Hill slope per compound.
- **Compound Structures** — render 2D structures from SMILES and compute standard physicochemical
  properties (MW, LogP, HBD/HBA, TPSA, rotatable bonds).
- **Proteomics Explorer** — visualize protein abundance data as a volcano plot and a heatmap of the
  most differentially abundant proteins between two conditions.

### Expected input formats

| Page | Required columns |
| --- | --- |
| Dose-Response Curves | a compound name column, a concentration column, a response (%) column |
| Compound Structures | a compound ID column, a SMILES column |
| Proteomics Explorer | a protein/gene ID column, plus either replicate columns for two conditions, or precomputed log2FC/p-value columns |

Column names don't need to match exactly — each page lets you map your file's columns after upload.
"""
)

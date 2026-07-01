# Degradation, Potency & Proteomics Toolkit

A Streamlit app for exploring targeted protein degradation (TPD) and potency data: dose-response
curve fitting, compound structure/property visualization from SMILES, and proteomics
volcano/heatmap exploration.

## Setup

```bash
cd degradation-toolkit
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Run

```bash
streamlit run app.py
```

Then open the printed local URL in a browser. Use the sidebar to switch between pages. Each page
has a "Use bundled example data" checkbox so you can try it immediately without your own file.

## Pages

- **Dose-Response Curves** (`pages/1_Dose_Response.py`) — fits a 4-parameter logistic
  (variable-slope sigmoidal) model per compound and reports EC50/DC50/IC50, Top (Dmax), Bottom,
  Hill slope, and R².
- **Compound Structures** (`pages/2_Compound_Structures.py`) — parses SMILES with RDKit, renders
  2D structures, and computes MW, LogP, HBD, HBA, TPSA, rotatable bonds, and aromatic ring count.
- **Proteomics Explorer** (`pages/3_Proteomics_Explorer.py`) — computes log2FC and a t-test
  p-value from replicate columns (or uses precomputed columns), and renders a volcano plot plus a
  z-scored heatmap of the top differential proteins.

## Input data

Every page accepts a CSV or Excel file and lets you map your own column names — they don't need
to match the example data exactly. Example files live in `sample_data/`.

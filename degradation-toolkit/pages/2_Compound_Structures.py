import pandas as pd
import streamlit as st
from rdkit import Chem
from rdkit.Chem import Descriptors, Draw

from utils import data_source_picker

st.set_page_config(page_title="Compound Structures", page_icon="🧪", layout="wide")
st.title("🧪 Compound Structures & Properties")
st.caption("Render 2D structures from SMILES and compute standard physicochemical properties.")

df = data_source_picker(
    "Upload a CSV/Excel file with a compound ID column and a SMILES column",
    "sample_data/compounds_example.csv",
    key="compounds",
)

if df is None:
    st.info("Upload a file or tick the example-data checkbox above to get started.")
    st.stop()

st.subheader("1. Map your columns")
cols = list(df.columns)
c1, c2 = st.columns(2)
with c1:
    id_col = st.selectbox("Compound ID column", cols, index=cols.index("compound_id") if "compound_id" in cols else 0)
with c2:
    smiles_col = st.selectbox("SMILES column", cols, index=cols.index("smiles") if "smiles" in cols else 0)

st.subheader("2. Structures & properties")

records = []
valid_rows = []
for _, row in df.iterrows():
    smiles = str(row[smiles_col])
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        records.append({"compound_id": row[id_col], "smiles": smiles, "valid": False})
        continue
    records.append(
        {
            "compound_id": row[id_col],
            "smiles": smiles,
            "valid": True,
            "MW": round(Descriptors.MolWt(mol), 1),
            "LogP": round(Descriptors.MolLogP(mol), 2),
            "HBD": Descriptors.NumHDonors(mol),
            "HBA": Descriptors.NumHAcceptors(mol),
            "TPSA": round(Descriptors.TPSA(mol), 1),
            "RotatableBonds": Descriptors.NumRotatableBonds(mol),
            "AromaticRings": Descriptors.NumAromaticRings(mol),
        }
    )
    valid_rows.append((row[id_col], mol))

invalid = [r for r in records if not r["valid"]]
if invalid:
    st.warning(f"{len(invalid)} row(s) had SMILES that could not be parsed and were skipped: "
               f"{', '.join(str(r['compound_id']) for r in invalid)}")

n_per_row = 3
for i in range(0, len(valid_rows), n_per_row):
    row_cols = st.columns(n_per_row)
    for col, (compound_id, mol) in zip(row_cols, valid_rows[i : i + n_per_row]):
        with col:
            img = Draw.MolToImage(mol, size=(300, 250))
            st.image(img, caption=str(compound_id), width='stretch')

st.subheader("3. Property table")
prop_df = pd.DataFrame([r for r in records if r["valid"]]).drop(columns=["valid"])
st.dataframe(prop_df, width='stretch')
st.download_button(
    "Download properties as CSV",
    prop_df.to_csv(index=False).encode(),
    file_name="compound_properties.csv",
    mime="text/csv",
)

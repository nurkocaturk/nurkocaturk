import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy import stats

from utils import data_source_picker

st.set_page_config(page_title="Proteomics Explorer", page_icon="🔬", layout="wide")
st.title("🔬 Proteomics Explorer")
st.caption("Visualize differential protein abundance between two conditions as a volcano plot and heatmap.")

df = data_source_picker(
    "Upload a CSV/Excel file with protein/gene IDs and abundance data",
    "sample_data/proteomics_example.csv",
    key="proteomics",
)

if df is None:
    st.info("Upload a file or tick the example-data checkbox above to get started.")
    st.stop()

cols = list(df.columns)
st.subheader("1. Identify the protein/gene column")
id_col = st.selectbox("Protein/gene ID column", cols, index=cols.index("gene") if "gene" in cols else 0)

remaining_cols = [c for c in cols if c != id_col]

st.subheader("2. Choose how to get log2FC and p-value")
mode = st.radio(
    "Data mode",
    ["Compute from replicate columns", "Use precomputed log2FC / p-value columns"],
    horizontal=True,
)

if mode == "Compute from replicate columns":
    c1, c2 = st.columns(2)
    with c1:
        group_a_cols = st.multiselect(
            "Control / reference replicate columns",
            remaining_cols,
            default=[c for c in remaining_cols if "control" in c.lower()],
        )
    with c2:
        group_b_cols = st.multiselect(
            "Treated / comparison replicate columns",
            remaining_cols,
            default=[c for c in remaining_cols if "treat" in c.lower()],
        )
    already_log2 = st.checkbox("Values are already log2-transformed", value=True)

    if not group_a_cols or not group_b_cols:
        st.info("Select at least one column for each group to continue.")
        st.stop()

    a = df[group_a_cols].to_numpy(dtype=float)
    b = df[group_b_cols].to_numpy(dtype=float)
    if not already_log2:
        a = np.log2(a)
        b = np.log2(b)

    log2fc = b.mean(axis=1) - a.mean(axis=1)
    _, pvalue = stats.ttest_ind(b, a, axis=1, equal_var=False)
    result = pd.DataFrame({id_col: df[id_col], "log2FC": log2fc, "pvalue": pvalue})
    heatmap_cols = group_a_cols + group_b_cols
else:
    c1, c2 = st.columns(2)
    with c1:
        lfc_col = st.selectbox(
            "log2FC column", remaining_cols, index=remaining_cols.index("log2FC") if "log2FC" in remaining_cols else 0
        )
    with c2:
        p_col = st.selectbox(
            "p-value column", remaining_cols, index=remaining_cols.index("pvalue") if "pvalue" in remaining_cols else 0
        )
    result = pd.DataFrame({id_col: df[id_col], "log2FC": df[lfc_col].astype(float), "pvalue": df[p_col].astype(float)})
    heatmap_cols = [c for c in remaining_cols if pd.api.types.is_numeric_dtype(df[c]) and c not in (lfc_col, p_col)]

result["neg_log10_p"] = -np.log10(result["pvalue"].clip(lower=1e-300))

st.subheader("3. Significance thresholds")
c1, c2 = st.columns(2)
with c1:
    fc_cutoff = st.slider("|log2FC| cutoff", 0.0, 5.0, 1.0, 0.1)
with c2:
    p_cutoff = st.slider("p-value cutoff", 0.0001, 0.1, 0.05, 0.0001, format="%.4f")

result["significant"] = (result["log2FC"].abs() >= fc_cutoff) & (result["pvalue"] <= p_cutoff)
result["direction"] = np.where(
    result["significant"],
    np.where(result["log2FC"] > 0, "Up", "Down"),
    "Not significant",
)

st.subheader("4. Volcano plot")
fig = px.scatter(
    result,
    x="log2FC",
    y="neg_log10_p",
    color="direction",
    color_discrete_map={"Up": "#d62728", "Down": "#1f77b4", "Not significant": "#bbbbbb"},
    hover_name=id_col,
    labels={"neg_log10_p": "-log10(p-value)"},
)
fig.add_vline(x=fc_cutoff, line_dash="dash", line_color="gray")
fig.add_vline(x=-fc_cutoff, line_dash="dash", line_color="gray")
fig.add_hline(y=-np.log10(p_cutoff), line_dash="dash", line_color="gray")
fig.update_layout(height=550)
st.plotly_chart(fig, width='stretch')

st.subheader("5. Heatmap of top differential proteins")
top_n = st.slider("Number of top significant proteins to show", 5, 50, 20)
top_hits = result[result["significant"]].sort_values("pvalue").head(top_n)

if top_hits.empty:
    st.info("No proteins pass the current significance thresholds.")
elif heatmap_cols:
    heat_df = df.set_index(id_col).loc[top_hits[id_col], heatmap_cols].astype(float)
    zscored = heat_df.sub(heat_df.mean(axis=1), axis=0).div(heat_df.std(axis=1).replace(0, 1), axis=0)
    heat_fig = go.Figure(
        data=go.Heatmap(
            z=zscored.values,
            x=heatmap_cols,
            y=[str(i) for i in zscored.index],
            colorscale="RdBu_r",
            zmid=0,
        )
    )
    heat_fig.update_layout(height=max(400, 25 * len(top_hits)))
    st.plotly_chart(heat_fig, width='stretch')
else:
    st.info("No replicate/abundance columns available to build a heatmap for this data source.")

st.subheader("6. Results table")
st.dataframe(result.sort_values("pvalue"), width='stretch')
st.download_button(
    "Download results as CSV",
    result.to_csv(index=False).encode(),
    file_name="proteomics_results.csv",
    mime="text/csv",
)

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from scipy.optimize import curve_fit

from utils import data_source_picker

st.set_page_config(page_title="Dose-Response Curves", page_icon="📈", layout="wide")
st.title("📈 Dose-Response Curve Fitting")
st.caption("Fit degradation or inhibition assay data to a sigmoidal (variable-slope) dose-response model.")


def four_param_logistic(log_conc, top, bottom, log_ec50, hill_slope):
    return bottom + (top - bottom) / (1 + 10 ** ((log_ec50 - log_conc) * hill_slope))


def fit_compound(conc: np.ndarray, response: np.ndarray):
    log_conc = np.log10(conc)
    p0 = [response.max(), response.min(), np.median(log_conc), 1.0]
    try:
        popt, _ = curve_fit(four_param_logistic, log_conc, response, p0=p0, maxfev=10000)
    except RuntimeError:
        return None
    top, bottom, log_ec50, hill_slope = popt
    pred = four_param_logistic(log_conc, *popt)
    ss_res = float(np.sum((response - pred) ** 2))
    ss_tot = float(np.sum((response - response.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else float("nan")
    return dict(top=top, bottom=bottom, ec50=10 ** log_ec50, hill_slope=hill_slope, r2=r2)


df = data_source_picker(
    "Upload a CSV/Excel file with compound, concentration, and response columns",
    "sample_data/dose_response_example.csv",
    key="dose_response",
)

if df is None:
    st.info("Upload a file or tick the example-data checkbox above to get started.")
    st.stop()

st.subheader("1. Map your columns")
cols = list(df.columns)
c1, c2, c3 = st.columns(3)
with c1:
    compound_col = st.selectbox("Compound column", cols, index=cols.index("compound") if "compound" in cols else 0)
with c2:
    conc_col = st.selectbox(
        "Concentration column",
        cols,
        index=cols.index("concentration_uM") if "concentration_uM" in cols else 0,
    )
with c3:
    response_col = st.selectbox(
        "Response (%) column",
        cols,
        index=cols.index("response_percent") if "response_percent" in cols else 0,
    )

st.subheader("2. Fitted curves")

compounds = df[compound_col].dropna().unique()
selected = st.multiselect("Compounds to plot", list(compounds), default=list(compounds))

fig = go.Figure()
results = []
for compound in selected:
    sub = df[df[compound_col] == compound].dropna(subset=[conc_col, response_col])
    conc = sub[conc_col].to_numpy(dtype=float)
    response = sub[response_col].to_numpy(dtype=float)
    if len(conc) < 4 or (conc <= 0).any():
        continue

    fig.add_trace(go.Scatter(x=conc, y=response, mode="markers", name=f"{compound} (data)", legendgroup=compound))

    fit = fit_compound(conc, response)
    if fit is None:
        continue
    x_smooth = np.logspace(np.log10(conc.min()), np.log10(conc.max()), 200)
    y_smooth = four_param_logistic(np.log10(x_smooth), fit["top"], fit["bottom"], np.log10(fit["ec50"]), fit["hill_slope"])
    fig.add_trace(go.Scatter(x=x_smooth, y=y_smooth, mode="lines", name=f"{compound} (fit)", legendgroup=compound))

    results.append(
        dict(
            compound=compound,
            EC50=round(fit["ec50"], 4),
            Top_Dmax=round(fit["top"], 1),
            Bottom=round(fit["bottom"], 1),
            Hill_slope=round(fit["hill_slope"], 2),
            R2=round(fit["r2"], 3),
        )
    )

fig.update_layout(
    xaxis_title="Concentration",
    yaxis_title="Response (%)",
    xaxis_type="log",
    legend_title="Compound",
    height=550,
)
st.plotly_chart(fig, width='stretch')

st.subheader("3. Fitted parameters")
if results:
    results_df = pd.DataFrame(results)
    st.dataframe(results_df, width='stretch')
    st.download_button(
        "Download parameters as CSV",
        results_df.to_csv(index=False).encode(),
        file_name="dose_response_fits.csv",
        mime="text/csv",
    )
else:
    st.warning("No compound had enough valid points (need at least 4 positive concentrations) to fit a curve.")

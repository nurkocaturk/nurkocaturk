"""Shared helpers for the degradation/potency/proteomics toolkit pages."""
from __future__ import annotations

import pandas as pd
import streamlit as st


def load_table(uploaded_file) -> pd.DataFrame:
    """Read an uploaded CSV or Excel file into a DataFrame."""
    name = uploaded_file.name.lower()
    if name.endswith((".xlsx", ".xls")):
        return pd.read_excel(uploaded_file)
    return pd.read_csv(uploaded_file)


def data_source_picker(label: str, example_path: str, key: str) -> pd.DataFrame | None:
    """Common 'upload your file or use the bundled example' control used on every page."""
    use_example = st.checkbox(f"Use bundled example data ({example_path.split('/')[-1]})", key=f"{key}_example")
    if use_example:
        return pd.read_csv(example_path)

    uploaded = st.file_uploader(label, type=["csv", "xlsx", "xls"], key=f"{key}_upload")
    if uploaded is not None:
        return load_table(uploaded)
    return None

import streamlit as st
import pandas as pd
import numpy as np
import os

st.set_page_config(page_title="PAMSI — Private Peptide Atlas", layout="wide")
st.title("PAMSI — Peptide Atlas for Mass Spectrometry Imaging")
st.caption("MALDI Imaging Mass Spectrometry • Extracellular Matrix Proteome • Private Access")

# ================== PASSWORD PROTECTION ==================
if "password_correct" not in st.session_state:
    st.session_state.password_correct = False

def check_password():
    password = st.text_input("Enter Collaborator Password", type="password")
    if password == "angel2026":   # ← CHANGE THIS TO YOUR OWN SECRET
        st.session_state.password_correct = True
        st.rerun()
    elif password:
        st.error("Incorrect password")

if not st.session_state.password_correct:
    check_password()
    st.stop()

# ================== LOAD DATA (your exact file names) ==================
@st.cache_data
def load_data():
    base_dir = os.path.dirname(os.path.abspath(__file__))

    cochlea_path = os.path.join(base_dir, "data", "MouseCochlea_2025_v1.0_20260521.csv")
    tibia_path = os.path.join(base_dir, "data", "MouseTibia_2026_v1.0_20260521.csv")
    
    df_c = pd.read_csv(cochlea_path)
    df_t = pd.read_csv(tibia_path)
   
    df_c["Experiment_Table"] = "Mouse Cochlea 2026"
    df_t["Experiment_Table"] = "Mouse Tibia 2026"
   
    return pd.concat([df_c, df_t], ignore_index=True)

df = load_data()

# ================== SIDEBAR FILTERS ==================
st.sidebar.header("PAMSI Search Controls")

# Flexible mass list input
st.sidebar.subheader("Target Calculated Peptide Mass + H values")
mass_input = st.sidebar.text_area(
    "Enter mass (comma-separated or one per line)",
    value="179.560, 1154.590, 1095.520, 970.50",
    height=120,
    help="You can paste a list with commas or one mass per line"
)

# Tolerance controls
ppm_tolerance = st.sidebar.number_input(
    "Tolerance (ppm)",
    min_value=0,
    max_value=1000,
    value=10,
    step=1
)


# Experiment selection
experiments = st.sidebar.multiselect(
    "Experiments",
    options=["Mouse Cochlea 2026", "Mouse Tibia 2026"],
    default=["Mouse Cochlea 2026", "Mouse Tibia 2026"]
)

# Protein / Gene filter
protein_filter = st.sidebar.text_input("Filter by Protein / Gene ID")

# ================== SEARCH BUTTON (in sidebar) ==================
if st.sidebar.button("Search", type="primary", use_container_width=True):
    with st.spinner("Searching PAMSI database..."):
        # Parse mass list
        if mass_input.strip():
            raw_masses = [x.strip() for x in mass_input.replace("\n", ",").split(",")]
            targets = [float(x) for x in raw_masses if x.replace(".", "", 1).replace("-", "", 1).isdigit()]
        else:
            targets = []

        # Build mask
        mask = df["Experiment_Table"].isin(experiments)

        # Exact entered mass + ±Da tolerance
        # ================= MASS FILTER (FAST VECTORIZED VERSION) =================
        if targets:
            ppm_window = np.array(targets) * ppm_tolerance / 1e6
            
            low = np.array(targets) - ppm_window
            high = np.array(targets) + ppm_window
            
            mass_col = df["Calculated.Peptide.M+H"].values

            mass_mask = np.zeros(len(df), dtype=bool)

            for l, h in zip(low, high):
                mass_mask |= (mass_col >= l) & (mass_col <= h)
            
            mask &= mass_mask

        # Protein/Gene filter
        if protein_filter.strip():
            mask &= (
                df["Protein"].fillna("").astype(str).str.contains(protein_filter, case=False) |
                df["Gene"].fillna("").astype(str).str.contains(protein_filter, case=False)
            )

        filtered = df[mask].copy()

        # ================== DISPLAY RESULTS & GRAPHS ==================
        if len(filtered) == 0:
            searched = [f"{t:.4f} ±{ppm_tolerance} ppm" for t in targets]
            st.warning(f"**No matches found** for the {len(targets)} masses.\n\n"
                       f"Searched (exact value ±{ppm_tolerance} ppm): {', '.join(searched)}")
            st.info("Tip: Increase the Da slider, try different masses, or remove the protein/gene filter.")
        else:
            st.success(f"**{len(filtered):,} peptides** found "
                       f"({len(targets)} masses at ±{ppm_tolerance} ppm)")

            # === NEW: GRAPHS BASED ON TISSUES W.R.T. MASS QUERIES ===
            st.subheader("📊 Graph: Peptide Hits by Tissue")
            tissue_counts = filtered["Experiment_Table"].value_counts().reset_index()
            tissue_counts.columns = ["Tissue", "Peptide Count"]
            st.bar_chart(tissue_counts.set_index("Tissue"))
            
            # Data table + download
            col1, col2 = st.columns([3, 1])
            with col1:
                st.dataframe(
                    filtered[[
                        "Calculated.Peptide.M+H", "Precursor", "PM.15.9949", "Calibrated.Observed.Mass", 
                        "Calibrated.Observed.M.Z", "Calculated.M.Z", "Hyperscore", "Tissue", "Peptide",
                        "Intensity", "Protein", "Gene", "Protein.Description", "USI"
                    ]],
                    use_container_width=True,
                    hide_index=True
                )

            # ================== SELECTED COLUMNS FOR DOWNLOAD ==================
            download_cols = [
                "Calculated.Peptide.M+H", "Precursor", "PM.15.9949", 
                "Calibrated.Observed.Mass", "Calibrated.Observed.M.Z", 
                "Calculated.M.Z", "Hyperscore", "Tissue", "Peptide",
                "Intensity", "Protein", "Gene", "Protein.Description", "USI"
            ]

            download_df = filtered[download_cols].copy()
            with col2:
                st.download_button(
                    label="📥 Download selected columns as CSV",
                    data=download_df.to_csv(index=False).encode(),
                    file_name=f"pamsi_selected_results_±{ppm_tolerance}ppm.csv",
                    mime="text/csv"
                )

            #with col2: ###THIS WILL DOWNLOAD ALL THE COLUMNS
             #   st.download_button(
              #      label="📥 Download results as CSV",
               #     data=filtered.to_csv(index=False).encode(),
                #    file_name=f"pamsi_results_±{ppm_tolerance}ppm.csv",
                 #   mime="text/csv"
                #)
else:
    st.info("Adjust parameters on the left and click **Search** in the sidebar to run the query and see graphs.")

st.caption("✅ Private mode • GitHub version-controlled • PAMSI collaboration platform • Author Charu Kapil and Peggi Angel • 2026 ")

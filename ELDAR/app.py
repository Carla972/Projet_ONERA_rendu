import os
import streamlit as st
import pandas as pd
import numpy as np
import plotly.graph_objects as go
from utils import (
    read_nist_file,
    compute_continous_slowing_down,
    compute_dose_profile,
    compute_electron_analytic_simulation,
)

COMPOUND_DATA = [
    ("Air", "Air sec", 7, 14, None, "gaz", 0.0012),
    ("Water", "Eau (liquide)", 8, 18, None, "liquide", 1.0),
    ("Teflon", "Téflon (PTFE)", 6, 12, None, "solide", 2.2),
    ("Kapton", "Kapton (polyimide)", 6, 12, None, "solide", 1.42),
    ("SiO2", "Dioxyde de silicium", 10, 20, None, "solide", 2.65),
    # ("Concrete", "Béton standard", 11, 22, None, "solide", 2.3),
    # ("Polystyrene", "Polystyrène", 6, 12, None, "solide", 1.05),
    # ("Graphite", "Graphite", 6, 12, None, "solide", 1.7),
    # ("PMMA", "Plexiglas (PMMA)", 6, 12, None, "solide", 1.18),
]

ELEMENT_DATA = [
    # ("H", "Hydrogène", 1, 1, 1, "gaz", 0.00008988),
    # ("He", "Hélium", 2, 18, 1, "gaz", 0.0001785),
    # ("Li", "Lithium", 3, 1, 2, "solide", 0.534),
    # ("Be", "Béryllium", 4, 2, 2, "solide", 1.85),
    # ("B", "Bore", 5, 13, 2, "solide", 2.34),
    ("C", "Carbone", 6, 14, 2, "solide", 2.00),
    ("C_Graphite", "Graphite", 6, 12, None, "solide", 1.7),
    # ("N", "Azote", 7, 15, 2, "gaz", 0.0012506),
    # ("O", "Oxygène", 8, 16, 2, "gaz", 0.001429),
    # ("F", "Fluor", 9, 17, 2, "gaz", 0.001696),
    # ("Ne", "Néon", 10, 18, 2, "gaz", 0.0008999),
    # ("Na", "Sodium", 11, 1, 3, "solide", 0.971),
    # ("Mg", "Magnésium", 12, 2, 3, "solide", 1.738),
    ("Al", "Aluminium", 13, 13, 3, "solide", 2.7),
    ("Si", "Silicium", 14, 14, 3, "solide", 2.33),
    # ("P", "Phosphore", 15, 15, 3, "solide", 1.82),
    # ("S", "Soufre", 16, 16, 3, "solide", 2.07),
    # ("Cl", "Chlore", 17, 17, 3, "gaz", 0.003214),
    # ("Ar", "Argon", 18, 18, 3, "gaz", 0.001784),
    # ("K", "Potassium", 19, 1, 4, "solide", 0.862),
    # ("Ca", "Calcium", 20, 2, 4, "solide", 1.55),
    # ("Sc", "Scandium", 21, 3, 4, "solide", 2.989),
    ("Ti", "Titane", 22, 4, 4, "solide", 4.54),
    # ("V", "Vanadium", 23, 5, 4, "solide", 6.11),
    # ("Cr", "Chrome", 24, 6, 4, "solide", 7.19),
    # ("Mn", "Manganèse", 25, 7, 4, "solide", 7.3),
    # ("Fe", "Fer", 26, 8, 4, "solide", 7.87),
    # ("Co", "Cobalt", 27, 9, 4, "solide", 8.9),
    # ("Ni", "Nickel", 28, 10, 4, "solide", 8.9),
    ("Cu", "Cuivre", 29, 11, 4, "solide", 8.96),
    # ("Zn", "Zinc", 30, 12, 4, "solide", 7.14),
    # ("Ga", "Gallium", 31, 13, 4, "solide", 5.91),
    # ("Ge", "Germanium", 32, 14, 4, "solide", 5.32),
    # ("As", "Arsenic", 33, 15, 4, "solide", 5.72),
    # ("Se", "Sélénium", 34, 16, 4, "solide", 4.79),
    # ("Br", "Brome", 35, 17, 4, "liquide", 3.12),
    # ("Kr", "Krypton", 36, 18, 4, "gaz", 0.003733),
    # ("Rb", "Rubidium", 37, 1, 5, "solide", 1.532),
    # ("Sr", "Strontium", 38, 2, 5, "solide", 2.64),
    # ("Y", "Yttrium", 39, 3, 5, "solide", 4.469),
    # ("Zr", "Zirconium", 40, 4, 5, "solide", 6.506),
    # ("Nb", "Niobium", 41, 5, 5, "solide", 8.57),
    # ("Mo", "Molybdène", 42, 6, 5, "solide", 10.28),
    # ("Tc", "Technétium", 43, 7, 5, "solide", 11.5),
    # ("Ru", "Ruthénium", 44, 8, 5, "solide", 12.37),
    # ("Rh", "Rhodium", 45, 9, 5, "solide", 12.41),
    # ("Pd", "Palladium", 46, 10, 5, "solide", 12.02),
    # ("Ag", "Argent", 47, 11, 5, "solide", 10.49),
    # ("Cd", "Cadmium", 48, 12, 5, "solide", 8.65),
    # ("In", "Indium", 49, 13, 5, "solide", 7.31),
    # ("Sn", "Étain", 50, 14, 5, "solide", 7.29),
    # ("Sb", "Antimoine", 51, 15, 5, "solide", 6.697),
    # ("Te", "Tellure", 52, 16, 5, "solide", 6.24),
    # ("I", "Iode", 53, 17, 5, "solide", 4.933),
    # ("Xe", "Xénon", 54, 18, 5, "gaz", 0.005887),
    # ("Cs", "Césium", 55, 1, 6, "solide", 1.873),
    # ("Ba", "Baryum", 56, 2, 6, "solide", 3.62),
    # ("La", "Lanthane", 57, 3, 6, "solide", 6.162),
    # ("Hf", "Hafnium", 72, 4, 6, "solide", 13.31),
    # ("Ta", "Tantale", 73, 5, 6, "solide", 16.69),
    ("W", "Tungstène", 74, 6, 6, "solide", 19.25),
]

# df_elements = pd.DataFrame(ELEMENT_DATA, columns=["Symbole", "Nom", "Z", "Groupe", "Période", "État", "Densité"])
df_elements = pd.DataFrame(ELEMENT_DATA, columns=["Symbole", "Nom", "Z", "A", "Période", "État", "Densité"])
df_compounds = pd.DataFrame(COMPOUND_DATA, columns=["Symbole", "Nom", "Z", "A", "Période", "État", "Densité"])

df_elements = pd.DataFrame(
    ELEMENT_DATA,
    columns=["Symbole", "Nom", "Z", "Groupe", "Période", "État", "Densité"],
)
df_compounds = pd.DataFrame(
    COMPOUND_DATA,
    columns=["Symbole", "Nom", "Z", "A", "Période", "État", "Densité"],
)


def render_periodic_table(df_elem: pd.DataFrame, state_key: str = "pt_symbol"):
  pos_to_row = {}
  for _, row in df_elem.iterrows():
    if pd.notna(row["Période"]) and pd.notna(row["Groupe"]):
      pos_to_row[(int(row["Période"]), int(row["Groupe"]))] = row

  default_sym = (
      "Al" if "Al" in df_elem["Symbole"].values else df_elem["Symbole"].iloc[0]
  )
  if state_key not in st.session_state:
    st.session_state[state_key] = default_sym

  st.markdown("#### 🧪 Tableau périodique des éléments")
  for period in range(1, 8):
    cols = st.columns(18, gap="xxsmall")
    for group in range(1, 19):
      row = pos_to_row.get((period, group))
      with cols[group - 1]:
        if row is not None:
          sym = row["Symbole"]
          is_selected = st.session_state[state_key] == sym
          if st.button(
              sym,
              key=f"pt_{period}_{group}_{sym}",
              type="primary" if is_selected else "secondary",
              use_container_width=True,
              help=f"{row['Symbole']} - {row['Nom']} (Z={row['Z']})",
          ):
            st.session_state[state_key] = sym
            st.rerun()
        else:
          st.button(
              "·",
              key=f"pt_empty_{period}_{group}",
              disabled=True,
              use_container_width=True,
          )

  if st.session_state[state_key] == "C" and "C_Graphite" in df_elem["Symbole"].values:
    variant = st.radio(
        "Variante du carbone",
        ["C - Carbone", "C_Graphite - Graphite"],
        horizontal=True,
    )
    chosen_sym = variant.split(" - ")[0]
  else:
    chosen_sym = st.session_state[state_key]

  return df_elem[df_elem["Symbole"] == chosen_sym].iloc[0]

# --- Page config ---
st.set_page_config(page_title="ElDAR", layout="wide")
st.title("🧪 ElDAR : El DARiation - dose application")

data_ready = False
extra_metrics = None
range_mid_mm = np.array([])
dose_Gy_per_step = np.array([])
range_profile = np.array([])
e_profile = np.array([])

# --- Sidebar paramètres ---
with st.sidebar:
    st.header("Particle information")

    particle = st.radio("Particle :", ["proton", "electron", "ion"]) 

    #Gestion des ions
    if particle == "ion":
        default_label_ion = "He"

        # Liste des options affichées
        options_ion = ["He", "Li", "Be", "B", "C", "N", "O", "F", "Ne",
                       "Na", "Mg", "Al", "Si"]

        # Valeur par défaut
        default_index_ion = options_ion.index(default_label_ion) if default_label_ion in options_ion else 0

        # Selectbox
        selected_option_ion = st.selectbox("Ion choice", options_ion, index=default_index_ion)

        # Morceau de chemin à ajouter une fois la target selectionnée
        path_ion = selected_option_ion + "/"

        
    electron_method = None
    if particle == "electron":
        st.write("### Electron calculation method")
        electron_method = st.radio(
            "Calculation method (e-)",
            ["Analytic QG", "NIST (ESTAR)"],
            index=0,
            horizontal=True,
        )




    st.write("### Incident energy (MeV)")

    # Valeurs log de 0.01 à 100 MeV
    log_values = np.logspace(-2, 2, 100)
    log_values = [round(val, 4) for val in log_values]
    default_val = min(log_values, key=lambda x: abs(x - 0.1))

    # Bloc combiné slider + input
    with st.container():
        selected_energy = st.select_slider(
            label="Energy (MeV)",
            options=log_values,
            value=default_val,
            label_visibility="collapsed"
        )

        # CSS personnalisé pour réduire l'espacement et centrer
        st.markdown("""
            <style>
                div[data-testid="stNumberInput"] {
                    width: 150px;
                    margin: -30px auto 0 auto;  /* réduit espace au-dessus */
                }
                div[data-testid="stNumberInput"] input {
                    text-align: center;
                }
            </style>
        """, unsafe_allow_html=True)

        manual_energy = st.number_input(
            " ",
            min_value=log_values[0],
            max_value=log_values[-1],
            value=selected_energy,
            step=0.01,
            format="%.4f",
            label_visibility="collapsed"
        )

    # Final energy value
    energy = manual_energy if manual_energy != selected_energy else selected_energy






    st.markdown("---")
    st.header("Target information")


    st.write("### Target material depth (mm)")
    # Échelle logarithmique : 1 µm à 100 mm
    log_thickness_values = np.logspace(-3, 2, 100)
    log_thickness_values = [round(val, 4) for val in log_thickness_values]
    default_thickness = min(log_thickness_values, key=lambda x: abs(x - 0.1))  # proche de 0.1 mm

    # Container combiné slider + input
    with st.container():
        thickness_slider = st.select_slider(
            label="Depth (mm)",
            options=log_thickness_values,
            value=default_thickness,
            label_visibility="collapsed"
        )

        # CSS personnalisé pour centrer et réduire l'espacement
        st.markdown("""
            <style>
                div[data-testid="stNumberInput"] {
                    width: 150px;
                    margin: -30px auto 0 auto;  /* rapproche du slider */
                }
                div[data-testid="stNumberInput"] input {
                    text-align: center;
                }
            </style>
        """, unsafe_allow_html=True)

        thickness_input = st.number_input(
            " ",
            min_value=log_thickness_values[0],
            max_value=log_thickness_values[-1],
            value=thickness_slider,
            step=0.001,
            format="%.4f",
            label_visibility="collapsed"
        )

    # Valeur finale choisie
    thickness_mm = thickness_input if thickness_input != thickness_slider else thickness_slider




    st.write("### Target material selection")

    # --- Choix du type de matériau ---
    material_type = st.radio("Type of material", ["Element", "Compound"], horizontal=True)

    if material_type == "Compound":
        options = [f"{row.Symbole} - {row.Nom}" for row in df_compounds.itertuples()]
        default_label = "Air - Air sec"
        default_index = options.index(default_label) if default_label in options else 0
        selected_option = st.selectbox("Material choice", options, index=default_index)
        selected_material = df_compounds.iloc[options.index(selected_option)]
    else:
        default_sym = "Al" if "Al" in df_elements["Symbole"].values else df_elements["Symbole"].iloc[0]
        chosen_sym = st.session_state.get("pt_symbol", default_sym)
        if chosen_sym == "C" and st.session_state.get("Variante du carbone") == "C_Graphite - Graphite":
            chosen_sym = "C_Graphite"
        selected_material = df_elements[df_elements["Symbole"] == chosen_sym].iloc[0]
        st.info(f"Élément sélectionné : **{selected_material['Symbole']} - {selected_material['Nom']}**")

    # --- Calcul Analytic QG (électrons) ou chargement des bases ---
    if particle == "electron" and electron_method == "Analytic QG":
        db_source = "Analytic QG"
        try:
            (
                energies,
                dedx_elec,
                dedx_nuc,
                dedx_total,
                e_final,
                e_profile,
                range_profile,
                range_mid_mm,
                dose_Gy_per_step,
                extra_metrics,
            ) = compute_electron_analytic_simulation(
                material_row=selected_material,
                material_type=material_type,
                energy_mev=energy,
                thickness_mm=thickness_mm,
                verbose=0,
            )
            st.success(f"✅ Analytic QG computed for **{selected_material['Symbole']}**.")
            data_ready = True
        except Exception as err:
            st.error(f"❌ Analytic QG error : {err}")
    else:
        db_source = st.radio("Database source", ["NIST", "MicroElec", "SRIM"], horizontal=True)

        if "MicroElec" in db_source:
            st.warning("The MicroElec database is not yet available. Please select NIST.")
            st.stop()

        if "SRIM" in db_source:
            if "electron" in particle:
                st.warning("The SRIM database for electrons is not yet available. Please select NIST.")
                st.stop()

        if "NIST" in db_source:
            if "ion" in particle:
                st.warning("The NIST database for ions is not yet available. Please select SRIM.")
                st.stop()

        if db_source == "NIST":
            dbpath = "data/pstar/" if particle == "proton" else "data/estar/"
        elif db_source == "SRIM":
            if particle == "proton":
                dbpath = "data/SRIM/proton/"
            else:
                dbpath = "data/SRIM/ion/" + path_ion
        else:
            dbpath = "data/microelec/"

        data_file = f"{dbpath}{selected_material['Symbole']}.dat"
        if os.path.exists(data_file):
            energies, dedx_elec, dedx_nuc, dedx_total = read_nist_file(
                data_file, selected_material["Densité"]
            )
            st.success(f"✅ Data loaded for **{selected_material['Symbole']}**.")

            e_final, e_profile, range_profile = compute_continous_slowing_down(
                energy,
                thickness_mm,
                energies,
                dedx_elec,
            )
            range_mid_mm, dose_Gy_per_step = compute_dose_profile(
                e_profile,
                range_profile,
                selected_material["Densité"],
                verbose=0,
            )
            data_ready = True
        else:
            st.error(f"❌ Data not found for **{selected_material['Symbole']}** : `{data_file}`")

    if data_ready:
        df_results = pd.DataFrame({
            "Thickness (mm)": range_mid_mm,
            "Incident energy evolution (MeV)": e_profile[:-1],
            "Dose (Gy/cm²/particle)": dose_Gy_per_step,
        })

        st.markdown("---")
        st.write("### Calculated results")
        csv = df_results.to_csv(index=False).encode("utf-8")
        st.download_button(
            label="📥 Download results (.csv)",
            data=csv,
            file_name=f"dose_{particle.lower()}_{energy:.2f}MeV_{thickness_mm:.2f}mm_{selected_material.Symbole}.csv",
            mime="text/csv",
        )

if material_type == "Element":
    selected_material = render_periodic_table(df_elements)

res_col, plot_col = st.columns([1.2, 1.3])

# --- Résumé sous le titre principal ---
with res_col:
    st.markdown("---")
    st.subheader("📋 Summary")
    if selected_material is not None:
        st.success(f"Selected element: **{selected_material['Nom']}** ({selected_material['Symbole']})")
        if material_type == "Element":
            st.markdown(f"- Atomic number : `{selected_material['Z']}`")
        st.markdown(f"- Density : `{selected_material['Densité']} g/cm³`")
        st.markdown(f"- State at 25°C : `{selected_material['État']}`")
        st.markdown(f"- Depth : `{thickness_mm:.2f} mm`")
        st.markdown(f"- Particle : `{particle}`")
        st.markdown(f"- Energy : `{energy:.2f} MeV`") 
        st.markdown(f"- Method / Database : `{db_source}`")
        if extra_metrics is not None:
            st.markdown(f"- CSDA range (analytic) : `{extra_metrics['csda_range_mm']:.4f} mm`")
            st.markdown(f"- Electronic LET (analytic) : `{extra_metrics['let_mev_cm']:.4f} MeV/cm`")       
    else:
        st.info("Select a target item in the sidebar")


with plot_col:
    st.markdown("---")
    st.markdown("<div style='margin-top: 1em;'></div>", unsafe_allow_html=True)
    st.markdown("#### 📈 Ionizing dose and incident energy evolution profiles")

    if data_ready and len(dose_Gy_per_step) > 0:
    # Dose vs profondeur
        max_dose = max(dose_Gy_per_step)
        ymin = max_dose / 1e2
        ymax = max_dose * 2
        fig_dose = go.Figure()
        fig_dose.add_trace(go.Scatter(x=range_mid_mm, y=dose_Gy_per_step, mode='lines', name="Dose", line=dict(width=3)))
        fig_dose.update_layout(
            xaxis_title="Depth (mm)",
            yaxis_title="Dose (Gy/cm²/particle)",
            template="plotly_white",
            height=350,
            margin=dict(t=40, b=40, l=40, r=10),
            xaxis=dict(type="log", showgrid=True, gridcolor='gray', tickformat=".0e",
            exponentformat="power"),
            yaxis=dict(type="log", showgrid=True, gridcolor='gray', tickformat=".0e",
            exponentformat="power", range=[np.log10(ymin), np.log10(ymax)]),        
        )
        fig_dose.update_xaxes(type="log")
        fig_dose.update_yaxes(type="log", rangemode="tozero")
        st.plotly_chart(fig_dose, use_container_width=True)


        # Énergie vs profondeur
        fig_energy = go.Figure()
        fig_energy.add_trace(go.Scatter(x=range_profile, y=e_profile, mode='lines', name="Énergie", line=dict(width=3)))
        fig_energy.update_layout(
            xaxis_title="Depth (mm)",
            yaxis_title="Incident energy (ionizing losses) (MeV)",
            template="plotly_white",
            height=350,
            margin=dict(t=40, b=40, l=40, r=10),
            xaxis=dict(type="log", showgrid=True, gridcolor='gray', tickformat=".0e",
            exponentformat="power"),
            yaxis=dict(showgrid=True, gridcolor='gray', tickformat=".0e",
            exponentformat="power")
        )
        fig_energy.update_yaxes(rangemode="tozero")
        st.plotly_chart(fig_energy, use_container_width=True)
    else:
        st.info("No profile data available for the current selection.")


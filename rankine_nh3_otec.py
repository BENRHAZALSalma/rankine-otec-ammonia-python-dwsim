"""
rankine_nh3_otec_v2.py - Cycle de Rankine OTEC a l'ammoniac : version 2
=======================================================================
Corrections par rapport a la v1 (rankine_nh3_otec.py, conservee telle quelle) :
  1. Rendements isentropiques LUS dans le fichier DWSIM (turbine 75 %, pompe 75 %),
     plus aucune calibration sur x2 ou T4.
  2. Thermodynamique : Peng-Robinson autonome (pr_eos.py) avec les constantes,
     le Cp gaz ideal et le kij du fichier DWSIM (plus de CoolProp).
  3. Eau profonde = melange NH3/H2O 50/50 molaire (comme dans le flowsheet),
     traite avec un flash P-T diphasique ; l'eau de surface = H2O pure.
  4. Debits d'eau CALCULES par bilan d'energie (specification : temperature de
     sortie lue dans DWSIM). Les debits DWSIM ne servent qu'a un diagnostic
     separe, clairement identifie.
  5. Bilans Q_chaud = Q_froid pour HX-2 et HX-3.

Prerequis : numpy, scipy, pandas  (pas de CoolProp).  Fichier requis : pr_eos.py
"""
import os
import numpy as np
import pandas as pd
from pr_eos import (NH3, H2O, psat, pure_sat_PQ, pure_state_PT, pure_state_PX,
                    phase_props, mixture_state_mass, liquid_density_nh3)

K = 273.15
ATM = 101325.0
KCALH_TO_KW = 4.1868 / 3600.0

# ----------------------------------------------------------------------
# 0. Donnees d'entree (lues dans COMPLETE_FLOWSHEET.dwxmz)
# ----------------------------------------------------------------------
ETA_TURB = 0.75       # Expander : AdiabaticEfficiency = 75
ETA_PUMP = 0.75       # Pump     : Eficiencia = 75
M_NH3 = 1.0           # kg/s
T_EVAP = 20.0 + K     # stream 1 : vapeur saturee a 20 C
T_COND = 10.0 + K     # stream 3 : liquide sature a 10 C
Z_DEPTH = np.array([0.5, 0.5])          # NH3 / H2O, fraction molaire (fichier)
COMPS_DEPTH = [NH3, H2O]
# Specifications de conception cote eau (temperatures de sortie du flowsheet DWSIM)
SW_IN, SW_OUT_SPEC = 25.0, 23.43416     # eau de surface [C]
DW_IN, DW_OUT_SPEC = 5.0, 7.04328       # eau profonde   [C]
CP_WATER_REAL = 4.18                    # kJ/kg/K, eau liquide reelle (litterature)

# Resultats DWSIM (extraits du fichier .dwxmz) - pour comparaison uniquement
DW = {
    "1":  dict(T=19.99999, P=8.43441, h=-41.35251,   s=-1.14483, x=1.0),
    "2":  dict(T=9.99996,  P=6.05127, h=-73.56254,   s=-1.10691, x=0.98468),
    "3":  dict(T=9.99996,  P=6.05127, h=-1317.39532, s=-5.50014, x=0.0),
    "4":  dict(T=10.07699, P=8.43441, h=-1316.87856, s=-5.49984, x=0.0),
    "1A": dict(T=19.99999, P=8.43441, h=-41.35251,   s=-1.14483, x=1.0),
    "SW in":  dict(T=25.0,    P=1.0, h=-2537.04209, s=-6.83399, x=0.0),
    "SW out": dict(T=23.43416, P=1.0, h=-2544.09810, s=-6.85771, x=0.0),
    "DW in":  dict(T=5.0,     P=1.0, h=-1916.98348, s=-5.47913, x=0.17236),
    "DW out": dict(T=7.04328, P=1.0, h=-1881.80431, s=-5.35298, x=0.19005),
}
DW_EQ = dict(W_turb=32.2100366, W_pump=0.516754882, Q_HX2=1275.52595680665,
             Q_HX3=1243.83278062336, m_sw=180.77146, m_dw=35.35638)
# Etat de phases rapporte par DWSIM pour l'eau profonde (diagnostic de non-equilibre)
DW_PHASES = {"DW in": dict(T=5.0, beta=0.17236, x=0.39645, y=0.99723),
             "DW out": dict(T=7.04328, beta=0.19005, x=0.38347, y=0.99659)}

# ----------------------------------------------------------------------
# 1. Cycle ammoniac
# ----------------------------------------------------------------------
P1 = psat(NH3, T_EVAP)
P2 = psat(NH3, T_COND)
st1, _, _ = pure_sat_PQ(NH3, P1, 1.0)          # sortie evaporateur / entree turbine
st3, _, _ = pure_sat_PQ(NH3, P2, 0.0)          # sortie condenseur / entree pompe

# Turbine : detente isentropique puis rendement FIXE a 0.75
st2s = pure_state_PX(NH3, P2, "s", st1["s"])
h2 = st1["h"] - ETA_TURB * (st1["h"] - st2s["h"])
st2 = pure_state_PX(NH3, P2, "h", h2)
w_turb_spec = st1["h"] - st2["h"]               # kJ/kg
eta_turb_check = (st1["h"] - st2["h"]) / (st1["h"] - st2s["h"])

# Pompe (methode DWSIM) : W = v * dP / eta, v = 1/rho_liquide (DIPPR 105 du fichier)
rho3 = liquid_density_nh3(T_COND)
w_pump = (1.0 / rho3) * (P1 - P2) / 1000.0 / ETA_PUMP      # kJ/kg
h4 = st3["h"] + w_pump
st4 = pure_state_PX(NH3, P1, "h", h4)
# Variante : pompe par isentropique PR (information)
st4s = pure_state_PX(NH3, P1, "s", st3["s"])
w_pump_PR = (st4s["h"] - st3["h"]) / ETA_PUMP
w_pump_ideal = (1.0 / rho3) * (P1 - P2) / 1000.0           # kJ/kg, travail ideal v*dP
eta_pump_check = w_pump_ideal / w_pump                      # = 0.75 (controle)
eta_pump_PR_equiv = (st4s["h"] - st3["h"]) / w_pump          # information : isentropique PR / travail DWSIM

W_turb = M_NH3 * w_turb_spec
W_pump = M_NH3 * w_pump
Q_evap = M_NH3 * (st1["h"] - st4["h"])
Q_cond = M_NH3 * (st2["h"] - st3["h"])
W_net = W_turb - W_pump
eta_th = W_net / Q_evap
eta_carnot = 1.0 - T_COND / T_EVAP
x2s = st2s["x"]

# ----------------------------------------------------------------------
# 2. Cote eau : debits calcules par bilan d'energie
# ----------------------------------------------------------------------
def water_h(T_C):
    return pure_state_PT(H2O, T_C + K, ATM, "L")["h"]


def depth_state(T_C):
    return mixture_state_mass(COMPS_DEPTH, Z_DEPTH, T_C + K, ATM)


# HX-2 : eau de surface (chaud) -> NH3 (froid, evaporation)
h_sw_in, h_sw_out = water_h(SW_IN), water_h(SW_OUT_SPEC)
m_sw = Q_evap / (h_sw_in - h_sw_out)
m_sw_real = Q_evap / (CP_WATER_REAL * (SW_IN - SW_OUT_SPEC))     # eau reelle (info)

# HX-3 : NH3 (chaud, condensation) -> eau profonde NH3/H2O 50/50 (froid)
dw_in, dw_out = depth_state(DW_IN), depth_state(DW_OUT_SPEC)
m_dw = Q_cond / (dw_out["h"] - dw_in["h"])
cp_eff_dw = (dw_out["h"] - dw_in["h"]) / (DW_OUT_SPEC - DW_IN)   # kJ/kg/K, latent inclus
# Sensibilite : "eau profonde" = H2O pure (cas physique d'une eau de mer froide)
h_w5, h_w7 = water_h(DW_IN), water_h(DW_OUT_SPEC)
m_dw_pure_PR = Q_cond / (h_w7 - h_w5)
m_dw_pure_real = Q_cond / (CP_WATER_REAL * (DW_OUT_SPEC - DW_IN))

# ----------------------------------------------------------------------
# 3. Tableaux
# ----------------------------------------------------------------------
def pct(a, b):
    return 100.0 * (a - b) / abs(b) if b not in (0, 0.0) else float("nan")


def row(name, unit, py, dw):
    return dict(Grandeur=name, Unite=unit, Python=py, DWSIM=dw, Ecart=py - dw,
                **{"Ecart %": pct(py, dw)})


cmp_rows = []
py_states = {"1": (st1, T_EVAP), "2": (st2, T_COND), "3": (st3, T_COND), "4": (st4, None), "1A": (st1, T_EVAP)}
for k, (st, _) in py_states.items():
    cmp_rows += [row(f"T stream {k}", "C", st["T"] - K, DW[k]["T"]),
                 row(f"P stream {k}", "atm", st["P"] / ATM, DW[k]["P"]),
                 row(f"h stream {k}", "kJ/kg", st["h"], DW[k]["h"]),
                 row(f"s stream {k}", "kJ/kg/K", st["s"], DW[k]["s"]),
                 row(f"fraction vapeur stream {k}", "-", st["x"], DW[k]["x"])]
cmp_rows += [row("h eau surface IN",  "kJ/kg", h_sw_in,  DW["SW in"]["h"]),
             row("h eau surface OUT", "kJ/kg", h_sw_out, DW["SW out"]["h"]),
             row("h eau profonde IN (equilibre PR)",  "kJ/kg", dw_in["h"],  DW["DW in"]["h"]),
             row("h eau profonde OUT (equilibre PR)", "kJ/kg", dw_out["h"], DW["DW out"]["h"]),
             row("fraction vapeur eau profonde IN",  "-", dw_in["beta"],  DW["DW in"]["x"]),
             row("fraction vapeur eau profonde OUT", "-", dw_out["beta"], DW["DW out"]["x"]),
             row("Travail turbine", "kW", W_turb, DW_EQ["W_turb"]),
             row("Travail pompe", "kW", W_pump, DW_EQ["W_pump"]),
             row("Duty HX-2 (evaporateur)", "kW", Q_evap, DW_EQ["Q_HX2"]),
             row("Duty HX-3 (condenseur)", "kW", Q_cond, DW_EQ["Q_HX3"]),
             row("Debit eau de surface (calcule)", "kg/s", m_sw, DW_EQ["m_sw"]),
             row("Debit eau profonde NH3/H2O (calcule)", "kg/s", m_dw, DW_EQ["m_dw"])]
df_cmp = pd.DataFrame(cmp_rows)

df_eff = pd.DataFrame([
    dict(Equipement="Turbine X-1", Grandeur="rendement isentropique", DWSIM_fichier=0.75,
         Python_v2=ETA_TURB, Verification_recalculee=eta_turb_check,
         Python_v1=3.063, Statut_v1="INVALIDE (>1) : calibration sur x2 supprimee"),
    dict(Equipement="Pompe PUMP-1", Grandeur="rendement", DWSIM_fichier=0.75,
         Python_v2=ETA_PUMP, Verification_recalculee=eta_pump_check,
         Python_v1=0.594, Statut_v1="estimation par calibration sur T4, NON officielle : abandonnee"),
    dict(Equipement="Cycle", Grandeur="rendement thermique net", DWSIM_fichier=(DW_EQ["W_turb"] - DW_EQ["W_pump"]) / DW_EQ["Q_HX2"],
         Python_v2=eta_th, Verification_recalculee=eta_th / eta_carnot,
         Python_v1=np.nan, Statut_v1="3e colonne = eta_th / eta_Carnot"),
])


def hx_row(hx, fluide, cote, m, Tin, Tout, hin, hout, Q):
    return dict(Echangeur=hx, Fluide=fluide, Cote=cote, Debit_kg_s=m, T_in_C=Tin, T_out_C=Tout,
                h_in_kJ_kg=hin, h_out_kJ_kg=hout, Duty_kW=Q)


hx_rows = [
    hx_row("HX-2", "Eau surface (H2O pure)", "chaud", m_sw, SW_IN, SW_OUT_SPEC, h_sw_in, h_sw_out,
           m_sw * (h_sw_in - h_sw_out)),
    hx_row("HX-2", "NH3 (stream 4 -> 1A)", "froid", M_NH3, st4["T"] - K, st1["T"] - K, st4["h"], st1["h"],
           M_NH3 * (st1["h"] - st4["h"])),
    hx_row("HX-3", "NH3 (stream 2 -> 3)", "chaud", M_NH3, st2["T"] - K, st3["T"] - K, st2["h"], st3["h"],
           M_NH3 * (st2["h"] - st3["h"])),
    hx_row("HX-3", "Eau profonde NH3/H2O 50/50", "froid", m_dw, DW_IN, DW_OUT_SPEC, dw_in["h"], dw_out["h"],
           m_dw * (dw_out["h"] - dw_in["h"])),
]
df_hx = pd.DataFrame(hx_rows)
bal = []
for hx in ("HX-2", "HX-3"):
    d = df_hx[df_hx.Echangeur == hx]
    qh = d[d.Cote == "chaud"].Duty_kW.iloc[0]
    qc = d[d.Cote == "froid"].Duty_kW.iloc[0]
    bal.append(dict(Echangeur=hx, Q_chaud_kW=qh, Q_froid_kW=qc, Ecart_kW=qh - qc,
                    Ecart_pct=100 * (qh - qc) / qh))
df_bal = pd.DataFrame(bal)

# --- Diagnostic (NE sert PAS de resultat) : debits DWSIM injectes dans le modele Python
h_dw_in_rep = h_dw_out_rep = None
for key, tgt in (("DW in", "in"), ("DW out", "out")):
    p = DW_PHASES[key]; T_ = p["T"] + K
    MW = sum(Z_DEPTH[i] * COMPS_DEPTH[i].MW for i in range(2))
    hl = phase_props(COMPS_DEPTH, [p["x"], 1 - p["x"]], T_, ATM, "L")["h"]
    hv = phase_props(COMPS_DEPTH, [p["y"], 1 - p["y"]], T_, ATM, "V")["h"]
    h = ((1 - p["beta"]) * hl + p["beta"] * hv) / MW
    if tgt == "in":
        h_dw_in_rep = h
    else:
        h_dw_out_rep = h
df_diag = pd.DataFrame([
    dict(Test="HX-3 : h eau profonde a l'etat de phases RAPPORTE par DWSIM (IN)", Python=h_dw_in_rep, DWSIM=DW["DW in"]["h"], Unite="kJ/kg"),
    dict(Test="HX-3 : h eau profonde a l'etat de phases RAPPORTE par DWSIM (OUT)", Python=h_dw_out_rep, DWSIM=DW["DW out"]["h"], Unite="kJ/kg"),
    dict(Test="HX-3 : Q eau (debit DWSIM x dh equilibre PR)", Python=DW_EQ["m_dw"] * (dw_out["h"] - dw_in["h"]), DWSIM=DW_EQ["Q_HX3"], Unite="kW"),
    dict(Test="HX-3 : Q eau (debit DWSIM x dh etat rapporte)", Python=DW_EQ["m_dw"] * (h_dw_out_rep - h_dw_in_rep), DWSIM=DW_EQ["Q_HX3"], Unite="kW"),
    dict(Test="HX-2 : Q eau (debit DWSIM x dh PR)", Python=DW_EQ["m_sw"] * (h_sw_in - h_sw_out), DWSIM=DW_EQ["Q_HX2"], Unite="kW"),
])
df_diag["Ecart %"] = [pct(a, b) for a, b in zip(df_diag.Python, df_diag.DWSIM)]

# Sensibilite des debits a l'ecart de temperature impose
sens = []
for dT in (1.0, 1.5658, 2.0, 3.0):
    ms = Q_evap / (h_sw_in - water_h(SW_IN - dT))
    d_out = depth_state(DW_IN + dT)
    sens.append(dict(dT_K=dT, m_surface_PR_kg_s=ms,
                     m_surface_eau_reelle_kg_s=Q_evap / (CP_WATER_REAL * dT),
                     m_profonde_NH3H2O_kg_s=Q_cond / (d_out["h"] - dw_in["h"]),
                     m_profonde_H2O_pure_reelle_kg_s=Q_cond / (CP_WATER_REAL * dT)))
df_sens = pd.DataFrame(sens)

# ----------------------------------------------------------------------
# 4. Affichage + export CSV
# ----------------------------------------------------------------------
if __name__ == "__main__":
    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 30)
    fmt = lambda v: f"{v:,.5f}"
    print("=== Parametres lus dans le fichier DWSIM ===")
    print(f"eta turbine = {ETA_TURB}  |  eta pompe = {ETA_PUMP}  |  kij NH3-H2O = -0.2533  |  eau profonde 50/50 mol")
    print(f"\nP1 = {P1/ATM:.5f} atm (DWSIM 8.43441)   P2 = {P2/ATM:.5f} atm (DWSIM 6.05127)")
    print(f"x2 isentropique = {x2s:.5f}   x2 reel (eta=0.75) = {st2['x']:.5f}   x2 DWSIM = {DW['2']['x']:.5f}")
    print(f"dh isentropique turbine = {st1['h']-st2s['h']:.4f} kJ/kg  (DWSIM : {DW_EQ['W_turb']/0.75:.4f})")

    print("\n=== 1. Comparaison Python v2 / DWSIM ===")
    print(df_cmp.to_string(index=False, float_format=fmt))
    print("\n=== 2. Rendements des equipements ===")
    print(df_eff.to_string(index=False, float_format=lambda v: f"{v:.4f}"))
    print("\n=== 3. Echangeurs : bilans Q_chaud = Q_froid ===")
    print(df_hx.to_string(index=False, float_format=fmt))
    print(df_bal.to_string(index=False, float_format=lambda v: f"{v:.3e}"))
    print(f"\nCapacite calorifique effective de l'eau profonde NH3/H2O (latent inclus) : {cp_eff_dw:.3f} kJ/kg/K")
    print(f"Pour memoire : H2O pure PR -> {m_dw_pure_PR:.2f} kg/s ; H2O pure reelle (cp=4.18) -> {m_dw_pure_real:.2f} kg/s")
    print(f"Eau surface : PR -> {m_sw:.2f} kg/s ; eau reelle (cp=4.18) -> {m_sw_real:.2f} kg/s")
    print("\n=== 4. DIAGNOSTIC (debits DWSIM injectes - ne pas lire comme un resultat) ===")
    print(df_diag.to_string(index=False, float_format=fmt))
    print("\n=== 5. Sensibilite des debits d'eau a l'ecart de temperature ===")
    print(df_sens.to_string(index=False, float_format=lambda v: f"{v:,.2f}"))
    print(f"\nBilan cycle : W_turb={W_turb:.3f} kW  W_pompe={W_pump:.4f} kW  W_net={W_net:.3f} kW  "
          f"eta_th={100*eta_th:.3f} %  (Carnot {100*eta_carnot:.3f} %)")
    print(f"Pompe via isentropique PR (variante) : {w_pump_PR:.4f} kW vs methode DWSIM (densite DIPPR) {w_pump:.4f} kW "
          f"-> la densite liquide de PR (sans translation de volume) est la source de l'ecart de {100*(w_pump_PR/w_pump-1):.1f} %")

    out = "resultats_v2"
    os.makedirs(out, exist_ok=True)
    for name, d in (("comparaison", df_cmp), ("rendements", df_eff), ("echangeurs", df_hx),
                    ("bilans_echangeurs", df_bal), ("diagnostic", df_diag), ("sensibilite", df_sens)):
        d.to_csv(os.path.join(out, f"{name}.csv"), index=False, encoding="utf-8-sig")
    print(f"\nFichiers CSV ecrits dans ./{out}/")
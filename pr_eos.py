"""
pr_eos.py - Equation d'etat de Peng-Robinson (standard, a la DWSIM) pour NH3 / H2O
===================================================================================
Toutes les constantes proviennent du fichier COMPLETE_FLOWSHEET.dwxmz
(base de donnees ChemSep embarquee dans la simulation) :

  NH3 : Tc = 405.4 K, Pc = 113.53 bar, w = 0.256, M = 17.03052 g/mol
  H2O : Tc = 647.14 K, Pc = 220.64 bar, w = 0.344, M = 18.01528 g/mol
  kij(NH3-H2O) = -0.2533   (lu dans le fichier, non modifie)
  Cp gaz ideal : equation ChemSep 16 :  Cp = A + exp(B/T + C + D*T + E*T^2)  [J/kmol/K]

Conventions DWSIM reproduites :
  - h = h_ideal-gas(T) [reference 298.15 K] + ecart residuel PR
  - R = 8.314 J/mol/K, P_ref = 101325 Pa
"""
import numpy as np
from scipy.optimize import brentq

R = 8.314            # J/mol/K (valeur DWSIM)
TREF = 298.15        # K
PREF = 101325.0      # Pa
SQ2 = np.sqrt(2.0)


class Comp:
    def __init__(self, name, Tc, Pc, w, MW, cp):
        self.name, self.Tc, self.Pc, self.w, self.MW, self.cp = name, Tc, Pc, w, MW, cp

    def cp0(self, T):                       # J/mol/K
        A, B, C, D, E = self.cp
        return (A + np.exp(B / T + C + D * T + E * T * T)) / 1000.0

    def _integ(self, f, T):
        # integration de Gauss-Legendre (exacte a la precision machine ici)
        x, wts = np.polynomial.legendre.leggauss(12)
        a, b = TREF, T
        t = 0.5 * (b - a) * x + 0.5 * (b + a)
        return 0.5 * (b - a) * np.sum(wts * f(t))

    def h0(self, T):                        # J/mol, reference 298.15 K
        return self._integ(self.cp0, T)

    def s0(self, T):                        # J/mol/K, sans terme de pression
        return self._integ(lambda t: self.cp0(t) / t, T)


NH3 = Comp("Ammonia", 405.4, 11353000.0, 0.256, 17.03052,
           (33239.0, -913.64, 10.802, 0.00021047, -4.1739e-08))
H2O = Comp("Water", 647.14, 22064000.0, 0.344, 18.01528,
           (33200.0, -878.9001, 8.436956, 0.00207627, -6.467085e-07))
KIJ_NH3_H2O = -0.2533


# ------------------------------------------------------------------
# Parametres du melange
# ------------------------------------------------------------------
def _mix(comps, z, T, kij):
    n = len(comps)
    ai = np.zeros(n); dai = np.zeros(n); bi = np.zeros(n)
    for i, c in enumerate(comps):
        k = 0.37464 + 1.54226 * c.w - 0.26992 * c.w ** 2
        sq = 1.0 + k * (1.0 - np.sqrt(T / c.Tc))
        a_c = 0.45724 * R ** 2 * c.Tc ** 2 / c.Pc
        ai[i] = a_c * sq ** 2
        dai[i] = -a_c * k * sq / np.sqrt(T * c.Tc)
        bi[i] = 0.07780 * R * c.Tc / c.Pc
    aij = np.sqrt(np.outer(ai, ai)) * (1.0 - kij)
    a = z @ aij @ z
    b = z @ bi
    # da/dT
    daij = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            daij[i, j] = (1.0 - kij[i, j]) * 0.5 * (
                np.sqrt(ai[j] / ai[i]) * dai[i] + np.sqrt(ai[i] / ai[j]) * dai[j])
    da = z @ daij @ z
    return ai, bi, aij, a, b, da


def _kij_matrix(comps):
    n = len(comps)
    k = np.zeros((n, n))
    if n == 2:
        k[0, 1] = k[1, 0] = KIJ_NH3_H2O
    return k


def _Z_roots(A, B):
    r = np.roots([1.0, -(1.0 - B), A - 3 * B ** 2 - 2 * B, -(A * B - B ** 2 - B ** 3)])
    r = np.array([x.real for x in r if abs(x.imag) < 1e-10 and x.real > B])
    return np.sort(r)


def phase_props(comps, z, T, P, phase):
    """Proprietes d'une phase ('L' ou 'V') : Z, ln phi_i, h [J/mol], s [J/mol/K]."""
    z = np.asarray(z, float)
    kij = _kij_matrix(comps)
    ai, bi, aij, a, b, da = _mix(comps, z, T, kij)
    A = a * P / (R * T) ** 2
    B = b * P / (R * T)
    roots = _Z_roots(A, B)
    Z = roots[0] if phase == "L" else roots[-1]
    L = np.log((Z + (1 + SQ2) * B) / (Z + (1 - SQ2) * B))
    s_ai = aij @ z
    lnphi = (bi / b * (Z - 1) - np.log(Z - B)
             - A / (2 * SQ2 * B) * (2 * s_ai / a - bi / b) * L)
    Hdep = R * T * (Z - 1) + (T * da - a) / (2 * SQ2 * b) * L
    Sdep = R * np.log(Z - B) + da / (2 * SQ2 * b) * L
    h0 = sum(z[i] * comps[i].h0(T) for i in range(len(comps)))
    s0 = sum(z[i] * comps[i].s0(T) for i in range(len(comps)))
    smix = -R * sum(zi * np.log(zi) for zi in z if zi > 0)
    s = s0 - R * np.log(P / PREF) + smix + Sdep
    return dict(Z=Z, lnphi=lnphi, h=h0 + Hdep, s=s, nroots=len(roots))


# ------------------------------------------------------------------
# Corps pur : saturation
# ------------------------------------------------------------------
def psat(c, T):
    """Pression de saturation [Pa] par egalite des fugacites."""
    P = c.Pc * np.exp(5.373 * (1 + c.w) * (1 - c.Tc / T))
    for _ in range(200):
        try:
            L = phase_props([c], [1.0], T, P, "L")
            V = phase_props([c], [1.0], T, P, "V")
        except Exception:
            P *= 0.9
            continue
        d = L["lnphi"][0] - V["lnphi"][0]
        P *= np.exp(d)
        if abs(d) < 1e-12:
            break
    return P


def tsat(c, P):
    return brentq(lambda T: psat(c, T) - P, 200.0, c.Tc - 1.0, xtol=1e-10)


def pure_state_PT(c, T, P, phase):
    p = phase_props([c], [1.0], T, P, phase)
    return dict(T=T, P=P, h=p["h"] / c.MW, s=p["s"] / c.MW, x=0.0 if phase == "L" else 1.0)


def pure_sat_PQ(c, P, q):
    T = tsat(c, P)
    L = pure_state_PT(c, T, P, "L"); V = pure_state_PT(c, T, P, "V")
    return dict(T=T, P=P, h=(1 - q) * L["h"] + q * V["h"],
                s=(1 - q) * L["s"] + q * V["s"], x=q), L, V


def pure_state_PX(c, P, key, target):
    """Flash P-h ou P-s pour un corps pur ; h, s en kJ/kg/ kJ/kg/K (base massique)."""
    st, L, V = pure_sat_PQ(c, P, 0.0)
    Ts = L["T"]
    if L[key] <= target <= V[key]:
        q = (target - L[key]) / (V[key] - L[key])
        return dict(T=Ts, P=P, h=(1 - q) * L["h"] + q * V["h"],
                    s=(1 - q) * L["s"] + q * V["s"], x=q)
    if target < L[key]:
        f = lambda T: pure_state_PT(c, T, P, "L")[key] - target
        T = brentq(f, 200.0, Ts, xtol=1e-12); ph = "L"
    else:
        f = lambda T: pure_state_PT(c, T, P, "V")[key] - target
        T = brentq(f, Ts, 600.0, xtol=1e-12); ph = "V"
    return pure_state_PT(c, T, P, ph)


# ------------------------------------------------------------------
# Melange : flash P-T (Rachford-Rice + substitutions successives)
# ------------------------------------------------------------------
def _rr(z, K):
    f = lambda b: np.sum(z * (K - 1) / (1 + b * (K - 1)))
    if f(0.0) <= 0:
        return 0.0
    if f(1.0) >= 0:
        return 1.0
    return brentq(f, 0.0, 1.0, xtol=1e-14)


def _stability_K(comps, z, T, P):
    """Test de stabilite de Michelsen (TPD). Retourne des K initiaux si la charge
    est instable, sinon None."""
    n = len(z)
    best = None
    for ph in ("L", "V"):
        try:
            p = phase_props(comps, z, T, P, ph)
        except Exception:
            continue
        g = np.sum(z * (np.log(z) + p["lnphi"]))
        if best is None or g < best[0]:
            best = (g, ph, p)
    _, ph_feed, pf = best
    d = np.log(z) + pf["lnphi"]
    Kw = np.array([c.Pc / P * np.exp(5.373 * (1 + c.w) * (1 - c.Tc / T)) for c in comps])
    cands = []
    for trial_phase, W0 in (("V", z * Kw), ("L", z / Kw)):
        W = W0 / W0.sum()
        W = np.array(W0, float)
        for _ in range(500):
            try:
                lnp = phase_props(comps, W / W.sum(), T, P, trial_phase)["lnphi"]
            except Exception:
                break
            Wn = np.exp(d - lnp)
            if np.max(np.abs(Wn - W) / np.maximum(W, 1e-30)) < 1e-10:
                W = Wn
                break
            W = Wn
        tm = 1.0 - W.sum()
        # tm < 0 : instable ; on ignore la solution triviale W ~ z
        if tm < -1e-8 and np.max(np.abs(W / W.sum() - z)) > 1e-4:
            cands.append((tm, trial_phase, W))
    if not cands:
        return None
    tm, tp, W = min(cands, key=lambda c: c[0])
    # W non normalise : sum(z*K) > 1 (essai vapeur) ou sum(z/K) > 1 (essai liquide)
    return W / z if tp == "V" else z / W


def flash_PT(comps, z, T, P):
    """Retourne dict(beta (fraction molaire vapeur), x, y, h [J/mol], s [J/mol/K])."""
    z = np.asarray(z, float)
    K = _stability_K(comps, z, T, P)
    if K is None:
        best = None
        for ph in ("L", "V"):
            try:
                p = phase_props(comps, z, T, P, ph)
            except Exception:
                continue
            g = np.sum(z * (np.log(z) + p["lnphi"]))
            if best is None or g < best[0]:
                best = (g, ph, p)
        _, ph, p = best
        return dict(beta=1.0 if ph == "V" else 0.0, x=z, y=z, h=p["h"], s=p["s"])
    # --- equilibre : resolution directe (fsolve) des egalites de fugacite ---
    from scipy.optimize import fsolve
    beta0 = _rr(z, K)
    beta0 = min(max(beta0, 1e-6), 1 - 1e-6)
    x0 = z / (1 + beta0 * (K - 1)); x0 /= x0.sum()
    y0 = K * x0; y0 /= y0.sum()

    def unpack(u):
        x1, y1 = u
        x = np.array([x1, 1 - x1]); y = np.array([y1, 1 - y1])
        return x, y

    def resid(u):
        x, y = unpack(u)
        lnL = phase_props(comps, x, T, P, "L")["lnphi"]
        lnV = phase_props(comps, y, T, P, "V")["lnphi"]
        return np.log(x) + lnL - np.log(y) - lnV          # ln(fL/fV) = 0

    sol = None
    for guess in ([x0[0], y0[0]], [0.35, 0.995], [0.2, 0.99], [0.45, 0.999]):
        try:
            u, info, ier, _ = fsolve(resid, guess, full_output=True, xtol=1e-13)
        except Exception:
            continue
        x, y = unpack(u)
        if (ier == 1 and 0 < u[0] < u[1] < 1 and u[0] < z[0] < u[1]
                and np.max(np.abs(resid(u))) < 1e-9):
            sol = u
            break
    if sol is None:
        raise RuntimeError("flash P-T du melange non converge")
    x, y = unpack(sol)
    beta = (z[0] - x[0]) / (y[0] - x[0])
    pl = phase_props(comps, x, T, P, "L"); pv = phase_props(comps, y, T, P, "V")
    return dict(beta=beta, x=x, y=y,
                h=(1 - beta) * pl["h"] + beta * pv["h"],
                s=(1 - beta) * pl["s"] + beta * pv["s"])


def mixture_state_mass(comps, z, T, P):
    """h [kJ/kg], s [kJ/kg/K], fraction vapeur molaire, MW moyen [g/mol]."""
    z = np.asarray(z, float)
    MW = sum(z[i] * comps[i].MW for i in range(len(comps)))
    f = flash_PT(comps, z, T, P)
    return dict(T=T, P=P, h=f["h"] / MW, s=f["s"] / MW, beta=f["beta"], MW=MW, flash=f)


def mixture_T_for_h(comps, z, P, h_target, Tlo, Thi):
    """Temperature de sortie telle que h(T,P) = h_target [kJ/kg]."""
    return brentq(lambda T: mixture_state_mass(comps, z, T, P)["h"] - h_target, Tlo, Thi, xtol=1e-10)


def liquid_density_nh3(T):
    """Densite liquide NH3 [kg/m3], DIPPR 105 avec les constantes du fichier DWSIM."""
    A, B, C, D = 4.0518, 0.27129, 405.4, 0.31349
    return A / B ** (1 + (1 - T / C) ** D) * NH3.MW
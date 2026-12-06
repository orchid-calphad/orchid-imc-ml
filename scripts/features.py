"""Composition features for the 69-feature enthalpy and 70-feature entropy models.

60 elemental-property summaries: for 20 Magpie properties, the composition-
   weighted mean, the absolute difference |p_A - p_B| and the weighted standard
   deviation sqrt(sum_i x_i (p_i - mean)^2) = sqrt(x_A x_B) |p_A - p_B|.
6 stoichiometric descriptors: minority fraction, |x_A - x_B|, L2, L3 and L5
   norms of the fractions, ideal configurational entropy -R sum x ln x.
3 thermodynamic descriptors:
   * Miedema chemical enthalpy of an ordered compound (gamma = 8), kJ/mol-atom,
     computed here from matminer's Miedema.csv parameters with the standard
     de Boer et al. formulation (transition-metal classification by element
     group; R term only for transition/non-transition pairs; hypothetical-
     metal transformation enthalpy H_trans added). matminer's own featurizer
     classifies elements by valence count (Al counts as a transition metal),
     which gives a positive enthalpy for Al3Ni, so it is not used.
   * Bartel et al. (Nat. Commun. 9, 4168, 2018) G^delta(T) at 298.15 K,
     G^d = (-2.48e-4 ln V - 8.94e-5 m/V) T + 0.181 ln T - 0.882  [eV/atom],
     with V the composition-weighted Miedema molar volume (A^3/atom) and m a
     composition-weighted pairwise reduced mass sum_ij x_i x_j m_i m_j/(m_i+m_j)
     (Bartel's exact reduced-mass definition is not reproduced), in kJ/mol-atom.
   * The matching entropy proxy S^d = -dG^d/dT, J/mol-atom/K.
Entropy model only: composition-weighted SER entropy of the elements at 298.15 K,
   S_SER = sum x_i S_i, from the hull's element_reference (S_i = -G_i/T).
"""
import os

import matminer
import numpy as np
import pandas as pd
from matminer.utils.data import MagpieData
from pymatgen.core import Element

R = 8.31446261815324
EV_TO_KJ = 96.485332
MAGPIE_PROPS = ["MendeleevNumber", "AtomicWeight", "MeltingT", "Column", "Row", "CovalentRadius",
                "Electronegativity", "NsValence", "NpValence", "NdValence", "NfValence", "NValence",
                "NsUnfilled", "NpUnfilled", "NdUnfilled", "NfUnfilled", "NUnfilled", "GSvolume_pa",
                "GSmagmom", "SpaceGroupNumber"]   # Magpie's 22 minus Number and GSbandgap
_MIED = pd.read_csv(os.path.join(os.path.dirname(matminer.__file__), "utils/data_files/Miedema.csv"),
                    keep_default_na=False, na_values=[""]).set_index("element")
_MAGPIE = MagpieData()


def is_transition(sym):
    el = Element(sym)
    return el.is_transition_metal and el.group != 12 or el.is_lanthanoid or el.is_actinoid \
        or sym in ("Sc", "Y", "La", "Lu")


def miedema_inter(a, b, xa, xb, gamma=8.0):
    """Chemical formation enthalpy of an ordered compound, kJ/mol-atom."""
    pa, pb = _MIED.loc[a], _MIED.loc[b]
    va, vb = pa.molar_volume, pb.molar_volume
    phi_a, phi_b = pa.electronegativity, pb.electronegativity
    na, nb = pa.electron_density, pb.electron_density
    tm_a, tm_b = is_transition(a), is_transition(b)
    if tm_a and tm_b:
        P, RP = 14.1, 0.0
    elif not tm_a and not tm_b:
        P, RP = 10.6, 0.0
    else:
        P, RP = 12.35, pa.R_const * pb.R_const
    QP = 9.4
    # volume correction for charge transfer (iterate once on surface fractions)
    def surf(va23, vb23):
        cs_a = xa * va23 / (xa * va23 + xb * vb23)
        return cs_a, 1 - cs_a
    va23, vb23 = va ** (2 / 3), vb ** (2 / 3)
    cs_a, cs_b = surf(va23, vb23)
    f_ab = cs_b * (1 + gamma * (cs_a * cs_b) ** 2)
    f_ba = cs_a * (1 + gamma * (cs_a * cs_b) ** 2)
    va23 = va23 * (1 + pa.a_const * f_ab * (phi_a - phi_b))
    vb23 = vb23 * (1 + pb.a_const * f_ba * (phi_b - phi_a))
    cs_a, cs_b = surf(va23, vb23)
    f_ab = cs_b * (1 + gamma * (cs_a * cs_b) ** 2)
    n13a, n13b = na ** (1 / 3), nb ** (1 / 3)
    h_int = 2 * P * va23 / (1 / n13a + 1 / n13b) * (
        -(phi_a - phi_b) ** 2 + QP * (n13a - n13b) ** 2 - RP)
    return xa * f_ab * h_int + xa * pa.H_trans + xb * pb.H_trans


def bartel(a, b, xa, xb, T=298.15):
    pa, pb = _MIED.loc[a], _MIED.loc[b]
    v_cm3 = xa * pa.molar_volume + xb * pb.molar_volume
    V = v_cm3 * 1e24 / 6.02214076e23          # A^3/atom
    ma, mb = Element(a).atomic_mass, Element(b).atomic_mass
    m = sum(xi * xj * mi * mj / (mi + mj) for xi, mi in ((xa, ma), (xb, mb)) for xj, mj in ((xa, ma), (xb, mb)))
    slope = -2.48e-4 * np.log(V) - 8.94e-5 * m / V
    g = slope * T + 0.181 * np.log(T) - 0.882
    s = -(slope + 0.181 / T)
    return g * EV_TO_KJ, s * EV_TO_KJ * 1000.0


def featurize(df):
    rows = []
    for a_, b_, xb in zip(df.element_a, df.element_b, df.x):
        a, b = a_.capitalize(), b_.capitalize()
        xa = 1 - xb
        f = {}
        for p in MAGPIE_PROPS:
            pa = _MAGPIE.get_elemental_property(Element(a), p)
            pb = _MAGPIE.get_elemental_property(Element(b), p)
            mean = xa * pa + xb * pb
            f[f"mean_{p}"] = mean
            f[f"absdiff_{p}"] = abs(pa - pb)
            f[f"wstd_{p}"] = np.sqrt(xa * (pa - mean) ** 2 + xb * (pb - mean) ** 2)
        fr = np.array([xa, xb])
        f["stoich_minority"] = fr.min()
        f["stoich_absdiff"] = abs(xa - xb)
        for pn in (2, 3, 5):
            f[f"stoich_L{pn}"] = (fr ** pn).sum() ** (1 / pn)
        f["stoich_Sconf"] = -R * sum(v * np.log(v) for v in fr if v > 0)
        f["miedema_dH_chem"] = miedema_inter(a, b, xa, xb)
        f["bartel_Gdelta"], f["bartel_Sdelta"] = bartel(a, b, xa, xb)
        rows.append(f)
    X = pd.DataFrame(rows, index=df.index)
    assert X.shape[1] == 69, X.shape
    return X

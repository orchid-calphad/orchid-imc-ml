"""Apply the cohort rules and the entropy-label screen; write cohort.csv.

Inputs: data_all_assessments.csv (extract_cohort.py), nk_reference.csv
(nk_reference.py) and tdb_entropy_terms.csv (tdb_entropy_term.py). Every record keeps its ORCHID identifiers (system_id,
assessment, hull_path, hull_sha256, phase, phase_instance, x).

Columns added
  dS_NK_default        sum_i x_i delta_i: the formation entropy a compound
                       written on GHSER functions with no T-linear term would
                       have (non-zero only for magnetic SER elements).
  tdb_nk               the compound's TDB G parameter has no T-linear term and
                       is written on per-element reference functions only
                       (Neumann-Kopp convention; tdb_entropy_term.py).
  flag_S_convention    tdb_nk, or, where the TDB parameter could not be read as a
                       line compound, |dS - dS_NK_default| < 1e-3 J/mol-atom/K
                       (which includes dS = 0).
  flag_no_features     an element lacks Miedema parameters (Am, Np, Te, ...).
  in_H_main / in_S_main  membership of the main cohorts (preferred assessment).
  in_H_all / in_S_all    same rules, every assessment kept (sensitivity run).
"""
import sys

import numpy as np
import pandas as pd

S_TOL = 1e-3
MIEDEMA_MISSING = {"AM", "BR", "CL", "F", "I", "NP", "O", "S", "SE", "TE"}

d = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""])
tt = pd.read_csv(sys.argv[3], keep_default_na=False, na_values=[""])
tt = tt[["assessment", "phase", "tdb_status", "b_J_per_K", "tdb_nk"]]
d = d.merge(tt, on=["assessment", "phase"], how="left")
d.loc[d.evaluation == "single_phase_interval", "tdb_status"] = "interval_evaluation"
d["tdb_status"] = d.tdb_status.fillna("not_read")
d["tdb_nk"] = d.tdb_nk.astype("boolean").fillna(False).astype(bool)
nk = pd.read_csv(sys.argv[2], keep_default_na=False, na_values=[""])
ok = nk[nk.status == "ok"]
modal = ok.assign(r=ok.delta_S.round(3)).groupby("element").r.agg(lambda s: s.mode().iloc[0])
per = {(a, e): v for a, e, v in zip(ok.assessment, ok.element, ok.delta_S)}


def delta(assessment, el):
    if (assessment, el) in per:
        return per[(assessment, el)], "tdb"
    return float(modal.get(el, 0.0)), "modal"


dA = [delta(a, e) for a, e in zip(d.assessment, d.element_a)]
dB = [delta(a, e) for a, e in zip(d.assessment, d.element_b)]
d["delta_S_A"] = [v for v, _ in dA]
d["delta_S_B"] = [v for v, _ in dB]
d["delta_source"] = [f"{s1}/{s2}" for (_, s1), (_, s2) in zip(dA, dB)]
d["dS_NK_default"] = (1 - d.x) * d.delta_S_A + d.x * d.delta_S_B
d["flag_S_zero"] = d.dS_J_per_mol_atom_K.abs() < S_TOL
value_rule = d.flag_S_zero | ((d.dS_J_per_mol_atom_K - d.dS_NK_default).abs() < S_TOL)
d["flag_S_value_rule"] = value_rule
d["flag_S_convention"] = d.tdb_nk | ((d.tdb_status != "ok") & value_rule)
d["flag_no_features"] = d.element_a.isin(MIEDEMA_MISSING) | d.element_b.isin(MIEDEMA_MISSING)
d["S_ser_weighted"] = (1 - d.x) * d.S_ser_A + d.x * d.S_ser_B

base = ~d.flag_nonmetal & ~d.flag_no_features
d["in_H_all"] = base
d["in_S_all"] = base & ~d.flag_S_convention
d["in_H_main"] = d.in_H_all & d.preferred
d["in_S_main"] = d.in_S_all & d.preferred
d.to_csv("cohort.csv", index=False)

for tag in ("main", "all"):
    h, s = d[d[f"in_H_{tag}"]], d[d[f"in_S_{tag}"]]
    print(f"[{tag}] H: {len(h)} records / {h.system_id.nunique()} systems / {h.assessment.nunique()} assessments, "
          f"RE share {h.flag_rare_earth.mean():.3f}; S: {len(s)} / {s.system_id.nunique()}, "
          f"RE share {s.flag_rare_earth.mean():.3f}")
p = d[d.preferred]
print("preferred records:", len(p), "nonmetal:", int(p.flag_nonmetal.sum()),
      "no Miedema params (metal systems):", int((p.flag_no_features & ~p.flag_nonmetal).sum()))
hm = d[d.in_H_main]
print("S-convention in main H cohort:", int(hm.flag_S_convention.sum()),
      "(dS = 0:", int(hm.flag_S_zero.sum()), "; non-zero NK default:",
      int((hm.flag_S_convention & ~hm.flag_S_zero).sum()), ")")
print("  TDB rule vs value rule (main H cohort):")
print(pd.crosstab(hm.tdb_nk, hm.flag_S_value_rule))
print("nonstoichiometric in main:", int(hm.flag_nonstoichiometric.sum()),
      "nonstandard reference:", int(hm.flag_nonstandard_reference.sum()))
print("evaluation:", hm.evaluation.value_counts().to_dict())

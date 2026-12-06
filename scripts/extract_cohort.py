"""Build the binary-compound cohort from ORCHID-Hulls CALPHAD-SGTE (release v2026.10).

Reads the 298.15 K isotherm of every assessment in the catalog (read-only) and
emits one record per intermediate phase instance on the hull.

Definitions:
  * Vertex `enthalpy` / `entropy` are formation quantities per mole of atoms,
    relative to the stable pure-element states of the same database at the same
    T (`reference.kind == calphad_formation_T`, BINARY_HULLS.md section 2.4).
    For SGTE data the stable element state at 298.15 K is the SER state, so
    vertex enthalpy = Delta H_f (TC-SER) and vertex entropy = S - sum x_i S_i(SER).
  * A compound = a phase *instance* (PHASE#n) with at least one vertex at
    0 < x < 1 that does not also occupy x = 0 or x = 1 (terminal solutions are
    excluded) and is not liquid or gas.
  * A line compound has one vertex; its values are taken from that vertex
    (flagged `nonstoichiometric` if x is not a fraction with q <= 100).
    A phase with a homogeneity range has two vertices bounding a single_phase
    interval; it is evaluated at the simplest fraction p/q (q <= 12) inside its
    range, from the single_phase hermite blocks (enthalpy and entropy). If no
    such fraction lies in the range, the vertex with the lowest Gibbs energy is
    used and the record is flagged `nonstoichiometric`.
"""
import argparse
import os
import hashlib
import json
import math
from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path

import pandas as pd

R = 8.31446261815324
T = 298.15
RARE_EARTHS = {"SC", "Y", "LA", "CE", "PR", "ND", "PM", "SM", "EU", "GD", "TB",
               "DY", "HO", "ER", "TM", "YB", "LU"}
# Not metals or metalloids: compounds with these are not "intermetallic".
NONMETALS = {"H", "HE", "C", "N", "O", "F", "NE", "P", "S", "CL", "AR", "SE",
             "BR", "KR", "I", "XE", "RN"}
FRACTION_TOL = 2e-3      # how far outside [x_lo, x_hi] a simple fraction may lie
MAX_DENOM = 12


def hermite_eval(block, x):
    """Evaluate a single_phase block (knots + per-segment cubic in t in [0,1])."""
    knots = block["knots"]
    coeffs = block["hermite"]
    x = min(max(x, knots[0]), knots[-1])
    k = 0
    while k < len(coeffs) - 1 and x > knots[k + 1]:
        k += 1
    h = knots[k + 1] - knots[k]
    t = 0.0 if h == 0 else (x - knots[k]) / h
    c = coeffs[k]
    value = c[0] + c[1] * t + c[2] * t * t + c[3] * t ** 3
    form = block.get("entropy_form")
    if form:
        mix = 0.0
        for p in (x, 1 - x):
            if p > 0:
                mix += p * math.log(p)
        if form["kind"] == "ideal_mixing":
            value += form["RT"] * mix
        elif form["kind"] == "ideal_mixing_entropy":
            value -= form["R"] * mix
        else:
            raise ValueError(form)
    return value


def simplest_fraction(lo, hi):
    best = None
    for q in range(1, MAX_DENOM + 1):
        for p in range(1, q):
            if math.gcd(p, q) != 1:
                continue
            f = p / q
            if lo - FRACTION_TOL <= f <= hi + FRACTION_TOL:
                mid = 0.5 * (lo + hi)
                key = (q, abs(f - mid))
                if best is None or key < best[0]:
                    best = (key, Fraction(p, q))
        if best is not None:
            return best[1]
    return None


def is_liquid_or_gas(phase):
    p = phase.upper()
    return p.startswith("LIQ") or "LIQUID" in p or p.startswith("GAS") or p.endswith("GAS") \
        or p.startswith("IONIC_LIQ") or p == "ION"


def formula(a, b, xb):
    fr = Fraction(xb).limit_denominator(100) if xb is not None else None
    if fr is None:
        return ""
    nb, na = fr.numerator, fr.denominator - fr.numerator
    cap = lambda e: e.capitalize()
    return f"{cap(a)}{'' if na == 1 else na}{cap(b)}{'' if nb == 1 else nb}"


def compounds_from_document(doc):
    iso = doc["isotherms"][0]
    assert abs(iso["temperature_K"] - T) < 1e-6
    assert doc["reference"]["kind"] == "calphad_formation_T"
    a, b = doc["elements"]
    assert doc["x_element"] == b
    verts = iso["vertices"]
    end_instances = {v["phase"] for v in verts if v["x"] <= 0.0 or v["x"] >= 1.0}
    by_inst = defaultdict(list)
    for v in verts:
        if 0.0 < v["x"] < 1.0:
            by_inst[v["phase"]].append(v)
    singles = [iv for iv in iso["intervals"] if iv["kind"] == "single_phase"]
    out = []
    for inst, vs in by_inst.items():
        if inst in end_instances:
            continue
        base = iso.get("phase_instances", {}).get(inst, inst.split("#")[0])
        if is_liquid_or_gas(base):
            out.append(dict(phase_instance=inst, phase=base, skip="liquid_or_gas"))
            continue
        xs = sorted(v["x"] for v in vs)
        lo, hi = xs[0], xs[-1]
        rec = dict(phase_instance=inst, phase=base, x_lo=lo, x_hi=hi,
                   n_vertices=len(vs), degenerate=";".join(
                       sorted({str(d.get("phase", d)) for v in vs for d in v.get("degenerate", [])})))
        if len(vs) == 1:
            v = vs[0]
            rec.update(x=v["x"], dH=v["enthalpy"], dS=v["entropy"], dG=v["energy"],
                       evaluation="vertex")
            # a line compound: its own composition, as a fraction with q <= 100
            fr = Fraction(v["x"]).limit_denominator(100)
            ok = abs(float(fr) - v["x"]) < 1e-4
            rec["nonstoichiometric"] = not ok
            rec["x_stoich"] = float(fr) if ok else float("nan")
        else:
            fr = simplest_fraction(lo, hi)
            iv = next((s for s in singles if s.get("phase") == inst
                       and s["x_lo"] <= lo + 1e-12 and s["x_hi"] >= hi - 1e-12), None)
            if iv is None:
                iv = next((s for s in singles if s.get("phase") == inst), None)
            if fr is not None and iv is not None and iv["x_lo"] - 1e-12 <= float(fr) <= iv["x_hi"] + 1e-12:
                x = float(fr)
                dH = hermite_eval(iv["enthalpy"], x)
                dS = hermite_eval(iv["entropy"], x)
                dG = hermite_eval(iv, x)
                rec.update(x=x, dH=dH, dS=dS, dG=dG, evaluation="single_phase_interval",
                           gibbs_identity_residual=dG - (dH - T * dS))
                rec["nonstoichiometric"] = False
                rec["x_stoich"] = x
            else:
                v = min(vs, key=lambda v: v["energy"])
                if fr is not None:
                    # simple fraction just outside the fitted range: nearest vertex
                    v = min(vs, key=lambda v: abs(v["x"] - float(fr)))
                rec.update(x=v["x"], dH=v["enthalpy"], dS=v["entropy"], dG=v["energy"],
                           evaluation="nearest_vertex" if fr is not None else "min_G_vertex")
                rec["nonstoichiometric"] = fr is None
                rec["x_stoich"] = float(fr) if fr is not None else float("nan")
        out.append(rec)
    return out


def fold_lso(system):
    return int(hashlib.sha256(system.encode()).hexdigest(), 16) % 5


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hulls", default=os.environ.get("HULLS", str(Path(__file__).resolve().parents[1] / "data/hulls")))
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    root = Path(args.hulls)
    cat = json.loads((root / "calphad-sgte/catalog.json").read_text())

    # Modal element-reference energy per element (the SER state at 298.15 K):
    ref_energy = defaultdict(Counter)
    docs = {}
    for s in cat["systems"]:
        doc = json.loads((root / s["path"]).read_text())
        docs[s["assessment"]] = (s, doc)
        for el, r in doc["isotherms"][0]["element_reference"].items():
            ref_energy[el][round(r["energy"], 3)] += 1
    modal = {el: c.most_common(1)[0][0] for el, c in ref_energy.items()}

    rows, skipped = [], Counter()
    for name, (s, doc) in sorted(docs.items()):
        a, b = doc["elements"]
        refs = doc["isotherms"][0]["element_reference"]
        nonstd = [el for el, r in refs.items() if abs(r["energy"] - modal[el]) > 1.0]
        for rec in compounds_from_document(doc):
            if "skip" in rec:
                skipped[rec["skip"]] += 1
                continue
            xb = rec["x_stoich"] if not math.isnan(rec["x_stoich"]) else None
            rows.append(dict(
                system_id=doc["system_id"], assessment=name, preferred=s["preferred"],
                hull_path=s["path"], hull_sha256=s["sha256"],
                source_tdb=doc["provenance"]["source_path"],
                element_a=a, element_b=b, x_element=b,
                phase=rec["phase"], phase_instance=rec["phase_instance"],
                x=rec["x"], x_lo=rec["x_lo"], x_hi=rec["x_hi"], n_vertices=rec["n_vertices"],
                formula=formula(a, b, xb), evaluation=rec["evaluation"],
                dH_kJ_per_mol_atom=rec["dH"] / 1000.0,
                dS_J_per_mol_atom_K=rec["dS"],
                dG_kJ_per_mol_atom=rec["dG"] / 1000.0,
                gibbs_identity_residual_J=rec.get("gibbs_identity_residual", float("nan")),
                S_ser_A=-refs[a]["energy"] / T, S_ser_B=-refs[b]["energy"] / T,
                ref_phase_A=refs[a]["phase"], ref_phase_B=refs[b]["phase"],
                flag_nonstoichiometric=rec["nonstoichiometric"],
                flag_nonstandard_reference=bool(nonstd),
                flag_nonmetal=bool({a, b} & NONMETALS),
                flag_rare_earth=bool({a, b} & RARE_EARTHS),
                degenerate_with=rec["degenerate"],
                hull_flags=";".join(doc["flags"]),
                fold_lso=fold_lso(doc["system_id"]),
            ))
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print(f"{len(df)} compound records from {df.system_id.nunique()} systems, "
          f"{df.assessment.nunique()} assessments; skipped {dict(skipped)}")
    print("modal element-reference energies (J/mol):", {k: modal[k] for k in sorted(modal)})


if __name__ == "__main__":
    main()

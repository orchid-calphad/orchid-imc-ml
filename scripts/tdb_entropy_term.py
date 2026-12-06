"""Read the T-linear term of each stoichiometric compound's Gibbs parameter.

For a phase with exactly one G parameter whose constituent array has one
species per sublattice (a line compound), the parameter is written as
    G = sum_k c_k FUNC_k + a + b*T  (+ possibly other T terms)
and the compound follows the Neumann-Kopp convention (formation entropy fixed
by the reference functions alone) when b = 0, there is no other explicit T
dependence, and sum_k c_k equals the number of atoms per formula unit (the
functions are per-element references, not a fitted compound Cp function such
as GMG2SI). Output: one row per (assessment, phase).
"""
import json
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")
TDB_ROOT = Path(os.environ.get("TDB_ROOT", Path(__file__).resolve().parents[1]))
HULLS = Path(os.environ.get("HULLS", Path(__file__).resolve().parents[1] / "data/hulls"))


def analyse(args):
    path, phases = args
    import symengine
    from pycalphad import Database, variables as v
    doc = json.loads((HULLS / path).read_text())
    prov = doc["provenance"]
    out = []
    try:
        db = Database(str(TDB_ROOT / prov["source_path"]))
    except Exception as exc:  # noqa: BLE001
        return [dict(assessment=prov["assessment"], phase=p, tdb_status=f"parse_error") for p in phases]
    for ph in phases:
        rec = dict(assessment=prov["assessment"], phase=ph)
        try:
            _one(db, ph, rec, symengine, v, doc["elements"])
        except Exception as exc:  # noqa: BLE001
            rec["tdb_status"] = f"error:{type(exc).__name__}:{exc}"[:80]
        out.append(rec)
    return out


LATTICE_TOKENS = sorted(["HSER", "SER", "DHCP", "CBCC", "CUB", "BCC", "FCC", "HCP", "LIQUID", "LIQ",
                         "DIAM", "DIA", "BCT", "RHOMB", "ORTHO", "ORT", "TET", "GRAPH", "GRA", "GAS",
                         "HEX", "A12", "A13", "A15", "A1", "A2", "A3", "A4", "A5", "A6", "A7", "A8",
                         "A9", "A11", "A20"], key=len, reverse=True)


def is_elemental(name, elements):
    """True for a per-element reference function (GHSERAL, GBCCAL, GALFCC, ...)."""
    rest = name.upper()
    if not rest.startswith("G"):
        return False
    rest = rest[1:]
    for tok in LATTICE_TOKENS:
        rest = rest.replace(tok, "")
    if any(ch.isdigit() for ch in rest):
        return False
    return any(rest in (el, el * 2) for el in elements)


def branch_at_298(expr, symengine, v):
    if isinstance(expr, symengine.Piecewise):
        pieces = expr.args
        for i in range(0, len(pieces), 2):
            try:
                if bool(pieces[i + 1].subs({v.T: 298.15, v.P: 101325.0})):
                    return pieces[i]
            except Exception:  # noqa: BLE001
                continue
        return pieces[0]
    return expr


def _one(db, ph, rec, symengine, v, elements):
    params = [p for p in db._parameters.all()
              if p["phase_name"] == ph and p["parameter_type"] == "G"]
    if ph not in db.phases or len(params) != 1:
        rec["tdb_status"] = f"not_line_compound({len(params)} G params)"
        return
    p = params[0]
    consts = p["constituent_array"]
    if any(len(s) != 1 for s in consts) or any(str(list(s)[0]) == "VA" for s in consts):
        rec["tdb_status"] = "not_line_compound(constituents)"
        return
    sites = sum(float(s) for s in db.phases[ph].sublattices)
    T = v.T
    expr = branch_at_298(p["parameter"], symengine, v)
    # expand compound-specific functions (GAG2MG5, GALPT, ...) until only
    # per-element reference functions remain
    for _ in range(10):
        comp = [s for s in expr.free_symbols if str(s) not in ("T", "P")
                and not is_elemental(str(s), elements)]
        if not comp:
            break
        expr = expr.xreplace({s: branch_at_298(db.symbols[str(s)], symengine, v) for s in comp
                              if str(s) in db.symbols})
    expr = symengine.expand(expr)
    funcs = [s for s in expr.free_symbols if str(s) not in ("T", "P")]
    if any(not is_elemental(str(f), elements) for f in funcs):
        rec["tdb_status"] = "unresolved_function"
        return
    coeff_sum = 0.0
    rest = expr
    for f in funcs:
        c = expr.coeff(f)
        if getattr(c, "free_symbols", set()):
            rec["tdb_status"] = "nonlinear_in_functions"
            return
        coeff_sum += float(c)
        rest = rest - c * f
    rest = symengine.expand(rest)
    if T in getattr(rest, "free_symbols", set()):
        f = symengine.Lambdify([T], [rest])
        g = [float(f(t)[0]) for t in (298.15, 600.0, 1200.0)]
        b = (g[1] - g[0]) / (600.0 - 298.15)
        has_other_T = abs((g[2] - g[1]) / 600.0 - b) > 1e-9 * max(1.0, abs(b))
        a = g[0] - b * 298.15
    else:
        a, b, has_other_T = float(rest), 0.0, False
    rec.update(tdb_status="ok", sites=sites, func_coeff_sum=coeff_sum, a_J=a, b_J_per_K=b,
               other_T_terms=has_other_T,
               tdb_nk=(abs(b) < 1e-12 and not has_other_T and abs(coeff_sum - sites) < 1e-9),
               expr=str(p["parameter"])[:160])


def main():
    d = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""])
    d = d[d.evaluation != "single_phase_interval"]
    jobs = [(path, sorted(g.phase.unique())) for path, g in d.groupby("hull_path")]
    rows = []
    with ProcessPoolExecutor(8) as ex:
        for res in ex.map(analyse, jobs, chunksize=4):
            rows.extend(res)
    df = pd.DataFrame(rows)
    df.to_csv(sys.argv[2], index=False)
    print(df.tdb_status.value_counts().head(8).to_dict())
    okk = df[df.tdb_status == "ok"]
    print("line compounds parsed:", len(okk), "NK (b=0):", int(okk.tdb_nk.sum()),
          "other T terms:", int(okk.other_T_terms.sum()))


if __name__ == "__main__":
    main()

"""Per-assessment Neumann-Kopp default entropy offsets.

A stoichiometric compound written as G = sum_i n_i GHSER_i + a + b*T has a
formation entropy relative to the stable elements of
    dS = sum_i x_i [S(GHSER_i) - S(ref_i)] - b/n,
so with no T-linear term (b = 0, the Neumann-Kopp convention) dS is not zero
when an element's stable state carries a magnetic contribution that GHSER
excludes (Fe, Co, Ni, ...). This script evaluates delta_i = S(GHSER_i) - S(ref_i)
at 298.15 K for each element of each assessment, from the source TDB that the
hull document names (checked by SHA-256), so the convention-fixed value can be
screened. S(ref_i) = -G_ref/T from the hull's element_reference (H_SER = 0).
"""
import hashlib
import json
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

warnings.filterwarnings("ignore")
T = 298.15
TDB_ROOT = Path(os.environ.get("TDB_ROOT", Path(__file__).resolve().parents[1]))
HULLS = Path(os.environ.get("HULLS", Path(__file__).resolve().parents[1] / "data/hulls"))


def one(path):
    import symengine
    from pycalphad import Database, variables as v
    doc = json.loads((HULLS / path).read_text())
    prov = doc["provenance"]
    tdb = TDB_ROOT / prov["source_path"]
    out = []
    if not tdb.exists():
        return [dict(assessment=prov["assessment"], element=e, status="tdb_missing") for e in doc["elements"]]
    sha_ok = hashlib.sha256(tdb.read_bytes()).hexdigest() == prov["source_sha256"]
    try:
        db = Database(str(tdb))
    except Exception as exc:  # noqa: BLE001
        return [dict(assessment=prov["assessment"], element=e, status=f"parse_error:{exc}") for e in doc["elements"]]
    for el, ref in doc["isotherms"][0]["element_reference"].items():
        name = f"GHSER{el}"
        rec = dict(assessment=prov["assessment"], element=el, tdb_sha256_ok=sha_ok,
                   ref_phase=ref["phase"], S_ref=-ref["energy"] / T)
        if name not in db.symbols:
            rec.update(status="no_GHSER_function")
            out.append(rec)
            continue
        try:
            expr = db.symbols[name]
            for _ in range(20):
                free = {str(x) for x in expr.free_symbols} - {"T", "P"}
                if not free:
                    break
                expr = expr.xreplace({symengine.Symbol(n): db.symbols[n] for n in free if n in db.symbols})
            f = symengine.Lambdify([v.T, v.P], [expr])
            h = 1e-4
            g0, g1, g2 = (float(f(T + k * h, 101325.0)[0]) for k in (0, 1, 2))
            S = -(-3 * g0 + 4 * g1 - g2) / (2 * h)       # one-sided (range starts at 298.15)
            rec.update(status="ok", G_ghser=g0, S_ghser=S, H_ghser=g0 + T * S,
                       delta_S=S - rec["S_ref"], delta_H=g0 + T * S)
        except Exception as exc:  # noqa: BLE001
            rec.update(status=f"eval_error:{exc}")
        out.append(rec)
    return out


def main():
    cohort = pd.read_csv(sys.argv[1])
    paths = sorted(cohort.hull_path.unique())
    rows = []
    with ProcessPoolExecutor(8) as ex:
        for res in ex.map(one, paths, chunksize=4):
            rows.extend(res)
    df = pd.DataFrame(rows)
    df.to_csv(sys.argv[2], index=False)
    print(df.status.value_counts().to_dict(), "sha ok:", df.get("tdb_sha256_ok", pd.Series()).mean())
    ok = df[df.status == "ok"]
    print(ok.assign(d=ok.delta_S.round(3)).groupby("element").d.agg(["min", "max"]).query("max.abs() > 1e-3 or min.abs() > 1e-3"))


if __name__ == "__main__":
    main()

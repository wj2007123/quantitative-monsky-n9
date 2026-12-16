"""Exact symbolic elimination in SymPy to derive the exact minimal polynomial P(r) = 0."""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.audit_record import load_spec_from_json
from src.symbolic_cert import eval_topology_in_number_field, polish_two_level_mpmath
from src.verifier import RealNumberField, verify_exact_algebraic


def symbolic_areas(spec):
    """Return SymPy expressions for all 9 triangle areas as functions of symbols u0..u6."""
    u_syms = sp.symbols(f"u0:{spec.n_params}")
    coords = {
        0: (sp.Integer(0), sp.Integer(0)),
        1: (sp.Integer(1), sp.Integer(0)),
        2: (sp.Integer(1), sp.Integer(1)),
        3: (sp.Integer(0), sp.Integer(1)),
    }
    for idx, kind, off in spec._param_slices:
        if kind == "free":
            coords[idx] = (u_syms[off], u_syms[off + 1])

    if spec._acyclic_order is not None:
        for idx, a, b, off in spec._acyclic_order:
            lam = u_syms[off]
            om = 1 - lam
            coords[idx] = (
                sp.expand(om * coords[a][0] + lam * coords[b][0]),
                sp.expand(om * coords[a][1] + lam * coords[b][1]),
            )
    else:
        raise NotImplementedError("Cyclic symbolic solve not yet wired here")

    areas = []
    for i, j, k in spec.triangles:
        p0, p1, p2 = coords[i], coords[j], coords[k]
        a = sp.Rational(1, 2) * ((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]))
        areas.append(sp.factor(sp.expand(a)))
    return u_syms, coords, areas


def solve_record_symbolically(json_path: str) -> None:
    with open(json_path, "r", encoding="utf-8") as fh:
        data = json.load(fh)
    spec = load_spec_from_json(data)
    is_high = data["two_level_pattern"]
    h_cnt = sum(is_high)
    print(f"=== SYMBOLIC ELIMINATION: {spec.name} (H={h_cnt}, L={9 - h_cnt}) ===")
    for i, nd in enumerate(spec.nodes):
        print(f"  node {i:2d}: kind={nd.kind:6s} a={nd.a:2d} b={nd.b:2d} name={nd.name}")

    u_syms, coords, areas = symbolic_areas(spec)
    r_sym = sp.Symbol("r")
    H_expr = (1 + (9 - h_cnt) * r_sym) / 9
    L_expr = (1 - h_cnt * r_sym) / 9

    print("\nSymbolic area equations:")
    eqs = []
    for idx, (a_expr, ih) in enumerate(zip(areas, is_high)):
        tgt = H_expr if ih else L_expr
        lbl = "H" if ih else "L"
        print(f"  T{idx+1} ({lbl}) {spec.triangles[idx]}: {a_expr}")
        eqs.append(sp.together(a_expr - tgt))

    # Iteratively solve linear-in-one-variable equations!
    subs_map = {}
    rem_eqs = [sp.numer(e) for e in eqs[:8]]  # 8 independent eqs (sum is identically 1)
    rem_vars = list(u_syms)

    for _step in range(10):
        progressed = False
        # Re-simplify remaining equations
        rem_eqs = [sp.factor(sp.numer(sp.together(e.subs(subs_map)))) for e in rem_eqs]
        rem_eqs = [e for e in rem_eqs if e != 0]
        # Look for an equation linear in some variable v (preferring fewest other variables!)
        best_choice = None
        for ei, eq in enumerate(rem_eqs):
            vs_in = [v for v in rem_vars if v in eq.free_symbols]
            for v in vs_in:
                poly_v = sp.Poly(eq, v)
                if poly_v.degree() == 1:
                    score = (len(vs_in), len(str(eq)))
                    if best_choice is None or score < best_choice[0]:
                        best_choice = (score, ei, v, poly_v)
        if best_choice is not None:
            _, ei, v, poly_v = best_choice
            c1, c0 = poly_v.all_coeffs()
            sol_v = sp.cancel(-c0 / c1)
            print(f"\n  Eliminated {v} from eq {ei}: {v} = {sol_v}")
            subs_map[v] = sol_v
            # Also back-substitute into existing subs_map
            for k in list(subs_map.keys()):
                if k != v:
                    subs_map[k] = sp.cancel(subs_map[k].subs(v, sol_v))
            rem_vars.remove(v)
            rem_eqs.pop(ei)
            progressed = True
        if not progressed:
            break

    rem_eqs = [sp.factor(sp.numer(sp.together(e.subs(subs_map)))) for e in rem_eqs]
    rem_eqs = [e for e in rem_eqs if e != 0]
    print(f"\nRemaining variables ({len(rem_vars)}): {rem_vars}")
    print(f"Remaining equations ({len(rem_eqs)}):")
    for i, e in enumerate(rem_eqs):
        print(f"  rem[{i}] (deg in vars {[sp.Poly(e, v).degree() for v in rem_vars]}): len={len(str(e))}")

    # Eliminate remaining 1 variable via resultant if len(rem_vars) == 1 and len(rem_eqs) == 2
    final_poly = None
    if len(rem_vars) == 0 and len(rem_eqs) == 1:
        final_poly = rem_eqs[0]
    elif len(rem_vars) == 1 and len(rem_eqs) >= 2:
        v = rem_vars[0]
        print(f"\nComputing exact resultant in {v} ...")
        res = sp.resultant(rem_eqs[0], rem_eqs[1], v)
        final_poly = sp.factor(res)
    elif len(rem_vars) == 2 and len(rem_eqs) >= 3:
        v0, v1 = rem_vars[0], rem_vars[1]
        print(f"\nComputing iterated resultant in {v0}, {v1} ...")
        r01 = sp.factor(sp.resultant(rem_eqs[0], rem_eqs[1], v0))
        r02 = sp.factor(sp.resultant(rem_eqs[0], rem_eqs[2], v0))
        final_poly = sp.factor(sp.resultant(r01, r02, v1))

    if final_poly is not None:
        # Factor over Q and identify the unique factor vanishing at numeric r!
        u_fl = [float(s) for s in data["u_hp_45dps"]]
        conv, u_mp, r_mp = polish_two_level_mpmath(spec, u_fl, is_high, dps=140)
        assert conv
        _, factors = sp.factor_list(sp.Poly(final_poly, r_sym, domain=sp.QQ))
        print(f"\nFound {len(factors)} irreducible factor(s) in r:")
        with mp.workdps(140):
            chosen = None
            for fac_p, mult in factors:
                prim = fac_p.primitive()[1]
                coeffs_asc = list(reversed([int(c) for c in prim.all_coeffs()]))
                if coeffs_asc[-1] < 0:
                    coeffs_asc = [-c for c in coeffs_asc]
                val = abs(mp.fsum(coeffs_asc[k] * mp.power(r_mp, k) for k in range(len(coeffs_asc))))
                print(f"  deg={len(coeffs_asc)-1} (mult={mult}) |P(r)|={mp.nstr(val, 6)}  coeffs_asc={coeffs_asc}")
                if val < mp.power(10, -100):
                    chosen = coeffs_asc
        if chosen is not None:
            print(f"\n>>> EXACT IRREDUCIBLE MINIMAL POLYNOMIAL (deg={len(chosen)-1}):")
            terms = []
            for k in range(len(chosen) - 1, -1, -1):
                c = chosen[k]
                if c == 0:
                    continue
                terms.append(f"{c:+d}*r^{k}" if k > 1 else (f"{c:+d}*r" if k == 1 else f"{c:+d}"))
            print("    P(r) =", " ".join(terms))

            # Now certify the ENTIRE dissection in Q(r) if u_k in Q(r) (using PSLQ at 220 dps)!
            conv2, u_mp2, r_mp2 = polish_two_level_mpmath(spec, u_fl, is_high, dps=220)
            deg = len(chosen) - 1
            with mp.workdps(220):
                r_approx = Fraction(int(mp.nint(r_mp2 * 10**20)), 10**20)
            rad = Fraction(1, 10**14)
            nf = RealNumberField(chosen, r_approx - rad, r_approx + rad, verify_irreducible=True)
            with mp.workdps(220):
                basis = [mp.power(r_mp2, k) for k in range(deg)]
                u_nf = []
                all_in_qr = True
                for uk in u_mp2:
                    rel = mp.pslq([uk] + basis, tol=mp.power(10, -160), maxcoeff=10**40)
                    if rel is None or rel[0] == 0:
                        all_in_qr = False
                        break
                    u_nf.append(nf.element([Fraction(-rel[j + 1], rel[0]) for j in range(deg)]))
            print("  All 7 parameters in Q(r):", all_in_qr)
            if all_in_qr:
                tris_nf = eval_topology_in_number_field(spec, u_nf, nf)
                rep_alg = verify_exact_algebraic(tris_nf, nf, expected_n=9, display_dps=45)
                print("  EXACT ALGEBRAIC VERIFICATION IN Q(r):")
                print("  " + rep_alg.summary().replace("\n", "\n  "))
                print("  exact_range == r:", rep_alg.area_range == nf.generator())


if __name__ == "__main__":
    solve_record_symbolically(sys.argv[1])

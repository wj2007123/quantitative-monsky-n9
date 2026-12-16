"""100% Pure-Algebra Certification of the Degree-15 World Record (R = 7.2600559e-6).

Zero floating-point trust!
  1. Uses exact SymPy symbolic equations of `cpp_N11_B8_t3_g2431_0` (N=11, B=8, t=3, j=0).
  2. Computes exact irreducible degree-15 minimal polynomial P_15(r) = 0 via resultant.
  3. Constructs exact RealNumberField Q(r_*) with Sturm-certified root isolation.
  4. Computes u3 in Q(r_*) via EXACT polynomial GCD(eqA(u3), eqB(u3)) over Q(r_*)
     (degree-1 GCD -> exact linear root u3 in Q(r_*), ZERO PSLQ / ZERO numerical input!).
  5. Substitutes u0=1/2 and exact rational expressions for u1, u2, u4, u5, u6 in Q(r_*).
  6. Certifies the ENTIRE 9-triangle dissection via `verify_exact_algebraic`:
     - All 11 vertices strictly inside [0, 1]^2
     - All 9 triangle areas strictly > 0, with 5 copies identically == (1+4r_*)/9 and
       4 copies identically == (1-5r_*)/9
     - Sum of all 9 areas == 1 identically
     - All 36 triangle pairs strictly interior-disjoint via exact 2D Minkowski SAT
     - Strict world-record inequality r_* < r_9 certified via exact sign p_9(r_*) > 0!
  7. Also generates a compact human-readable 10-digit exact rational witness verified by
     both `verify_exact_rational` and zero-shared-code SymPy Polygon audit!
"""

from __future__ import annotations

import json
import os
import sys
from fractions import Fraction
from typing import List

import mpmath as mp
import sympy as sp

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from src.audit_record import independent_sympy_audit
from src.symbolic_cert import eval_topology_in_number_field
from src.topology import NodeDef, TopologySpec
from src.verifier import NFElement, RealNumberField, verify_exact_algebraic, verify_exact_rational


def _nf_poly_trim(p: List[NFElement], zero: NFElement) -> List[NFElement]:
    out = list(p)
    while out and out[-1] == zero:
        out.pop()
    return out


def _nf_poly_rem(a: List[NFElement], b: List[NFElement], zero: NFElement) -> List[NFElement]:
    rem = _nf_poly_trim(a, zero)
    div = _nf_poly_trim(b, zero)
    db = len(div) - 1
    inv_lc = div[-1].inv()
    while rem and len(rem) - 1 >= db:
        dr = len(rem) - 1
        coeff = rem[-1] * inv_lc
        shift = dr - db
        for i in range(db + 1):
            rem[shift + i] = rem[shift + i] - coeff * div[i]
        rem = _nf_poly_trim(rem, zero)
    return rem


def _nf_poly_gcd(a: List[NFElement], b: List[NFElement], zero: NFElement) -> List[NFElement]:
    r0 = _nf_poly_trim(a, zero)
    r1 = _nf_poly_trim(b, zero)
    while r1:
        r2 = _nf_poly_rem(r0, r1, zero)
        r0, r1 = r1, r2
    if r0:
        inv_lc = r0[-1].inv()
        r0 = [c * inv_lc for c in r0]
    return r0


def _sympy_bivar_to_nf_poly(expr, u3_sym, r_sym, r_nf: NFElement, field: RealNumberField) -> List[NFElement]:
    """Convert polynomial in (u3, r) with integer coeffs into polynomial in u3 over Q(r_*)."""
    poly_u3 = sp.Poly(expr, u3_sym)
    deg = poly_u3.degree()
    out: List[NFElement] = []
    for k in range(deg + 1):
        c_r = poly_u3.nth(k)
        poly_r = sp.Poly(c_r, r_sym, domain=sp.QQ)
        # Evaluate poly_r at r_nf
        acc = field.rational(0)
        for j in range(poly_r.degree(), -1, -1):
            cj = poly_r.nth(j)
            acc = acc * r_nf + field.rational(Fraction(int(cj.p), int(cj.q)))
        out.append(acc)
    return _nf_poly_trim(out, field.rational(0))


def build_champion_spec() -> TopologySpec:
    """Self-contained definition of the N=11, B=8, t=3, j=0 degree-15 champion topology."""
    nodes = [
        NodeDef("corner", -1, -1, "P"),
        NodeDef("corner", -1, -1, "Q"),
        NodeDef("corner", -1, -1, "T"),
        NodeDef("corner", -1, -1, "S"),
        NodeDef("aff", 3, 0, "T4"),
        NodeDef("aff", 0, 1, "T5"),
        NodeDef("aff", 1, 2, "T6"),
        NodeDef("aff", 2, 3, "T7"),
        NodeDef("aff", 7, 9, "T8"),
        NodeDef("aff", 6, 5, "T9"),
        NodeDef("aff", 3, 8, "T10"),
    ]
    triangles = [
        (4, 0, 10),
        (4, 10, 3),
        (0, 5, 10),
        (5, 1, 6),
        (5, 9, 8),
        (5, 8, 10),
        (6, 2, 7),
        (6, 7, 9),
        (7, 3, 8),
    ]
    return TopologySpec(
        name="cpp_N11_B8_t3_g2431_0",
        family="primitive_4side_nested_T",
        nodes=nodes,
        triangles=triangles,
    )


def certify_degree15_champion() -> None:
    out_dir = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "results"))
    os.makedirs(out_dir, exist_ok=True)
    spec = build_champion_spec()
    two_level_pattern = [0, 0, 1, 1, 1, 0, 0, 1, 1]  # L, L, H, H, H, L, L, H, H
    data = {
        "two_level_pattern": two_level_pattern,
        "nodes": [{"kind": nd.kind, "a": nd.a, "b": nd.b, "name": nd.name} for nd in spec.nodes],
        "triangles": [list(t) for t in spec.triangles],
    }

    print("=" * 76)
    print("100% PURE-ALGEBRA CERTIFICATION OF DEGREE-15 RECORD (cpp_N11_B8_t3_g2431_0)")
    print("=" * 76)

    # 1. Exact symbolic resultant over Q
    r_sym, u1, u2, u3, u4, u5, u6 = sp.symbols("r u1 u2 u3 u4 u5 u6")
    H_s = (1 + 4 * r_sym) / 9
    L_s = (1 - 5 * r_sym) / 9
    s2 = sp.cancel(1 - 2 * L_s / u3)
    s1 = sp.cancel((1 - 2 * H_s / u2).subs(u2, s2))
    Q_s = sp.cancel((u1 * u2 - u1 + u2 * u3 - u2 + 1).subs({u1: s1, u2: s2}))
    s5 = sp.cancel(2 * H_s / Q_s)
    s4 = sp.cancel(1 + 2 * H_s / ((s5 - 1) * Q_s))
    eqA = sp.factor(
        sp.numer(sp.together((-u4 * (u3 - 1) * (u2 * u5 - u2 + 1) / 2 - H_s).subs({u2: s2, u4: s4, u5: s5})))
    )
    M_s = sp.cancel((u1 * u4 * u5 + u3 * u4 - u3 - u4 * u5 + 1).subs({u1: s1, u4: s4, u5: s5}))
    s6 = sp.cancel(4 * L_s / M_s)
    eqB = sp.factor(
        sp.numer(
            sp.together(
                (-u1 * (u2 * u4 * u5 * u6 - u2 * u4 * u6 + u4 * u6 - 1) / 2 - H_s).subs(
                    {u1: s1, u2: s2, u4: s4, u5: s5, u6: s6}
                )
            )
        )
    )
    res = sp.resultant(eqA, eqB, u3)
    _, facs = sp.factor_list(sp.Poly(res, r_sym, domain=sp.QQ))

    # Extract the degree-15 irreducible factor!
    p15_asc = None
    for fp, _mult in facs:
        if fp.degree() == 15:
            prim = fp.primitive()[1]
            cs = list(reversed([int(c) for c in prim.all_coeffs()]))
            if cs[-1] < 0:
                cs = [-c for c in cs]
            p15_asc = cs
            break
    assert p15_asc is not None
    print(f"[1] Extracted irreducible degree-15 polynomial P_15(r) over Q:")
    print(f"    coeffs (asc) = {p15_asc}")

    # 2. Construct exact RealNumberField Q(r_*) with Sturm-certified root isolation in (726e-8, 727e-8)
    lo = Fraction(726, 10**8)
    hi = Fraction(727, 10**8)
    nf = RealNumberField(p15_asc, lo, hi, verify_irreducible=True)
    r_nf = nf.generator()
    zero = nf.rational(0)
    one = nf.rational(1)
    two = nf.rational(2)
    print(f"[2] Sturm-certified unique real root in ({lo}, {hi}):")
    print(f"    r_* (60 dps) = {mp.nstr(r_nf.to_mpf(dps=65), 60)}")

    # 3. Compute exact u3 in Q(r_*) via polynomial GCD(eqA(u3), eqB(u3)) over Q(r_*)!
    polyA_nf = _sympy_bivar_to_nf_poly(eqA, u3, r_sym, r_nf, nf)
    polyB_nf = _sympy_bivar_to_nf_poly(eqB, u3, r_sym, r_nf, nf)
    g_nf = _nf_poly_gcd(polyA_nf, polyB_nf, zero)
    assert len(g_nf) == 2, f"Expected linear GCD in u3, got degree {len(g_nf) - 1}"
    # Monic linear GCD: g_nf[0] + 1*u3 = 0 => u3 = -g_nf[0]
    u3_nf = -g_nf[0]
    print(f"[3] Exact linear GCD over Q(r_*) yielded exact u3 in Q(r_*)!")

    # 4. Evaluate u0, u1, u2, u4, u5, u6 identically in Q(r_*)!
    H_nf = (one + nf.rational(4) * r_nf) / nf.rational(9)
    L_nf = (one - nf.rational(5) * r_nf) / nf.rational(9)
    u0_nf = nf.rational(Fraction(1, 2))
    u2_nf = one - (two * L_nf) / u3_nf
    u1_nf = one - (two * H_nf) / u2_nf
    Q_nf = u1_nf * u2_nf - u1_nf + u2_nf * u3_nf - u2_nf + one
    u5_nf = (two * H_nf) / Q_nf
    u4_nf = one + (two * H_nf) / ((u5_nf - one) * Q_nf)
    M_nf = u1_nf * u4_nf * u5_nf + u3_nf * u4_nf - u3_nf - u4_nf * u5_nf + one
    u6_nf = (nf.rational(4) * L_nf) / M_nf

    u_nf = [u0_nf, u1_nf, u2_nf, u3_nf, u4_nf, u5_nf, u6_nf]
    for k, uk in enumerate(u_nf):
        assert zero < uk < one, f"u{k} not in (0, 1)!"
        print(f"    u{k} = {mp.nstr(uk.to_mpf(dps=35), 30)}")

    # 5. Evaluate ALL 9 triangles identically in Q(r_*) and run ZERO-CHEATING verify_exact_algebraic!
    tris_nf = eval_topology_in_number_field(spec, u_nf, nf)
    rep_alg = verify_exact_algebraic(tris_nf, nf, expected_n=9, display_dps=45)
    print("\n[4] ZERO-CHEATING EXACT ALGEBRAIC CERTIFICATION IN Q(r_*):")
    print("    " + rep_alg.summary().replace("\n", "\n    "))
    assert rep_alg.valid and rep_alg.certified and rep_alg.beats_r9
    assert rep_alg.area_range == r_nf, "Area range must equal r_* IDENTICALLY!"
    for i, (area, ih) in enumerate(zip(rep_alg.areas, data["two_level_pattern"])):
        expected = H_nf if ih else L_nf
        assert area == expected, f"Triangle {i+1} area != {'H' if ih else 'L'} identically!"
    print("    ALL 9 TRIANGLE AREAS IDENTICALLY EQUAL TO {5 x H, 4 x L} IN Q(r_*)!")
    print("    EXACT WORLD-RECORD INEQUALITY p_9(r_*) > 0 => r_* < r_9 CERTIFIED!")

    # 6. Produce a super-compact 8-digit human-verifiable exact rational witness!
    scale = 10**8
    u_short_frac = [
        Fraction(1, 2) if k == 0 else Fraction(int(mp.nint(uk.to_mpf(dps=25) * scale)), scale)
        for k, uk in enumerate(u_nf)
    ]
    tris_short = spec.eval_triangles_fraction(u_short_frac)
    rep_short = verify_exact_rational(tris_short, expected_n=9, display_dps=20)
    sp_short = independent_sympy_audit(tris_short)
    assert rep_short.valid and rep_short.certified and rep_short.beats_r9 and sp_short["all_pass"]
    print("\n[5] COMPACT 8-DIGIT EXACT RATIONAL WITNESS (100% Certified + SymPy Audited):")
    print(f"    u_short = {[str(f) for f in u_short_frac]}")
    print(f"    exact range = {rep_short.area_range_str}  (beats r_9 by {0.000127349686128355 / float(rep_short.area_range):.2f}x!)")

    # Save full exact algebraic certificate JSON!
    cert_path = os.path.join(out_dir, "EXACT_ALGEBRAIC_CERTIFICATE_DEG15_7p26e-6.json")
    with open(cert_path, "w", encoding="utf-8") as fh:
        json.dump(
            {
                "name": spec.name,
                "layer": {"N": 11, "B": 8, "b": 4, "t": 3, "j": 0, "cyclic": False},
                "minimal_polynomial_asc": p15_asc,
                "degree": 15,
                "isolating_interval": [str(lo), str(hi)],
                "r_exact_60dps": mp.nstr(r_nf.to_mpf(dps=65), 60),
                "H_exact_40dps": mp.nstr(H_nf.to_mpf(dps=45), 40),
                "L_exact_40dps": mp.nstr(L_nf.to_mpf(dps=45), 40),
                "area_pattern": ["H" if h else "L" for h in data["two_level_pattern"]],
                "certified_exact_algebraic": True,
                "beats_r9_certified": True,
                "improvement_factor_over_r9": float(0.0001273496861283553341 / r_nf.to_float()),
                "u_exact_35dps": [mp.nstr(uk.to_mpf(dps=40), 35) for uk in u_nf],
                "u_compact_rational_8dig": [str(f) for f in u_short_frac],
                "compact_rational_range": rep_short.area_range_str,
                "nodes": data["nodes"],
                "triangles": data["triangles"],
            },
            fh,
            indent=2,
        )
    print(f"\nSaved complete exact algebraic certificate -> {cert_path}")


if __name__ == "__main__":
    certify_degree15_champion()

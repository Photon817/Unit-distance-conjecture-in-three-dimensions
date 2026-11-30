#!/usr/bin/env python3
"""Reproduce finite checks for the 2026-11-30 audit without rewriting old feeds.

These checks certify finite arithmetic, not the OPEN A_odd/A_even hypotheses.
Run from any directory; output: evidence/audit_20261130/checks.json.
"""
import csv
import hashlib
import json
import math
from fractions import Fraction
from pathlib import Path

from fcc_lower_bound_check import check_even_class_number, crt_even_split, verify_crt_even
from spherical_autocorrelation_probe import box_dirs, brute_box, brute_points, two_plane_grid_dirs
from weighted_representations import r3_exact

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'evidence' / 'audit_20261130'


def r3_direct(N):
    R = math.isqrt(N)
    return sum(x*x+y*y+z*z == N
               for x in range(-R, R+1)
               for y in range(-R, R+1)
               for z in range(-R, R+1))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    radius = (3/(4*math.pi))**(1/3)
    assert 2*radius < 2
    results = {'date': '2026-11-30', 'scope': 'finite checks, not a proof of restricted-family L-value hypotheses'}
    results['29_fixed_shift_counterexample'] = {
        'box_sides': [4, .5, .5], 'volume': 1, 'shift': [2, 0, 0],
        'box_overlap_exact': '1/2', 'ball_diameter': 2*radius, 'ball_overlap_exact': 0}
    ok, cases = check_even_class_number()
    assert ok and len(cases) == 33
    for row in cases:
        assert r3_direct(row['N']) == row['r3']
    a, modulus, primes, _ = crt_even_split()
    samples = verify_crt_even(a, modulus, primes)
    assert a == 2047 and modulus == 2310 and primes == [3, 5, 7, 11]
    assert len(samples) == 3 and all(row['all_split'] for row in samples)
    results['38_even_class_identity'] = {'cases': len(cases), 'all_pass': True,
        'independent_signed_triple_enumeration': True}
    results['38_finite_CRT'] = {'a': a, 'modulus': modulus, 'odd_primes': primes,
        'samples': samples, 'analytic_sequence_proved': False}
    # Exact ratios to the hypothetical all-small-primes-split product.
    odd_factor = Fraction(1, 1) / (1 + Fraction(1, 2)) / 2
    even_factor = Fraction(1, 2)
    assert odd_factor == Fraction(1, 3)
    results['local_2_factors'] = {'odd_chi2': -1, 'odd_product_ratio': str(odd_factor),
        'even_chi2': 0, 'even_product_ratio': str(even_factor),
        'warning': 'Truncated Euler-product ratios are not global limsup constants.'}
    t = math.sqrt(3)-1
    kappa = 12*math.exp(0.5772156649015329)/math.pi
    C = kappa*(3/(4*math.pi))**(1/3)*t*(4+t)*(2-t)**2/16
    assert abs(4*t**3-24*t+16) < 1e-12
    for j in range(2001):
        x=j/1000
        value=kappa*(3/(4*math.pi))**(1/3)*x*(4+x)*(2-x)**2/16
        assert value <= C + 1e-12
    results['conditional_coefficients'] = {'t': t, 'kappa_reference': kappa,
        'ball_a_eq_1': C, 'fcc_a_eq_1': C*2**(1/3),
        'unconditional_claim': False}
    # For uniform c in S^2, z=<c,v> is uniform on [-1,1].
    cap_checks=[]
    for theta in [0, .1, .5, 1, math.pi/2]:
        z=math.cos(theta)
        probability=((1-z)+(1-z))/2
        assert math.isclose(probability,1-math.cos(theta),abs_tol=1e-15)
        cap_checks.append({'theta': theta, 'double_cap_probability': probability})
    results['39_double_cap_area'] = cap_checks
    small_checks=0
    for B in range(2,7):
        for N in range(1,3*(B-1)**2+1):
            exact=box_dirs(B,N)
            brute,U=brute_box(B,N)
            assert exact == brute and sum(exact.values()) == U
            small_checks+=1
    assert small_checks == 165
    results['small_boxes']={'checks':small_checks,'all_pass':True}
    planes=[]
    for B,M,k in [(8,2,2),(7,1,7),(20,65,50)]:
        pts=[(x,y,z) for x in range(B) for y in range(B) for z in [0,k]]
        full,U=brute_points(pts,M+k*k)
        cross=two_plane_grid_dirs(B,M,k)
        assert all(full.get(v,0) == w for v,w in cross.items())
        Ux=sum(cross.values())
        assert U>=Ux
        if B==7:
            assert U>Ux and (5,5,0) in full
        if B==8:
            assert U==Ux==196
        planes.append({'B':B,'M':M,'k':k,'U_total':U,'U_cross':Ux,'U_same_layer':U-Ux})
    results['39_cross_vs_total']=planes
    pell=[]
    for B,a in [(7,5),(41,29),(239,169)]:
        assert B*B+1 == 2*a*a and a<B
        pell.append({'B':B,'a':a,'squared_distance':B*B+1})
    results['same_layer_Pell_examples']=pell
    # Parity identity does not make finite ball counts exactly half.
    pts=[(x,y,z) for x in range(-3,4) for y in range(-3,4) for z in range(-3,4)
         if x*x+y*y+z*z<=9]
    fcc=[p for p in pts if sum(p)%2==0]
    _,Uz=brute_points(pts,2);_,Ud=brute_points(fcc,2)
    results['finite_fcc_not_exact_half']={'R':3,'N':2,'n_Z':len(pts),'n_D':len(fcc),'U_Z':Uz,'U_D':Ud}
    assert 2*len(fcc)!=len(pts)
    for N in range(1,35):
        R=math.isqrt(N)
        rD=sum(x*x+y*y+z*z==N and (x+y+z)%2==0
               for x in range(-R,R+1) for y in range(-R,R+1) for z in range(-R,R+1))
        assert rD == (r3_exact(N) if N%2==0 else 0)
    results['fcc_parity_checks']={'N_min':1,'N_max':34,'all_pass':True}
    with (ROOT/'evidence/claims_ledger.csv').open(newline='') as f:
        ledger=list(csv.DictReader(f))
    # This audit covers the claims through C94. Later claims may be appended.
    audited_ids = {f'C{i:02d}' for i in range(1, 95)}
    ledger_ids = {row['claim_id'] for row in ledger}
    assert audited_ids <= ledger_ids and len(ledger_ids) == len(ledger)
    assert all(set(row) == set(ledger[0]) and None not in row.values() for row in ledger)
    results['ledger'] = {'rows': len(audited_ids), 'unique_ids': len(audited_ids), 'well_formed': True}
    originals={p.name:hashlib.sha256(p.read_bytes()).hexdigest()
               for p in sorted((OUT/'originals').glob('*.md'))}
    results['original_sha256']=originals
    (OUT/'checks.json').write_text(json.dumps(results,ensure_ascii=False,indent=2)+'\n')
    print('PASS: 165 box cases, 33 class-number cases + independent triples, finite CRT,')
    print('      cross/full layer distinction, fcc parity, conditional coefficients and ledger.')
    print('Analytic A_odd/A_even existence remains OPEN; see audit report.')


if __name__=='__main__':
    main()

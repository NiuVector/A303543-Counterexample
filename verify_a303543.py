#!/usr/bin/env python3
"""
Standalone independent verifier for the counterexample N to Zhi-Wei Sun's
Catalan + Two Squares Conjecture (OEIS A303543 / MathOverflow #301581):
  Every integer n > 1 can be written as a^2 + b^2 + C(k) + C(m)
  with 0 <= a <= b and 0 < k <= m, where C(k) = binomial(2k, k) / (k + 1).

Requirements: Python 3.8+ and sympy.
"""
import math
import sympy

N = 825082858277809191395916718913367003718638445248337058878966523935450134524024378181626316546487931884782910496101119854787654797808796927551039637511149070855997155155423886361731367625569375884883290801800700639485841374745561527726646698417358750508274647474485037811653289322040079692904027029755710114811647002779067377238773749392400239383478528534039287510801452202806581426273682148781498235334508977934509207159120526564167561523046623994114671823499677631777834915607564015267959105323325858149995069295378841095256653302774690982543902884225270710676825099915370176458290056961191052225462907853224831479753218633861867721666199585269625618672609900835670386636554671441486078288083339254149437378485527838886871308475002159639745030882527111096053053944391486923221666227061021143271838219486976305445518399967695441627590682105554658848494187205403471778145812618508904831979176905612055342639545871658605548891189935105789039476598876258214217014432261883351540996305781226783651528537461590420546918594349223076536972534894259439666518947976473027300212248851762650479511497163311288496629555645217936807577828945571424418064228027739

CRT_PRIMES = [3, 7, 11, 19, 23, 31, 43, 47, 59, 67, 71, 79, 83, 103, 107, 127, 131, 139, 151, 163, 167, 179, 191, 199, 211, 223, 227, 239, 251, 263, 271, 283, 307, 311, 331, 347, 359, 367, 379, 383, 419, 431, 439, 443, 463, 467, 479, 487, 491, 499, 503, 523, 547, 563, 571, 587, 599, 607, 619, 631, 643, 647, 659, 683, 691, 719, 727, 739, 743, 751, 787, 811, 823, 827, 839, 859, 863, 883, 887, 907, 911, 919, 947, 967, 971, 983, 991, 1019, 1031, 1039, 1051, 1063, 1087, 1091, 1103, 1123, 1151, 1163, 1171, 1187, 1223, 1231, 1259, 1279, 1283, 1291, 1303, 1307, 1319, 1327, 1367, 1399, 1423, 1427, 1439, 1447, 1451, 1459, 1471, 1483, 1487, 1499, 1511, 1523, 1531, 1543, 1559, 1567, 1571, 1579, 1583, 1607, 1619, 1627, 1663, 1667, 1699, 1723, 1747, 1759, 1783, 1787, 1811, 1823, 1831, 1847, 1867, 1871, 1879, 1907, 1931, 1951, 1979, 1987, 1999, 2003, 2011, 2027, 2039, 2063, 2083, 2087, 2099, 2111, 2131, 2143, 2179, 2203, 2207, 2239, 2243, 2251, 2267, 2287, 2311, 2339, 2347, 2351, 2371, 2383, 2399, 2411, 2423, 2447, 2459, 2467, 2503, 2531, 2539, 2543, 2551, 2579, 2591, 2647, 2659, 2663, 2671]
EXTRA_WITNESSES = {(31, 387): (9931, 1)}

def verify():
    assert N > 1
    # Compute Catalan numbers directly via math.comb
    C = [1]
    k = 1
    while True:
        ck = math.comb(2 * k, k) // (k + 1)
        if ck > N:
            break
        C.append(ck)
        k += 1
    k_max = len(C) - 1
    assert math.comb(2 * (k_max + 1), k_max + 1) // (k_max + 2) > N

    # Verify all witness primes are genuinely prime and == 3 (mod 4)
    all_primes = set(CRT_PRIMES) | {p for p, _ in EXTRA_WITNESSES.values() if p > 2}
    for p in all_primes:
        assert p % 4 == 3 and sympy.isprime(p), f"Invalid witness prime {p}"

    # Precompute C[k] mod 65536 and mod q^2 for CRT primes
    MOD2 = 65536
    N_mod2 = N & (MOD2 - 1)
    C_mod2 = [c & (MOD2 - 1) for c in C]

    # Precompute C[k] mod q^2 for each CRT prime
    q_data = []
    for q in CRT_PRIMES:
        q2 = q * q
        q_data.append((q, q2, N % q2, [c % q2 for c in C]))

    total_pairs = 0
    killed_2adic = 0
    killed_odd = 0

    for k in range(1, k_max + 1):
        ck = C[k]
        ck2 = C_mod2[k]
        for m in range(k, k_max + 1):
            if ck + C[m] > N:
                continue
            total_pairs += 1
            # 1. Fast 2-adic check (exact)
            d2 = (N_mod2 - ck2 - C_mod2[m]) & (MOD2 - 1)
            if d2 != 0:
                tz = (d2 & -d2).bit_length() - 1
                if (MOD2 >> tz) >= 4 and ((d2 >> tz) & 3) == 3:
                    killed_2adic += 1
                    continue
            # 2. Check CRT primes q == 3 (mod 4) for exact v_q(N - C[k] - C[m]) == 1
            obstructed = False
            for q, q2, nq2, cq2 in q_data:
                dq = (nq2 - cq2[k] - cq2[m]) % q2
                if dq != 0 and dq % q == 0:
                    obstructed = True
                    killed_odd += 1
                    break
            if obstructed:
                continue
            # 3. Full exact arbitrary-precision check on X = N - C[k] - C[m]
            X = N - ck - C[m]
            assert X > 0, f"Zero remainder at ({k}, {m})!"
            X_odd = X >> ((X & -X).bit_length() - 1)
            if X_odd % 4 == 3:
                killed_2adic += 1
                continue
            assert (k, m) in EXTRA_WITNESSES, f"Uncovered pair ({k}, {m})!"
            p, expected_e = EXTRA_WITNESSES[(k, m)]
            assert p % 4 == 3 and sympy.isprime(p)
            cnt = 0
            tmp = X
            while tmp % p == 0:
                tmp //= p
                cnt += 1
            assert cnt == expected_e and cnt % 2 == 1, f"Witness failed for ({k}, {m})!"
            killed_odd += 1

    print(f"VERIFIED: A303543(N) = 0 for {len(str(N))}-digit N across all {total_pairs} pairs (1 <= k <= m <= {k_max}).")
    print(f"  2-adic obstructions: {killed_2adic} ({100.0*killed_2adic/total_pairs:.2f}%)")
    print(f"  Odd prime (q == 3 mod 4) obstructions: {killed_odd} ({100.0*killed_odd/total_pairs:.2f}%)")

if __name__ == "__main__":
    verify()

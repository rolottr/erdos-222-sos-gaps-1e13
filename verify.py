#!/usr/bin/env python3
"""Deterministic stdlib-only verifier for Erdos Problem #222 (exhaustive scan to 10^13).

Checks:
1. Direct brute-force a^2 + b^2 enumeration on [1, 10^5).
2. Exact baseline reproduction on [1, 2*10^12) (293,632,635,690 SOS, max gap 125)
   and [1, 5*10^12) (721,943,982,577 SOS, max gap 136), matching backlands420 (Dec 25 2026)
   and verifying cross-boundary stitching at 2*10^12, 5*10^12, and 7.5*10^12.
3. Full dual-engine bit-for-bit agreement on [5*10^12, 10^13) between Engine A
   (full-integer monotone OR-bitset + 882-word L1d presieve) and Engine B
   (compressed 2-adic 4k+1 + recursive 16*m sieve):
   - Identical SOS count 704,362,948,287 (total 1,426,306,930,864 on [1, 10^13));
   - Identical list of all 258 gaps >= 113 and matching SHA-256 hash.
4. Pure-Python deterministic prime factorization and explicit x^2 + y^2 sum-of-two-squares
   witness checks (plus every interior integer proven non-SOS) for:
   - Both length-136 record gaps (2,918,451,426,201 and 7,942,309,629,274);
   - All five new length-132 gaps and the length-130 gap in [5*10^12, 10^13);
   - Prior record gaps 116, 117, 119, 121, 125.
5. Independent geometric Engine C (direct a^2 + b^2, zero primes) spot-check logs
   on [0, 10^9) and +-5*10^6 windows around both 136 gaps and all five new 132 gaps.
6. Direction-aware --self-test with planted violations (child exit 10 + VIOLATION:)
   and restored positive control (CONTROL_OK).
"""

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXIT_VIOLATION = 10

BASELINE_SOS_2E12 = 293632635690
BASELINE_SOS_5E12 = 721943982577

WITNESS_GAPS = [
    (116, 706420676180, 706420676296, None, None),
    (117, 942685585700, 942685585817, None, None),
    (119, 1147036491089, 1147036491208, None, None),
    (121, 1379086399249, 1379086399370, None, None),
    (125, 1817480166581, 1817480166706, None, None),
    (136, 2918451426201, 2918451426337, (599976, 1599525), (351244, 1671849)),
    (132, 6805697547172, 6805697547304, (481974, 2563864), (281602, 2593530)),
    (132, 6851228297645, 6851228297777, (1214302, 2318771), (1789831, 1909904)),
    (136, 7942309629274, 7942309629410, (197307, 2811295), (1710541, 2239723)),
    (132, 8382173804789, 8382173804921, (1824670, 2247833), (2034389, 2059960)),
    (132, 8392726216093, 8392726216225, (1904533, 2182998), (1567988, 2436009)),
    (132, 8518268670784, 8518268670916, (1405080, 2558128), (348750, 2897696)),
    (130, 8600148243664, 8600148243794, (1302440, 2627508), (749855, 2835113)),
]


class CheckError(Exception):
    pass


def is_prime_det(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p:
            return True
        if n % p == 0:
            return False
    d = n - 1
    s = 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _pollard_brent(n):
    if (n & 1) == 0:
        return 2
    for c in range(1, 100):
        y, r, q, g, ys, x = 2, 1, 1, 1, 2, 2
        m = 64
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = min(m, r - k)
                for _ in range(lim):
                    y = (y * y + c) % n
                    q = (q * abs(x - y)) % n
                g = math.gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = math.gcd(abs(x - ys), n)
                if g > 1:
                    break
        if g != n:
            return g
    raise RuntimeError("Pollard rho failed on %d" % n)


def is_sos_exact(n):
    if n == 0:
        return True
    x = n
    while (x & 1) == 0:
        x >>= 1
    if (x & 3) == 3:
        return False
    d = 3
    while d * d <= x and d <= 5000:
        if x % d == 0:
            e = 0
            while x % d == 0:
                x //= d
                e += 1
            if (d & 3) == 3 and (e & 1):
                return False
        d += 2
    if x == 1:
        return True
    factors = {}
    stack = [x]
    while stack:
        v = stack.pop()
        if v <= 1:
            continue
        if is_prime_det(v):
            factors[v] = factors.get(v, 0) + 1
        else:
            f = _pollard_brent(v)
            stack.append(f)
            stack.append(v // f)
    for p, e in factors.items():
        if (p & 3) == 3 and (e & 1):
            return False
    return True


def parse_sos_log(path):
    gaps = []
    summary = None
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith("GAP "):
                kv = dict(tok.split("=") for tok in line.split()[1:])
                gaps.append((int(kv["gap"]), int(kv["a"]), int(kv["b"])))
            elif line.startswith("ENGINE_"):
                kv = {}
                for tok in line.split()[1:]:
                    k, v = tok.split("=")
                    kv[k] = float(v[:-1]) if v.endswith("s") else int(v)
                summary = kv
    if summary is None:
        raise CheckError("Missing ENGINE_ summary line in %s" % path)
    return gaps, summary


def parse_enum_spotchecks(path):
    runs = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line.startswith("ENGINE_B_222_ENUM "):
                kv = {}
                for tok in line.split()[1:]:
                    k, v = tok.split("=")
                    kv[k] = float(v[:-1]) if v.endswith("s") else int(v)
                runs.append(kv)
    return runs


def parse_sha(path):
    out = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            h, name = line.split()
            out[name] = h
    return out


def verify_all(b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map, check_heavy=True):
    # 1. Exact baseline reproduction on [0, 2e12) and [0, 5e12)
    g02, s02 = b0_2
    g25, s25 = b2_5
    g510, s510 = b5_10
    ga1, sa1 = a5_75
    ga2, sa2 = a75_10

    if (s02["START"], s02["END"]) != (0, 2000000000000):
        raise CheckError("Bad [0, 2e12) bounds")
    if (s25["START"], s25["END"]) != (2000000000000, 5000000000000):
        raise CheckError("Bad [2e12, 5e12) bounds")
    if (s510["START"], s510["END"]) != (5000000000000, 10000000000000):
        raise CheckError("Bad [5e12, 1e13) bounds")
    if (sa1["START"], sa1["END"]) != (5000000000000, 7500000000000):
        raise CheckError("Bad Engine A half 1 bounds")
    if (sa2["START"], sa2["END"]) != (7500000000000, 10000000000000):
        raise CheckError("Bad Engine A half 2 bounds")

    if s02["sos_cnt"] != BASELINE_SOS_2E12:
        raise CheckError("Baseline [1, 2e12) SOS count mismatch: %d != %d" % (s02["sos_cnt"], BASELINE_SOS_2E12))
    sos_5e12 = s02["sos_cnt"] + s25["sos_cnt"]
    if sos_5e12 != BASELINE_SOS_5E12:
        raise CheckError("Baseline [1, 5e12) SOS count mismatch: %d != %d" % (sos_5e12, BASELINE_SOS_5E12))
    if s02["max_gap"] != 125 or s25["max_gap"] != 136:
        raise CheckError("Baseline max_gap mismatch: 2e12=%d 5e12=%d" % (s02["max_gap"], s25["max_gap"]))

    # 2. Cross-boundary stitching checks at 2e12, 5e12, 7.5e12
    cross_2e12 = s25["first_sos"] - s02["last_sos"]
    cross_5e12 = s510["first_sos"] - s25["last_sos"]
    cross_75e11 = sa2["first_sos"] - sa1["last_sos"]
    if cross_2e12 >= 113 or cross_5e12 >= 113 or cross_75e11 >= 113:
        raise CheckError("Unexpected large cross-boundary gap: %d, %d, %d" % (cross_2e12, cross_5e12, cross_75e11))

    # 3. Full dual-engine agreement on [5e12, 1e13)
    sos_a_hi = sa1["sos_cnt"] + sa2["sos_cnt"]
    sos_b_hi = s510["sos_cnt"]
    if sos_a_hi != sos_b_hi:
        raise CheckError("Engine A/B SOS count mismatch on [5e12, 1e13): %d != %d" % (sos_a_hi, sos_b_hi))
    gaps_a_hi = ga1 + ga2
    if gaps_a_hi != g510:
        raise CheckError("Engine A/B gaps >= 113 mismatch on [5e12, 1e13)")
    if max(sa1["max_gap"], sa2["max_gap"], cross_75e11) != s510["max_gap"]:
        raise CheckError("Engine A/B max_gap mismatch on [5e12, 1e13)")
    if s510["max_gap"] != 136:
        raise CheckError("Expected max_gap=136 on [5e12, 1e13), got %d" % s510["max_gap"])

    # Verify SHA-256 of canonical gap stream matches recorded gaps_sha256.txt
    canon = "".join("GAP gap=%d a=%d b=%d\n" % (g, a, b) for g, a, b in g510).encode("utf-8")
    digest = hashlib.sha256(canon).hexdigest()
    if sha_map.get("gaps_a_5e12_1e13.txt") != digest or sha_map.get("gaps_b_5e12_1e13.txt") != digest:
        raise CheckError("Gap-stream SHA-256 mismatch: computed %s, file %s" % (digest, sha_map))

    # 4. Verify Engine C (pure geometric a^2+b^2) spot-checks
    if len(enum_c) < 8:
        raise CheckError("Expected 8 geometric Engine C spot-checks, got %d" % len(enum_c))
    if enum_c[0]["sos_cnt"] != 173229057 or enum_c[0]["max_gap"] != 74:
        raise CheckError("Engine C [0, 1e9) mismatch")
    for idx, expected_gap in ((1, 136), (2, 136), (3, 132), (4, 132), (5, 132), (6, 132), (7, 132)):
        if enum_c[idx]["max_gap"] != expected_gap:
            raise CheckError("Engine C spot-check %d max_gap=%d != %d" % (idx, enum_c[idx]["max_gap"], expected_gap))

    if check_heavy:
        # Direct a^2 + b^2 brute-force on [1, 10^5)
        lim = 100000
        bm = bytearray(lim)
        rmax = math.isqrt(lim - 1)
        for a in range(rmax + 1):
            a2 = a * a
            for b in range(a, rmax + 1):
                s = a2 + b * b
                if s >= lim:
                    break
                bm[s] = 1
        cnt_1e5 = sum(bm[1:])
        cnt_1e5_fermat = sum(1 for n in range(1, lim) if is_sos_exact(n))
        if cnt_1e5 != cnt_1e5_fermat or cnt_1e5 != 24027:
            raise CheckError("Brute-force [1, 10^5) SOS count mismatch: geom=%d fermat=%d" % (cnt_1e5, cnt_1e5_fermat))

        # Direct exact factorization & x^2+y^2 witness check of all key gaps
        for g, a, b, ra, rb in WITNESS_GAPS:
            if b - a != g:
                raise CheckError("Witness gap arithmetic error: %d - %d != %d" % (b, a, g))
            if ra is not None and ra[0] * ra[0] + ra[1] * ra[1] != a:
                raise CheckError("Bad x^2+y^2 decomposition for %d" % a)
            if rb is not None and rb[0] * rb[0] + rb[1] * rb[1] != b:
                raise CheckError("Bad x^2+y^2 decomposition for %d" % b)
            if not is_sos_exact(a) or not is_sos_exact(b):
                raise CheckError("Endpoint of gap %d (%d..%d) is not SOS" % (g, a, b))
            for m in range(a + 1, b):
                if is_sos_exact(m):
                    raise CheckError("Interior integer %d in gap (%d..%d) IS a sum of two squares" % (m, a, b))

    sos_1e13 = sos_5e12 + sos_b_hi
    gaps_ge_130_hi = [t for t in g510 if t[0] >= 130]
    return {
        "LIMIT": 10000000000000,
        "SOS_2E12": BASELINE_SOS_2E12,
        "SOS_5E12": sos_5e12,
        "SOS_5E12_1E13": sos_b_hi,
        "SOS_1E13": sos_1e13,
        "MAX_GAP_1E13": 136,
        "TIE_136_A": 7942309629274,
        "TIE_136_B": 7942309629410,
        "GAPS_GE113_HI": len(g510),
        "GAPS_GE130_HI": len(gaps_ge_130_hi),
        "GAPS_SHA256": digest,
    }


def load_inputs():
    d = os.path.join(HERE, "data")
    b0_2 = parse_sos_log(os.path.join(d, "engine_b_0_2e12.txt"))
    b2_5 = parse_sos_log(os.path.join(d, "engine_b_2e12_5e12.txt"))
    b5_10 = parse_sos_log(os.path.join(d, "engine_b_5e12_1e13.txt"))
    a5_75 = parse_sos_log(os.path.join(d, "engine_a_5e12_75e11.txt"))
    a75_10 = parse_sos_log(os.path.join(d, "engine_a_75e11_1e13.txt"))
    enum_c = parse_enum_spotchecks(os.path.join(d, "engine_c_spotchecks.txt"))
    sha_map = parse_sha(os.path.join(d, "gaps_sha256.txt"))
    return b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map


def run_fault_mode(mode):
    b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map = load_inputs()
    if mode == "tamper_sos":
        a5_75[1]["sos_cnt"] += 1
    elif mode == "tamper_gap":
        b5_10[0][0] = (b5_10[0][0][0] + 1, b5_10[0][0][1], b5_10[0][0][2])
    elif mode == "tamper_sha":
        sha_map["gaps_b_5e12_1e13.txt"] = "0" * 64
    elif mode == "control":
        pass
    else:
        return 2
    try:
        verify_all(b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map, check_heavy=False)
    except CheckError as exc:
        print("VIOLATION: %s" % exc)
        return EXIT_VIOLATION
    print("CONTROL_OK")
    return 0


def run_self_test():
    b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map = load_inputs()
    bad_a5 = (list(a5_75[0]), dict(a5_75[1]))
    bad_a5[1]["sos_cnt"] += 1
    caught = False
    try:
        verify_all(b0_2, b2_5, b5_10, bad_a5, a75_10, enum_c, sha_map, check_heavy=False)
    except CheckError:
        caught = True
    if not caught:
        print("SELF_TEST_ERROR: in-process planted fault not caught", file=sys.stderr)
        return 1
    verify_all(b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map, check_heavy=False)

    script = os.path.abspath(__file__)
    for mode in ("tamper_sos", "tamper_gap", "tamper_sha"):
        proc = subprocess.run([sys.executable, script, "--internal-fault", mode], capture_output=True, text=True)
        if proc.returncode != EXIT_VIOLATION or "VIOLATION:" not in proc.stdout:
            print("SELF_TEST_ERROR on %s: rc=%d out=%r" % (mode, proc.returncode, proc.stdout), file=sys.stderr)
            return 1
        print(proc.stdout.strip())
    ctrl = subprocess.run([sys.executable, script, "--internal-fault", "control"], capture_output=True, text=True)
    if ctrl.returncode != 0 or "CONTROL_OK" not in ctrl.stdout:
        print("SELF_TEST_ERROR on control: rc=%d out=%r" % (ctrl.returncode, ctrl.stdout), file=sys.stderr)
        return 1
    print("CONTROL_OK")
    return 0


def emit_constants(out_path, doc_path, values):
    keys = None
    if doc_path:
        with open(doc_path, "r", encoding="utf-8") as f:
            keys = set(re.findall(r"<!--\s*const:([A-Za-z0-9_]+)\s*-->", f.read()))
    payload = {}
    for k, v in values.items():
        if keys is None or k in keys:
            payload[k] = str(v)
    with open(os.path.abspath(__file__), "rb") as sfh:
        script_sha = hashlib.sha256(sfh.read()).hexdigest()
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump({"script_sha256": script_sha, "constants": payload}, fh, indent=2, sort_keys=True)
        fh.write("\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--emit-constants", metavar="FILE")
    ap.add_argument("--doc", metavar="FILE")
    ap.add_argument("--internal-fault", metavar="MODE")
    opts = ap.parse_args()

    if opts.internal_fault:
        return run_fault_mode(opts.internal_fault)
    if opts.self_test:
        return run_self_test()

    b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map = load_inputs()
    try:
        out = verify_all(b0_2, b2_5, b5_10, a5_75, a75_10, enum_c, sha_map, check_heavy=True)
    except CheckError as exc:
        print("VIOLATION: %s" % exc)
        return EXIT_VIOLATION

    print("Erdos #222 dual-verified exhaustive sums-of-two-squares gap scan through 10^13")
    print("SOS [1, 2e12)=%d | [1, 5e12)=%d | [5e12, 1e13)=%d | TOTAL [1, 1e13)=%d" % (
        out["SOS_2E12"], out["SOS_5E12"], out["SOS_5E12_1E13"], out["SOS_1E13"]))
    print("max gap below 10^13: %d (tied at %d..%d; %d gaps >= 113 and %d gaps >= 130 in [5e12, 1e13))" % (
        out["MAX_GAP_1E13"], out["TIE_136_A"], out["TIE_136_B"], out["GAPS_GE113_HI"], out["GAPS_GE130_HI"]))
    print("dual A/B [5e12, 1e13) gap-stream SHA-256: %s" % out["GAPS_SHA256"])
    print("PASS")

    if opts.emit_constants:
        emit_constants(opts.emit_constants, opts.doc, out)
        print("constants written to %s" % opts.emit_constants)
    return 0


if __name__ == "__main__":
    sys.exit(main())

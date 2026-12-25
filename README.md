# Erdős Problem #222: Dual-Verified Exhaustive Sums-of-Two-Squares Gap Scan through $10^{13}$

**Claim scope: PARTIAL (finite exact computational data only).** This repository does not settle the asymptotic gap conjecture in Erdős Problem #222, which remains open.

## Problem & Prior Frontier

Let $n_1 < n_2 < \cdots$ be the positive integers expressible as $a^2 + b^2$ ($a, b \in \mathbb{Z}$). Erdős Problem #222 asks for the true order of magnitude of the gaps $n_{k+1} - n_k$ (Bambah–Chowla proved $n_{k+1} - n_k = O(n_k^{1/4})$, formalized in Palomar entry `PALOMAR-2026-12-19-000256`).

- **OEIS A297350 / A357018:** record gaps up to $107$.
- **Erdős Problem a Day (2026-08-11), `3b36yn` ($5 \cdot 10^{11}$), `8y2ond` / `davidbp87-droid` ($10^{12}$, gap $117$):** extended the exhaustive gap scan through $10^{12}$.
- **backlands420 (2026-12-25, `erdos-222-sos-gaps-5e12`):** dual-verified exhaustive scan of $[1, 5 \cdot 10^{12})$ finding $721{,}943{,}982{,}577$ sums of two squares ($293{,}632{,}635{,}690$ below $2 \cdot 10^{12}$) and record gap **$136$** at $2{,}918{,}451{,}426{,}201 \dots 2{,}918{,}451{,}426{,}337$.

## Main Results (2× Extension to $10^{13}$)

1. **Exact count of sums of two squares in $[1, 10^{13})$:**
   - $[1, 2 \cdot 10^{12})$: <!-- const:SOS_2E12 -->293632635690<!-- /const --> (reproduces prior baseline identically).
   - $[1, 5 \cdot 10^{12})$: <!-- const:SOS_5E12 -->721943982577<!-- /const --> (reproduces prior baseline identically).
   - $[5 \cdot 10^{12}, 10^{13})$: <!-- const:SOS_5E12_1E13 -->704362948287<!-- /const --> (exact bit-for-bit match between Engine A and Engine B).
   - **Total $[1, 10^{13})$: <!-- const:SOS_1E13 -->1426306930864<!-- /const -->.**
2. **No gap exceeds $136$ anywhere below $10^{13}$ — and an exact tie for the record gap $136$ occurs at $7.94 \times 10^{12}$:**
   - Maximum gap with both ends $< 10^{13}$ remains **<!-- const:MAX_GAP_1E13 -->136<!-- /const -->** (135 consecutive non-SOS integers), attained twice below $10^{13}$:
     - $2{,}918{,}451{,}426{,}201 = 599{,}976^2 + 1{,}599{,}525^2 \longrightarrow 2{,}918{,}451{,}426{,}337 = 351{,}244^2 + 1{,}671{,}849^2$ (first occurrence, `backlands420`).
     - **<!-- const:TIE_136_A -->7942309629274<!-- /const --> $= 197{,}307^2 + 2{,}811{,}295^2 \longrightarrow$ <!-- const:TIE_136_B -->7942309629410<!-- /const --> $= 1{,}710{,}541^2 + 2{,}239{,}723^2$** (new exact tie in $[5 \cdot 10^{12}, 10^{13})$).
3. **Complete census of all <!-- const:GAPS_GE113_HI -->258<!-- /const --> gaps $\ge 113$ in $[5 \cdot 10^{12}, 10^{13})$:**
   - Exactly <!-- const:GAPS_GE130_HI -->7<!-- /const --> gaps $\ge 130$ occur in $[5 \cdot 10^{12}, 10^{13})$:

| Gap | $n_k$ | $n_k = x^2 + y^2$ | $n_{k+1}$ | $n_{k+1} = u^2 + v^2$ |
|---:|---:|---|---:|---|
| **136** | **7,942,309,629,274** | $197{,}307^2 + 2{,}811{,}295^2$ | **7,942,309,629,410** | $1{,}710{,}541^2 + 2{,}239{,}723^2$ |
| 132 | 6,805,697,547,172 | $481{,}974^2 + 2{,}563{,}864^2$ | 6,805,697,547,304 | $281{,}602^2 + 2{,}593{,}530^2$ |
| 132 | 6,851,228,297,645 | $1{,}214{,}302^2 + 2{,}318{,}771^2$ | 6,851,228,297,777 | $1{,}789{,}831^2 + 1{,}909{,}904^2$ |
| 132 | 8,382,173,804,789 | $1{,}824{,}670^2 + 2{,}247{,}833^2$ | 8,382,173,804,921 | $2{,}034{,}389^2 + 2{,}059{,}960^2$ |
| 132 | 8,392,726,216,093 | $1{,}904{,}533^2 + 2{,}182{,}998^2$ | 8,392,726,216,225 | $1{,}567{,}988^2 + 2{,}436{,}009^2$ |
| 132 | 8,518,268,670,784 | $1{,}405{,}080^2 + 2{,}558{,}128^2$ | 8,518,268,670,916 | $348{,}750^2 + 2{,}897{,}696^2$ |
| 130 | 8,600,148,243,664 | $1{,}302{,}440^2 + 2{,}627{,}508^2$ | 8,600,148,243,794 | $749{,}855^2 + 2{,}835{,}113^2$ |

## Dual Independent Engines + Geometric Cross-Check

- **Engine A (`src/sos222_engine_a.c`, 1630.5s + 1674.5s on $[5 \cdot 10^{12}, 10^{13})$):** Full-integer monotone OR-bitset (`bad[k] = 1` iff $n$ is non-SOS), 882-word L1d presieve covering 2-adic forbidden classes mod 128 plus $v_3 = 1$ and $v_7 = 1$, branchless zero-division countdown skipping $p^2$ for all primes $p \equiv 3 \pmod 4$, $p \le \sqrt{X}$.
- **Engine B (`src/sos222_engine_b.c`, 2116.1s on $[5 \cdot 10^{12}, 10^{13})$ + full reproduction of $[0, 5 \cdot 10^{12})$):** Completely independent compressed 2-adic decomposition $n = 2^v (4k+1)$ ($v \in \{0, 1, 2, 3\}$) combined with recursive $16m$ reduction ($v \ge 4$), opposite bit polarity (`good[k] = 1`), and exact `inv4 = (p+1)/4` modular skip.
- On $[5 \cdot 10^{12}, 10^{13})$, Engine A and Engine B agree on the exact 12-digit SOS count `704,362,948,287` and all `258` gaps $\ge 113$ with **byte-identical SHA-256** (`<!-- const:GAPS_SHA256 -->3e175f5546eeb6aedd7f92b2312e4eaa94a04fe39d373e8298b0ab313e17b132<!-- /const -->`).
- **Engine C (`src/enum222_engine_c.c`):** Pure geometric $a^2 + b^2$ bitset enumerator (zero primes, zero factorizations) independently confirming $[0, 10^9)$ and $\pm 5 \cdot 10^6$ windows around both length-136 gaps and all five new length-132 gaps.

## Quick Verification (< 3 seconds, Python 3 stdlib only)

```sh
./verify.sh
```

`verify.py` brute-forces $[1, 10^5)$, checks exact baseline reproduction at $2 \cdot 10^{12}$ and $5 \cdot 10^{12}$, verifies Engine A/B identity and SHA-256 on $[5 \cdot 10^{12}, 10^{13})$, deterministically factors and checks explicit $x^2+y^2$ representations (and every interior non-SOS integer) for all 13 landmark gaps up to $10^{13}$, verifies Engine C spot-checks, and runs planted-fault negative controls (`--self-test`).

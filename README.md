# Erdős #417: V(x), V'(x) and V(x)/V'(x) exactly for every x ≤ 2·10^10

**Status of #417:** open. V(x) = #{distinct totients φ(m) ≤ x}; V'(x) = #{distinct values φ(m), m ≤ x}. Erdős asked
whether V(x)/V'(x) tends to a limit c > 1 (it is known that the ratio is eventually above 1 infinitely often, modulo Ford).
This repository is a finite, exact computation; it does not settle the problem.

## Result

Exact V(x) and V'(x) for **every integer x ≤ 2·10^10** (2000 times the largest published table, x ≤ 10^7, in the
Erdős Problem a Day working report [#417](https://erdosproblemaday.com/report/417)).

| x | V(x) | V'(x) | V − V' | V/V' |
|---|---|---|---|---|
| 10^7 | 1,634,372 | 1,485,793 | 148,579 | 1.099999798 |
| 10^8 | 15,037,909 | 13,663,779 | 1,374,130 | 1.100567347 |
| 10^9 | 139,847,905 | 127,008,756 | 12,839,149 | 1.101088692 |
| 5·10^9 | 667,935,656 | 606,480,512 | 61,455,144 | 1.101330781 |
| 10^10 | 1,311,179,363 | 1,190,430,236 | 120,749,127 | 1.101433182 |
| 1.5·10^10 | 1,945,951,515 | 1,766,639,568 | 179,311,947 | 1.101498885 |
| 2·10^10 | 2,575,378,047 | 2,337,993,382 | 237,384,665 | 1.101533506 |

More checkpoints in `results/tot417_2e10.txt`. V(10^10) agrees with OEIS A221283.

**Extremes of V(x)/V'(x) over integer x in each decade** (exact):

| interval | min (at x) | max (at x) |
|---|---|---|
| [10^6, 10^7] | 1.098961953618 (1,065,149) | 1.100228273053 (1,836,360) |
| [10^7, 10^8] | 1.099948341976 (10,168,541) | 1.100648593266 (86,133,490) |
| [10^8, 10^9] | 1.100563259763 (100,054,243) | 1.101097803939 (960,724,576) |
| [10^9, 10^10] | 1.101077081224 (1,029,994,379) | 1.101433398596 (9,999,618,160) |
| [10^10, 2·10^10] | 1.101432363070 (10,014,990,323) | 1.101533931237 (19,995,594,370) |

The ratio keeps creeping up slowly (about +0.0006, +0.0005, +0.0003 over the last three decades); the data are consistent with a limit slightly
above 1.10 but cannot distinguish a limit from slow growth.

**Totients with no odd preimage.** Up to 2·10^10 there are exactly 13 totients v all of whose preimages m are divisible
by 4 (equivalently, v = φ(m) has no odd m): 16,842,752 = 2^16·257 (the least; smaller than Ford's example 2^18·257),
then 2^k·16,842,752 for k = 1..7, 2^32, 5,827,592,192 = 2^17·173·257, 2^33, 11,655,184,384 = 2^18·173·257, 2^34
(`results/all_even_totients_2e10.txt`).

## Method

`src/tot417.c`: segmented totient sieve (OpenMP) over all m ≤ Y with a rigorous cutoff: for m in [P_k, P_{k+1})
(primorials), m/φ(m) ≤ ∏_{p ≤ p_k} p/(p−1) = c_k, so φ(m) > X whenever m > X·c_k; Y = 6.331·X at X = 2·10^10. Bitsets over
values ≤ X record: any preimage (V), first occurrence in increasing m ≤ X (V'), odd preimage. A final pass gives every
checkpoint and the exact extremes. 5081 s on 4 cores, 10 GB.

## Checks

- `checks/chk417.c` (written separately: multiplicative φ, Rosser–Schoenfeld cutoff, pthreads): run to 2·10^10 (sieving m ≤ 1.31·10^11), it gives identical V(x), V′(x) and odd-preimage counts at all 17 checkpoints from 10 to 2·10^10 (`results/chk417_2e10.txt`).
- `checks/reviewer/`: a second Claude instance wrote its own program blind, from the claim only, with a different method
  (`tot.c`: depth-first enumeration of every m with φ(m) ≤ X over prime-power factorisations, no cutoff needed, plus a
  segmented sieve for V'), validated against brute force to 2·10^7. To 10^9 it matches every checkpoint, the six
  totients without odd preimage and both extremes of [10^8, 10^9] (`results/reviewer_tot_1e9.txt`).

## Credit

Problem: P. Erdős (erdosproblems.com/417; statement via Formal Conjectures, Apache-2.0). Control values: OEIS A221283.
Computation: Claude (Anthropic, Opus, via Claude Code) for backlands420.

## Second session (independent recheck, 24 Dec 2026)

A separate session, on another machine, wrote its own plain Python sieve (no cutoff tricks: φ for every m ≤ 6x) and got the same V(x) and V'(x) at x = 10^5 and 10^6 (20,254 / 18,412 and 180,184 / 163,861). It also enumerated every preimage of 16,842,752 = 2^16·257 directly (8 preimages, all divisible by 4, none odd) and checked that 8,421,376 = 2^15·257 does have an odd preimage. It did not rerun the large computations.

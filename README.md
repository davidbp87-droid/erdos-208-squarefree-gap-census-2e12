# Erdős #208 — exact census of squarefree gaps to 2·10^12 (finite partial)

**Status: PARTIAL, finite computation only.** Erdős Problem #208 asks, for the
squarefree numbers s_1 < s_2 < …, whether (i) s_{n+1} − s_n ≪_ε s_n^ε for
every ε > 0 and (ii) s_{n+1} − s_n ≤ (1+o(1))(π²/6)(log s_n)/(log log s_n).
Neither question is answered here. Part (i) has December 2026 claims by
others (Liu; Guillabert, via an unrefereed abc input) which this package does
not assess; part (ii) remains open. No prize is claimed (#208 carries no
prize in the teorth database as checked 2026-12-29).

## Claim

Exact census of all gaps g = s_{n+1} − s_n with s_{n+1} ≤ X = 2·10^12
(both endpoints ≤ X), extending the EPAD-verified census to 10^11
(submission j5wjti, 26 Dec 2026: max gap 14, 17 exceedances) by a factor 20:

Q(2·10^12) = 1215854203851 squarefree numbers ≤ 2·10^12; maximum gap 15
(unique, at s = 1043460553363, the known first gap 15); exact gap histogram
g:count = 1:645268197807, 2:394294235657, 3:143320274836, 4:29957635468,
5:1877072604, 6:1001323009, 7:125586034, 8:9490937, 9:251003, 10:128264,
11:6826, 12:1354, 13:27, 14:23, 15:1. Exactly 42 exceedances
g·log log s / log s > π²/6 with s+g ≤ 2·10^12 (17 up to 10^11, matching
j5wjti; 26 up to 10^12), listed in exceedances.csv; largest ratio
1.8459011305 at s = 221167421, g = 12. Snapshots: max gap 12 / 15
exceedances at 10^10, 14 / 17 at 10^11, 14 / 26 at 10^12.

Full data: `results.json` (histograms at 10^10, 10^11, 10^12, 2·10^12),
`exceedances.csv` (every gap with g·log log s / log s > π²/6, s = left
endpoint), `big_gaps.csv` (every gap ≥ 12), `blocks.csv` (per-block counts).
Q(X) itself is not new (OEIS A071172 gives Q(10^k) far beyond); the exact gap
distribution and exceedance list at this range are the claim. Record gaps are
known far beyond this range (Marmet: first run of 14 non-squarefree integers
starts at 1043460553364, i.e. first gap 15 at s = 1043460553363, reproduced
here; Mossinghoff–Oliveira e Silva–Trudgian: longest gaps to 10^18). Nothing
asymptotic is claimed; finitely many exceedances of π²/6 say nothing about
(ii), since Erdős proved exceedances occur infinitely often at that constant.

## Method

`census.c`: bitset segmented sieve, blocks of 10^10 with per-block checkpoint
files (existing block file = resume). A period-44100 template handles
p = 2,3,5,7 (divisibility by 4, 9, 25, 49); multiples of p² are cleared for
11 ≤ p ≤ 4096 inside each segment and for p > 4096 via a sorted per-block hit
list. Gap histogram for g = 1..7 by word masks
popcount(A ∧ (A≫g) ∧ ¬⋁_{i<g}(A≫i)); gaps ≥ 8 (rare) are located from
A ∧ ¬⋁_{i≤7}(A≫i) and resolved individually. `aggregate.py` stitches block
boundary gaps and asserts Σhist = Q−1 and Σg·hist[g] = last−1.

## Verification

- `verify2.c`: independent second implementation (plain byte segmented sieve
  marking multiples of p² for **all** primes, no template, no hit list,
  single thread). Agreement with the census at 10^10 (histogram, Q, max gap,
  exceedances) and at 10^11: see `verify2.log`.
- `verify.py`: brute-force histogram to 10^7; Q at every snapshot recomputed
  by the Möbius summatory formula Q(x) = Σ μ(i)⌊x/i²⌋; every gap ≥ 12 and
  every exceedance checked by trial division (endpoints squarefree, interior
  not); exceedance ratio margins; negative controls (mutated gaps and a fake
  exceedance rejected). See `verify.log`.
- Kill/resume: rerunning `census.c` over a partial block directory reproduces
  identical block files (see `resume.log`).
- Clean-copy run of the documented commands: see `clean-copy.log`.

## Reproduce

```
gcc -O3 -march=native -fopenmp -o census census.c -lm
mkdir blocks && nice -n 10 ./census 2000000000000 10000000000 blocks 4
python3 aggregate.py blocks 10000000000 2000000000000
python3 verify.py
gcc -O3 -march=native -o verify2 verify2.c -lm && ./verify2 10000000000
```

## Novelty check (2026-12-29, before computing and before publishing)

EPAD #208: j5wjti VERIFIED census to 10^11 (frontier extended here);
j7x95o VERIFIED explicit CRT gaps of widths 25–30 (different claim);
December 2026 claims on part (i) noted above. OEIS A020753/A020754 (record
gap sizes/locations), A071172 (Q(10^k)), A005117/A076259/A053797 (squarefree
numbers, gaps, runs): no exact gap distribution or exceedance list to
10^12 located in pages/b-files/Links as searched (gap: b-files/Links not
retrieved in full). Zenodo/DataCite/web searches: no census to 10^12
located. teorth/erdosproblems: no prize for #208. A negative search is not
a priority proof; unindexed December 2026 claims may exist.

## Signature and disclosure

Signed: David Balsa <davidbp87@gmail.com>
Consent to submit: yes.
Disclosure: prepared with Muse (Meta) Spark 1.3. David Balsa authorised this
submission and did not personally verify the computation. No peer review.

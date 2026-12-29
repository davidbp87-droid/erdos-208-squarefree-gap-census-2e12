# Submission: Erdős #208 exact squarefree-gap census to 2·10^12

**Claim (partial, finite).** Exact census of all gaps between consecutive
squarefree numbers with both endpoints ≤ 2·10^12, extending the EPAD-verified
census to 10^11 (j5wjti) by a factor 20. Q(2·10^12) = 1215854203851 squarefree numbers ≤ 2·10^12; maximum gap 15
(unique, at s = 1043460553363, the known first gap 15); exact gap histogram
g:count = 1:645268197807, 2:394294235657, 3:143320274836, 4:29957635468,
5:1877072604, 6:1001323009, 7:125586034, 8:9490937, 9:251003, 10:128264,
11:6826, 12:1354, 13:27, 14:23, 15:1. Exactly 42 exceedances
g·log log s / log s > π²/6 with s+g ≤ 2·10^12 (17 up to 10^11, matching
j5wjti; 26 up to 10^12), listed in exceedances.csv; largest ratio
1.8459011305 at s = 221167421, g = 12. Snapshots: max gap 12 / 15
exceedances at 10^10, 14 / 17 at 10^11, 14 / 26 at 10^12.
Neither part of #208 is answered: part (i) has December 2026 claims by others
(Liu; Guillabert via an unrefereed abc input), not assessed here; part (ii)
remains open. No prize is claimed. Record gaps are known far beyond this
range (Marmet; Mossinghoff–Oliveira e Silva–Trudgian to 10^18) and Q(X) is
known from OEIS A071172; the exact gap distribution and the complete
exceedance list g·log log s / log s > π²/6 at this range are the claim.

Method and verification: see README.md. Bitset segmented sieve with per-block
checkpoints (census.c + aggregate.py); independent byte-sieve second
implementation (verify2.c) agreeing at 10^10 and 10^11; verify.py (Möbius
Q(x) at all snapshots, trial division of every gap ≥ 12 and every
exceedance, brute histogram to 10^7, negative controls) PASS; kill/resume
and clean-copy checks in logs.

Novelty checked 2026-12-29 before computing and before publishing: EPAD
j5wjti (10^11 census) and j7x95o (CRT gaps 25–30); OEIS
A020753/A020754/A071172/A005117/A076259/A053797 pages/b-files/Links as
searched (gap: not retrieved in full); Zenodo/DataCite/web: no distribution
or exceedance census to 10^12 located; teorth: no prize for #208. A negative
search is not a priority proof; unindexed December 2026 claims may exist.

Signed: David Balsa <davidbp87@gmail.com>
Consent to submit: yes.
Disclosure: prepared with Muse (Meta) Spark 1.3. David Balsa authorised this
submission and did not personally verify the computation. No peer review.

# Supercongruences for Ramanujan-type series for 1/π, 1/π², 1/π³ and 1/π⁴ via Wilf–Zeilberger pairs

Sumit Kumar Jha

This repository holds the manuscript, its ancillary files and the verification scripts for
*p*-adic analogues of the Ramanujan-type series in K. C. Au, "q-analogues of Wilf–Zeilberger seeds and
Ramanujan 1/π^k-formulas" (arXiv:2403.04555). For a prime *p*, let S(p) be the sum of the first *p* terms of a
series Σ tₙ = C/π^k. The paper proves congruences of the shape

    S(p) ≡ a·χ(p)·p^k + c·p^(2k+1)·L(2+k−p, ψ)   (mod p^(2k+2))

for five 1/π series (III, IV, I, XVI, X) and three 1/π² series (VII, IX, VIII), and partial results for
Gourevich's 1/π³ series (XVII) and the 1/π⁴ series of Cullen (XIII) and Zhao (XIV).

## Layout

| Folder | Contents |
|---|---|
| [`journal/`](journal) | **Submitted version** (The Ramanujan Journal, December 2026): LaTeX source, `supercongruences_journal.pdf` (30 pp.) |
| [`journal/anc/`](journal/anc) | Ancillary files cited in Appendix A: WZ certificates `cert_XIII.txt`, `cert_XIV.txt`, kernel certificates `kernel_cert_*.txt`, and the scripts that check them |
| [`cover_letter/`](cover_letter) | Cover letter to the editors (`.tex` and `.pdf`) |
| [`extended/`](extended) | Longer working version, *"p-adic analogues of Ramanujan-type 1/π^k series from Au's WZ seeds: proofs, reductions, and a conjecture"* (32 pp.), with its `verification/` scripts |
| [`proofs/au_conjecture_mod_p7/`](proofs/au_conjecture_mod_p7) | Proof of Conjecture 8.3 (Λ₁ ≡ λₚ mod p), hence of Au's conjecture for XVII mod p⁷: write-up (`.tex`, `.pdf`) and `verify_lambda1.py` |
| [`scripts/vii_proof/`](scripts/vii_proof) | Scripts for the Series VII proof (Section 4) and the numerical law for all 14 series; see its own README |

### Journal vs. extended version

The **journal version is the authoritative one.** The extended version contains extra material that was
left out of the submission or downgraded there to conjectures:

| Statement | `journal/` | `extended/` |
|---|---|---|
| XVII mod p⁶ | Theorem 1.2 | implied by the mod p⁷ claim |
| XVII mod p⁷ (Au's conjecture) | reduced to Λ₁ ≡ λₚ (mod p), Conjecture 8.3 — **now proved** in [`proofs/au_conjecture_mod_p7/`](proofs/au_conjecture_mod_p7) | claimed proved (the Λ₁ step was not derived there) |
| XVII ≡ (−1/p)p³ − 3p⁷E_{p−5} mod p⁸ | Conjecture 8.4 | computer-assisted (Lemma 8.4) |
| XIV mod p⁹ ⇔ congruence (C) | conditional, Conjecture 9.6 | Theorem 9.1(3) |
| p-adic "π⁴ = 0" analysis, Appendix B audit of the 1103 proof | — | Sections 9.5–10, App. B |

## Building

```sh
cd journal      && latexmk -pdf main.tex
cd extended     && latexmk -pdf main.tex
cd cover_letter && latexmk -pdf cover_letter.tex
```

All three compile with a standard TeX Live (amsart, booktabs, enumitem, hyperref).

## Verification

Pure Python 3 (no dependencies):

```sh
cd scripts/vii_proof
python3 au_padic_check.py 300   # the p-adic law for all 14 series, constants fitted on 2/3 of primes, checked on the rest
python3 vii_wz_check.py 200     # Series VII: WZ relation, three-piece split, lemmas B1–B3, C1, C2
```

Needs SymPy (`pip install sympy`); run from `journal/anc/`:

```sh
python3 verify_wz.py            # WZ relations for the XIII and XIV pairs (Proposition 9.2), exact
python3 check_kernel_certs.py   # the three kernel certificates of Appendix A.2, exact
python3 kernel_deg3.py          # degree-three kernel identities, Appendix A.3, exact
python3 check_lambda1.py        # Conjecture 8.3 (Λ₁ ≡ λₚ mod p) numerically, 13 ≤ p < 600
```

From `proofs/au_conjecture_mod_p7/` (SymPy):

```sh
python3 verify_lambda1.py 200   # exact algebra of the proof of Λ₁ ≡ λₚ, plus numerical checks of each lemma
```

`prove.py <name> J dc dk dn ed` re-runs the certificate search for one kernel identity (slow); `ct.py`,
`ct2.py` and `verify.py` are its helper modules. `scripts/vii_proof/d2sums.py` uses PARI/GP for LLL.

Status at the time of upload: `verify_wz.py`, `check_kernel_certs.py`, `kernel_deg3.py`, `check_lambda1.py`
and `vii_wz_check.py` all pass, and `au_padic_check.py` finds the law (1) for every series.

## Reference

K. C. Au, *q-analogues of Wilf–Zeilberger seeds and Ramanujan 1/π^k-formulas*, arXiv:2403.04555.

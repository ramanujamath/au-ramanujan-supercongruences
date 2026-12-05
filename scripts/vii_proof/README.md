# Verification scripts: p-adic analogue of Guillera's 8/pi^2 series (Example VII)

Claim: for primes p > 5,
  sum_{n<p} (1/2)_n^5/n!^5 (20n^2+8n+1)(-1)^n/4^n == p^2 - (7/6) p^5 B_{p-3}  (mod p^6).

- au_padic_check.py   numerical laws for all 14 series in Au's paper (pure Python)
- vii_wz_check.py     WZ pair, split, piece values, lemmas B1-B3 (pure Python)
- d2sums.py           D2 bulk expansion; S0, X1, X2 fits (needs sympy, PARI/GP for LLL)
- q2proof.py          proof steps of lemma Q2
- rfinal.py           proof steps of lemma R (shift identity in alpha)
- cert.py, certchk.py creative-telescoping certificates for sum K/k^s, s<=4
- z_F*.mac, rec_F*.txt Maxima Zeilberger recurrences for the deformation families
- zcheck1.py, fam1.py family 1: certificate check + expanded-recurrence proof
- famfast.py, famver.py, halg.py  families F2-F6: expanded recurrences + closed forms
Run e.g.:  python3 famfast.py F2 F3 F4 F5 F6

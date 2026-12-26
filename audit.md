# Audit of the proposed partial results

## Moment and realization tests

The positivity criterion uses the determinant of a 2 by 2 channel resolvent. The determinant of the residue at a pole must vanish since the determinant of the resolvent has at most a simple pole. A real polynomial nonnegative on the real line supplies the squared lengths needed to reconstruct that resolvent. At four and five modes, the polynomial with all poles at the moment bound passes the criterion. At six modes the corresponding polynomial fails at zero. This failure on its own does not decide the six-mode optimum.

An exploratory optimization imposed reversal of both row and column order on the six-mode array. A rational approximation keeping only three or four decimal places reduced the minimum below the alternating benchmark. The published five-place matrix passes the strict test at 47/40. The matrix appears in the proof. Its exact polynomial is the third record of examples.json.

The independent test in direct.py reconstructs the channel directions for the first two records from the roots in the upper half-plane of the nonnegative polynomial, using the half-angle of its complex factor divided by Q′ at each bare frequency. For the last record it uses the six rows themselves. It compares n+1 determinant evaluations with the stored polynomial to absolute tolerance 10⁻⁶⁰ at 72 decimal digits. Numerical diagonalization confirms the widths, with a looser tolerance for the repeated poles. At the six-mode example it gives 1.17572217504. The proof of strict gain uses exact polynomials.

## One-channel checks

The inverse cosine on polynomials is finite. The numerical search that located near-double roots used an initial polynomial with inconsistent variable direction, then corrected it before finding trial points. The integer computation independently builds the falling product in the inward distance coordinate, applies the inverse cosine coefficients and certifies signs and strict positivity. No approximate root locations are assumed exact. Direct integration in the kernel for n=6 and n=16 confirms the sign change inside the indicated brackets. The edge test requires only exclusion of strict improvements, so a zero exactly on the boundary would not establish the exclusion by the strict sign test.

The asymptotic expansion is proved analytically. In particular the replacement by reciprocal gamma in the smoothing region uses a truncated negative half-line. Extending that replacement to arbitrarily negative arguments could destroy integrability. Ball integration is used for the separate constants at the limiting edge. An internal cross-check at 65 digits reproduced the constants, the six finite double-root locations and the six-mode minimum.

## Scope of negative tests

The 23 invalid pole inputs include a real-root sign failure at six modes, a repeated-pole formula with the wrong target, a strict bound placed at equality, an overly high target for the six-mode design and duplicated or malformed fields. For the one-channel computation three altered brackets are rejected. Seven additional test polynomials include odd multiplicities and tangencies. The model holds the closed-system spacing fixed and leaves total real coupling free. It does not include compensating changes in the closed-system frequencies or any frequency dependence of the reservoirs.

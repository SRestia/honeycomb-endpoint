# Review map

Read [the paper](endpoint.pdf) with the three precise assumptions in (3). We refer to [Uniform](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf) at revision `4eaee87548250b2682affda7d05d947c05554bae`. The [bibliographic check](review/final-lit.md) gives SHA-256 digests, scope and review status. The sources have separate roles.

## From the finite estimates to the endpoint law

| Step | Review material |
|---|---|
| Joint atom, even-length renewal lower bound, extremal cuts and simultaneous turn charges | [Main review](review/endpoint-final.md), [earlier dissection checks](review/endpoint-review.md) |
| Upper diameter bound, fixed-length normalization | [Chains and rapid walks](review/endpoint-review.md), [second reading](review/endpoint-final.md) |
| From finite moments to (I), from ordered histories to (II) | [Laplace transforms and crosscuts](review/finite-final.md) |
| Lower span and short return | [Slow walks](review/slow-review.md), [marking checks](review/return-marks.md), [independent direct calculation](review/endpoint-final.md) |
| Planar geometry and ordered tests from strip mass | [TeX review](review/ordered-tex-review.md), [detailed hairpins](review/probes-final.md) |

The last two sections of the manuscript discharge the ordered tests used earlier. The short return bound is proved within Section 7. The final formulation adds the order of limits in the two-rhombus calculation and specifies both early birth thresholds and which long nodes enter the frontier count. Older reviews refer to intermediate drafts. No separate diameter theorem, first-hit estimate, endpoint law, or estimate on consecutive unrestricted counts is an input in Theorem 9.

## Audit of the finite input

The reviews are organized by the relevant sections of *Uniform*. Each entry assumes the results explicitly taken from its predecessors. Local statements of conditional scope are important, especially in the analytic part. The [initial inventory](review/uniform-audit.md) predates the section reviews.

| Source | Arguments checked |
|---|---|
| §§2–3 | [Local transfer, finite functional, positive interpolation and both strip bounds](review/strip-general.md) |
| §§4–5.1 | [Vacuum and current normalization](review/periodic-current.md), [independent calculation](review/uniform456.md) |
| §§5–6 | [Convergence, transport, coercivity and saturation](review/uniform456.md), [second analysis and alternate exact coercivity test](review/oscillator-final.md) |
| §§7–8 | [Geometry, occupancy and bounded factors](review/uniform78.md), [independent check of inputs and outputs](review/strip-sew.md) |
| §9 | [Uniform two-mark estimate](review/uniform9-audit.md), [second review including open products and unbalanced proportions](review/nesting-final.md) |
| §10 | [Exterior sewing, the marked-pair sum and passage to arbitrary heights](review/uniform-10.md), [independent review](review/finite-final.md) |

The two periodic exponents alone would not suffice. One must keep the exact twisted pairing, analytic continuation of the contour identity, charge and phase rules, the convergence in fixed coefficients and the uniform estimates for the shifted normalizer. The reviews explicitly distinguish logarithmic exponent accuracy from bounded multiplicative errors. The unequal-mark estimate must be uniform with exponent strictly below two. It is used for the lower mass of long bridges, while the first moment only needs the one-mark bound. The proof does not import the separate cylinder-loop paper discussed in the external issue report.

These notes record internal mathematical checks on an existing preprint. They are not a formal derivation of that preprint from axioms. The [Lean scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/237.md) does not include the required sharp length estimates.

## Computations

[Replay](checks/replay.py) runs 17 commands with assertions enabled. For 14 through 17 steps, the two starting types give 416,280 walks, of which 406,292 meet the dissection test's span cutoff. The dissection script exercises neighboring ports, repeated extrema, bridge parity, terminal tails and extremal gluing. Its length is the number of edges.

The small-height strip check compares algebraic numbers through height six. The homogeneous vacuum test includes circumference seven. Two additional programs make 28 positive-cylinder and 26 spin-projection comparisons with the marked formula. The integer test of the ten leading minors is independent of the rounded positivity table. The 152 floating-point comparisons in uniform9_finite.py are diagnostics only. All checks and version information are in [REPLAY.txt](checks/REPLAY.txt). The optional external text file mentioned in uniform_kernel.py is absent in this run. The exact polynomial tests do not require it.

## Final reading on 14 December 2026

The [final report](review/final-pass.md) identifies the seven source files by digest. It covers both the transfer and the arguments for the three inputs. No unresolved step was found in this internal reading. The highest remaining review risk is in the transfer estimates for unequal intervals in Section 9 of *Uniform*, followed by the analytic continuation argument in Section 5. The report does not constitute independent external confirmation.

Two details for the reader are worth recording. In the hairpin construction the one-band short turn runs from a port down to its incident triangle center, across the intervening opposite center and through the next incident center to the adjacent port. In the sewing comparison the clearance of the exterior is used outside the two endpoint patches. The patch estimates cover the contacts inside them. The historical filename marked.pdf in the docstring of uniform_kernel.py refers to the Uniform manuscript identified above.

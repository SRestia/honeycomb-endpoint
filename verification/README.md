# Verification record

This page summarizes the internal verification behind the release, 17 December 2026. The external input is **F** = Theorem 1.1, estimates (1.1)–(1.3), of OpenAI, [*Uniform marked-polygon estimates and sharp finite bridge moments*](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf) (26 September 2026, `openai/math` at `4eaee87`, PDF SHA-256 `e9b7a0252f329287bc2cd0360c7602a65f1a99aec92328ba2a755825b980c5e5`, 109 pages). F is not peer reviewed.

Two vendors read every section of the proof of F and the conditional manuscript, working without each other's reports: **Claude** (Anthropic, Opus 5.5), which wrote neither F nor the conditional manuscript, and **GPT-6.3 Astra** (OpenAI), in fresh sessions without the authoring context. F was produced by OpenAI and the conditional manuscript by GPT, so the GPT-6.3 Astra reviews are same-vendor reviews in fresh sessions. **Gemini 4 Neon** (Google) checked openness before the work and carried out the final check. All numerical checks are finite and do not replace the asymptotic or analytic arguments.

## Coverage

| Object | Claude (Opus 5.5) | GPT-6.3 Astra | Verdict | Numerical scale (summary) |
|---|---|---|---|---|
| Conditional manuscript (seven TeX files, assuming F) | Review of 14 December 2026 | Separate review | Both: holds. Riskiest step: shared giant jumps in `slow.tex` (supplement #8) | Replay: 17 commands; 416,280 walks of 14–17 steps, 406,292 above the span cutoff. Astra: 398,700 walks of 18 steps (393,600 above cutoff); irreducible bridges up to 14 vertices |
| F cannot be weakened | Robustness analysis | Same conclusion | Both agree: (1.1) alone is not enough; with u^{±ε} losses in (1.2)–(1.3) the per-length bound of Lemma 3 fails (abstract renewal counterexamples from each side) | — |
| Constructions adapted from *Renewal* and *Mass* (10 places) | Item-by-item check | Item-by-item check | Both: self-contained; (I)–(III) and the upper diameter bound are derived from F inside the paper. Claude marked the chain estimate (`fast.tex`) as "complete but abbreviated", written out as supplement #10 | — |
| F (1.1) | — | — | Formalized by OpenAI's Lean comparator target; definitions checked against the paper; **not rebuilt locally** | — |
| F §§2–3 | Holds; two steps of Lemma 3.2 abbreviated (supplement #5) | Holds | Both hold | B_N exact for N = 1..4 by three methods; 344 Yang–Baxter and 352 reflection checks; local exponent of Lemma 3.2 for N = 2..7 |
| F §4 | Holds; direct count on cylinders for Prop. 4.1 | Holds | Both hold | 14 grouped Laurent coefficients exact for N = 1..4 |
| F §5 | Holds; heat-trace normalization to 40 digits | Holds; certificate (5.9) exact | Both hold | 1,458 charge/sign cases, 80 neutral phases |
| F §6 | Holds; Gram identity m ≤ 4, e^I to 30 digits | Holds; quantitative bound for log P_m(i) (supplement #4) | Both hold | P_m(i) exact for m = 1, 2, normalized to m = 16 |
| F §7 (incl. Prop. 7.4) | Holds | Holds | Both hold | 9,552 ordered chords in 6 convex domains; 49,368 subsets, 20,076 directed paths |
| F §8.1 | Holds; independently found the (8.4) sign gap and the same repair | Holds after supplements #1, #2 | Both hold; (8.4) repaired identically and independently | Exact negative-real-part witness (period/height 7); 11 finite domains, 2,898 source–loop pairs |
| F §8.2 | Holds | Holds | Both hold | — |
| F §8.3 | Holds | Holds (given §7, §8.1) | Both hold | 53,153 six-face support vectors, exhaustive |
| F §9 / Thm 1.2 | Holds, incl. 5/24 exactly and the single-line zero mode | Holds after supplement #3 | Both hold | 26 contractions + cylinder DP; about 40,000 + 6,000 phase checks for (9.6); 1,008 local identity terms |
| F §10 | Holds | Holds | Both hold | Exponent algebra by hand |

The GPT-6.3 Astra reviews read a text extraction of F. Every typographical doubt was checked against the original PDF: four were extraction artefacts (the typeset formulas are correct), and one exponent convention in §5 is as printed and does not affect its use.

## Supplements

None of these overturns a step; each writes out an argument that is abbreviated in the source. Items #1–#7 are in Appendix A of the paper; #8 and #10 are in the body (Section 7, "Order of integration in detail"; Section 5, "Proof of the chain estimate"). Item #9 is not a remark on F and is not in the paper. All were written up by Claude Opus 5.5.

| # | Place | Content | Independent confirmation |
|---|---|---|---|
| 1 | F (8.4) | The essential-loop phase can be taken outside the first-hit stem sum: with source and loop fixed, stems attach from a fixed side; sum over stems first, then use nonnegativity (8.1) | Both vendors, independently |
| 2 | F (8.8) | Explicit parameters for the variable cover window and the long-arch placement | Both vendors |
| 3 | F (9.6) | Phase inheritance for the fused particle | Both vendors |
| 4 | F §6/§8.2 | log P_m(i) ≥ Im² + (5/24) log m − O(1), replacing the cross-scale phase comparison of §8.2 in the upper-bound direction only | Both vendors (same route; numerics agree) |
| 5 | F Lemma 3.2 | Continuation of the interlacing and polynomial approximation of e^{−N} | Both vendors; serves only (1.1) |
| 6 | F (8.12) | Unifying open and closed thresholds (c₂ = c/2) | One vendor, plus a second Astra session |
| 7 | F §9.6 | Quantified holomorphy radius of the nome disc (\|q\| < e^{−1}) | One vendor, plus a qualitative remark from Astra |
| 8 | Section 7 (`slow.tex`) | Order of integration for shared giant jumps; four-case table | Both vendors passed the argument; text expanded |
| 9 | F text | Four places where the text extraction differs from the PDF; the typeset formulas are correct (not in the paper) | Original PDF |
| 10 | Section 5 (`fast.tex`) | Complete proof of the chain estimate | Outline by Claude Opus 5.5; full proof reviewed step by step by GPT-6.3 Astra (two rounds) |

**Review of the supplements.** GPT-6.3 Astra, in a session without the authoring context, reviewed the written supplements in three rounds. Round 1 (first version): 5 sound (#1, #4, #6, #7, #9), 5 needing revision (#2, #3, #5, #8, #10), 0 errors. The revisions removed claims that were too strong (an ordering argument in #3 replaced by the one-sided residue prescription of F §4.4; an over-extended final sentence in #5; a bin interface in #10) and fixed constants and bookkeeping (#2, #8). Round 2 (revised version): 8 sound, local corrections needed in #3 and #10, 0 errors. These corrections are in the released text. Round 3 (final): GPT-6.3 Astra checked the corrected lines of #3 and #10 and passed both; all ten supplements are therefore closed. No round found a need for a new external input or a problem with the conditional manuscript.

## Final check and literature search (17 December 2026)

- Gemini 4 Neon, before the work: the all-length endpoint lower bound is open.
- Gemini 4 Neon, final check: no prior art found (`openai/math`, arXiv, Hexagon, aiXiv, ProofAtlas); no retraction or erratum for the OpenAI honeycomb family. Its concerns, and how they are met: F is unrefereed and Lean covers only (1.1) (stated as residual risk); parity (the comparison (1) in the paper uses only the trivial direction Z_{N+1} ≤ 3ρZ_N, no ratio limit); provenance of the upper bound (derived from F in Section 5, confirmed by both checks of adapted constructions); framing (Theorem A states its dependence on F; Theorem 9 is the conditional form).
- Our own check: F has not been revised on `openai/math` since its initial commit (through `d8a83e9`, 15 December 2026); none of the later preprints concerns honeycomb or self-avoiding walks; arXiv and Hexagon searches found no all-length claim; two third-party surveys (8 November and 16 December 2026) list the all-length endpoint lower bound as open.

## Residual risks

1. F is an AI-generated preprint without peer review. Our verification is internal reading plus finite computation, not external refereeing or formalization.
2. The Lean formalization covers only (1.1) and was not rebuilt locally; (1.2) and (1.3) are not formalized.
3. Steps checked only by logic or algebra, not testable in finite dimension: the current expansion and analytic continuation in F §5 and its extension in §§9.4–9.5; the spectral bound in Lemma 9.1 (algebra only); the limit of A_m(iπ/2) in §6 (numerically stable only).
4. Supplements #6 and #7 have thinner cross-checking: for #6, two GPT-6.3 Astra sessions independently gave the same threshold choice; for #7, Claude supplied the explicit radius and GPT-6.3 Astra later checked it under the small-contour condition.
5. Finite checks cannot exclude errors that appear only at large scale.

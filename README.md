# Endpoint concentration at every length for honeycomb walks

**Status: complete proof with a verification record. Not peer reviewed. The proof depends on an unrefereed OpenAI preprint (see below).**

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　 6-low ── **109.3** ── 6-medium　 ·　 Near the 108 boundary · filed under **6-medium**

For the uniform $n$-step self-avoiding walk on the honeycomb lattice, started at a fixed vertex, let $R_n$ be the Euclidean distance between its endpoints. The paper proves that for every $\gamma>0$,
$$
 \Pr\{n^{3/4-\gamma}\le R_n\le n^{3/4+\gamma}\}\longrightarrow1
$$
as $n\to\infty$ through **all** positive integers (Theorem A), and hence $\mathbb E_n[R_n^p]=n^{3p/4+o(1)}$ for every fixed $p>0$ (Corollary B). For $p=2$ this is the classical prediction $\langle|\gamma(n)|^2\rangle=n^{3/2+o(1)}$ for the mean-square displacement, recorded as (8) in [Duminil-Copin–Smirnov, arXiv:1007.0575, p. 9](https://arxiv.org/abs/1007.0575). The sharper asymptotic $\mathbb E_n[R_n^2]\sim Dn^{3/2}$ and the $\mathrm{SLE}_{8/3}$ scaling limit remain open.

Previously the endpoint lower bound was known only along a set of lengths of natural density one ([OpenAI, *Renewal and changes of law for critical honeycomb walks*, Theorem 8.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Renewal-and-changes-of-law-for-critical-honeycomb-walks-September-26-2026/main.pdf)). This paper completes the last step in removing the density-one restriction.

[Zenodo (DOI 10.5281/zenodo.25332946)](https://doi.org/10.5281/zenodo.25332946) · [Paper (PDF)](endpoint.pdf) · [LaTeX](endpoint.tex) · [Verification record](verification/README.md) · [Review map of the conditional manuscript](REVIEW.md) · [Replay log](checks/REPLAY.txt)

## Dependence on F

The only external research input is **F** = Theorem 1.1, estimates (1.1)–(1.3), of OpenAI, [*Uniform marked-polygon estimates and sharp finite bridge moments*](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf) (26 September 2026), an AI-generated preprint that has not been peer reviewed. The conditional form, F ⇒ the endpoint law, is Theorem 9 of the paper. Theorem A is Theorem 9 combined with F, after our internal verification of the proof of F.

## What has and has not been checked

- **F is not peer reviewed.** Nor is this paper.
- **Lean covers only (1.1)** of F, through OpenAI's Lean comparator target; we checked its definitions against the paper but **did not rebuild it locally**. (1.2) and (1.3) are not formalized.
- **Two vendors read every section of the proof of F (§§2–10)**, each without the other's reports and neither having written F: Claude (Anthropic, Opus 5.5) and GPT-6.3 Astra (OpenAI). Both found every section to hold, some after supplements. Their finite checks include exact B_N for N = 1..4 by three methods, 1,458 charge/sign cases in §5, 9,552 ordered chords and 49,368 subsets in §7, 2,898 source–loop pairs in §8.1, an exhaustive search of 53,153 support vectors in §8.3, and about 46,000 phase checks for (9.6). Doubtful places in the text extraction of F were checked against the original PDF.
- **The conditional manuscript** was reviewed by both vendors, and both checked item by item that the constructions it adapts from the other OpenAI preprints are self-contained here; in particular the upper diameter bound is derived from F in Section 5, not quoted. The replay runs 17 commands, including 416,280 walks of 14–17 steps.
- **Nine supplements** write out steps that are abbreviated in the sources: seven for the proof of F (Appendix A) and two in the conditional manuscript (the chain estimate in Section 5 and the order of integration in Section 7). None overturns a step. The most substantive is a sign argument in F (8.4), where the two vendors found the same repair independently. The supplements, written by Claude, were reviewed by GPT-6.3 Astra in three rounds; the revisions it asked for are in the text, and the final round passed all of them. Four places where the text extraction of F looked wrong were checked against the original PDF, which is correctly typeset.
- **Gemini 4 Neon** (Google) checked that the problem was open before the work and carried out the final check; it and our own search (17 December 2026) found no earlier proof of the all-length statement, and F has not been revised or withdrawn.
- **Not done:** peer review; formal verification beyond (1.1).

Until it has been independently refereed, please read this as a carefully checked preprint that depends on another unrefereed preprint, not as an established theorem. Details and residual risks are in the [verification record](verification/README.md). Corrections are welcome via GitHub issues.

## Outline of the argument

1. **Extremal cut.** In a lattice normal, cut the walk at a global minimum and a global maximum. The central piece becomes a strict bridge with macroscopic height; the two exterior pieces end in terminal tails (Section 3).
2. **Exact-length cancellation.** A lower bound for walks of exactly $N$ or $N+1$ vertices is assembled from the same two tails and a bridge of the right even length (Lemma 3), so the unknown tail weights cancel at each length without any asymptotics for unrestricted counts (inequality (1)).
3. **Two turns and a joint test.** The two turns of the central bridge are charged simultaneously on disjoint blocks of irreducible increments, and a further reserved block carries a joint length–height atom estimate (Lemmas 2 and 4). This gives Theorem 1 under the renewal inputs (I)–(III).
4. **From F to the inputs.** Sections 5–9 derive (I)–(III), the upper diameter tail and the ordered tests from the three strip estimates of F (Theorem 9). Theorem A and Corollary B follow.

The irreducible-bridge decomposition, turn geometry, multi-turn block estimates and the thermal tail-weight cancellation come from the OpenAI preprints on honeycomb walks (Family 237 of `openai/math`); so do bridges between global extrema and exact-length tests on a reserved block. What is new is their combination in a fixed-length endpoint comparison: the extremal cut keeps both terminal remainders and both turn tests, the denominator at exact length N or N+1 is built from the same remainders so that the tail weights cancel at each length, and one reserved block carries a joint length–height test. See "Related work and credit" in the paper.

## Difficulty in our project

**[v2 · S16](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读) · 2026-12-30**　**109.3 · 6-medium** · Claude 109.2 · GPT 109.4. Within two points of the 108 boundary.

The card covers the endpoint exponent for walks of every length, including the moment estimates.

The rating estimates the difficulty of the full original problem before a solution. It does not certify the proof or establish priority. Scores on the two scales are not directly comparable.

### Original rating and scale (v1, historical)

In our project this problem is rated **102.7/120, layer 6-low** (mean of three independent estimates: GPT 103, Gemini 106, and 99 from the search that found it). The score rates the problem itself, the end-to-end exponent 3/4 at every length (a form of the 1982 Flory–Nienhuis prediction), as it stood before it was solved. By the rule below it is not lowered because OpenAI's recent Family 237 preprints supply most of the proof; what is new here is described under "Related work and credit" in the paper. Per our pre-release prior-art checks it is the first layer-6 problem we have completed with clear attribution (our earlier layer-6 result, Rayleigh's clamped plate conjecture, turned out to be an independent rediscovery).

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |

## Contributors

| | Contribution |
|---|---|
| **Shuo Zhang** (author, [ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)) | Selected the problem, designed the research process and its acceptance standards, and made the strategic decisions |
| **GPT** (OpenAI) | Wrote the full conditional manuscript and its computational checks |
| **Claude** (Anthropic; Opus 5.5) | Led the final verification round; one of the two section-by-section reviews of the proof of F; review of the conditional manuscript and of the adapted constructions; the supplements; the release |
| **GPT-6.3 Astra** (OpenAI) | The other section-by-section review of the proof of F; second review of the conditional manuscript and adapted constructions; review of the supplements |
| **Gemini** (Google; Gemini 4 Neon) | Openness check before the work; final check including the literature search |

## How to cite

Shuo Zhang, *Endpoint concentration at every length for honeycomb walks*, preprint, version 1.0, Zenodo, 2026. [doi:10.5281/zenodo.25332946](https://doi.org/10.5281/zenodo.25332946) (all versions: [doi:10.5281/zenodo.25332945](https://doi.org/10.5281/zenodo.25332945)).

## Reproduction

From the repository root with Python 3.13.9 and assertions enabled, run

    python -m pip install -r requirements.txt
    cd checks
    python -X utf8 replay.py
    cd ..
    pdflatex -no-shell-escape -halt-on-error endpoint.tex
    pdflatex -no-shell-escape -halt-on-error endpoint.tex

The replay prints input hashes and exit codes. The recorded checks cover finite cases and algebraic identities. The asymptotic and analytic estimates require reading the arguments. Scripts mentioned in the reviews are collected in the checks directory. Review notes in `review/` preserve intermediate hypotheses and earlier draft names; some are in Chinese. See [the review map](REVIEW.md) for the dependencies of the assembled version.

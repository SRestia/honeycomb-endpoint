# Fixed-length honeycomb endpoint law — source and revision check

Checked 13 December 2026. Searches of the arXiv literature, the OpenAI release and its history, review indexes and the [formal-conjectures issue tracker](https://github.com/google-deepmind/formal-conjectures/pull/4014) found no independent proof or counterexample for the full sequence of unrestricted endpoint laws below. This search cannot establish priority or certify any proof.

## Exact question

Choose uniformly from all $n$-edge self-avoiding walks $\omega$ on the full regular honeycomb lattice starting at a fixed vertex $o$, with endpoint free. Write $R_n=|\omega_n-o|$ in Euclidean distance. The question is whether for **every** fixed $\varepsilon>0$,
$$
 \mathbb P_n(n^{3/4-\varepsilon}\le R_n\le n^{3/4+\varepsilon})\longrightarrow1
$$
through **all** positive integer lengths. Counting visited vertices gives $N=n+1$. A fixed rescaling of lattice distances is absorbed by decreasing $\varepsilon$.

The historical exponent prediction is associated with [B. Nienhuis, Phys. Rev. Lett. 49 (1982), 1062–1065](https://doi.org/10.1103/PhysRevLett.49.1062). [Duminil-Copin and Smirnov, §4, (8)](https://arxiv.org/pdf/1007.0575#page=9) record the Flory–Nienhuis formulation for mean-square displacement. The probability question above is the all-length extension of the endpoint part of *Renewal*, Theorem 8.2. The [Uruk 237 entry](https://uruk.page/results/237/) concerns diameter and distinguishes it from endpoint separation.

## Versions and statements

The following preprints are attributed to OpenAI and dated 26 September 2026. The linked PDFs at revision `4eaee87548250b2682affda7d05d947c05554bae` were downloaded and hashed independently. All three matched the copies at [repository HEAD checked on 13 December](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1). Each PDF's path history showed only the [6 October upload](https://github.com/openai/math/commit/adc7f1241b42e322a6451854ab7e4b4c146bf78a). I found no subsequent correction or withdrawal of these three papers in the [release history](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/history.md).

| PDF and relevant location | Reported scope | SHA-256 |
|---|---|---|
| [Uniform marked-polygon estimates and sharp finite bridge moments](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf), Theorem 1.1, (1.1)–(1.3) | Strict strip bridges from a fixed port to a free top port with weight $(2+\sqrt2)^{-L/2}$ per path of $L$ visited centers. Mass $\asymp h^{-1/4}$, first-length mass $\lesssim h^{13/12}$ and mass $\gtrsim h^{-1/4}$ at $L\ge c h^{4/3}$. | `e9b7a0252f329287bc2cd0360c7602a65f1a99aec92328ba2a755825b980c5e5` |
| [Mass and covering exponents for fixed-length honeycomb walks](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Mass-and-covering-exponents-for-fixed-length-honeycomb-walks-September-26-2026/main.pdf), Theorem 1.1, Corollary 1.2 and Theorem 6.2 | All-length diameter and lattice-normal span estimates with arbitrary polynomial error. The ordered two-arm probe probability is bounded by $Ch^{-3/4}$. | `58011713f8bb7cd5510768168545cc0a4a0948ce51c91aeab93aa9f293aa9da5` |
| [Renewal and changes of law for critical honeycomb walks](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Renewal-and-changes-of-law-for-critical-honeycomb-walks-September-26-2026/main.pdf), Propositions 2.2 and 2.4, Lemma 5.4, Theorems 8.1–8.2 | Irreducible law, height and length Laplace exponents $3/4,9/16$, adjacent-prefix avoidance. The unrestricted endpoint lower law is on a common density-one sequence. The all-compatible-length bridge law and the thermal law concern different measures. | `d179fa55e4b82fed6e226b4d9b9894f4ea28c990283e0b55173dc98b10c42356` |

## External checks

[OSVerify's report on Renewal](https://osverify.github.io/cases/renewal-and-changes-of-law-for-critical-honeycomb-walks.html) lists one minor locator issue in §11.1, outside the cited arguments. The suggested replacement in reference [22] is Propositions 10.1 and 10.7. I found no equivalent public referee report for *Uniform* or *Mass* in the [OSVerify index](https://osverify.github.io/case-studies.html). The reported major issue in [a different cylinder paper](https://osverify.github.io/cases/cylinder-loop-weights-and-planar-nesting.html) concerns Lemma 3.9 of that paper and has a proposed repair. The [published Lean scope](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/lean/docs/237.md) includes the sharp strip-mass exponent, bridge summability and free-energy existence. It leaves the required sharp length estimates and unrestricted fixed-length spatial laws outside its scope.


# Audit of the finite strip input

Source [OpenAI, Uniform marked-polygon estimates and sharp finite bridge moments, 26 September 2026](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf). Reviewed copy SHA-256 e9b7a0252f329287bc2cd0360c7602a65f1a99aec92328ba2a755825b980c5e5. The following is an audit of interfaces, including an independent exact small-height calculation. The general estimates still have to be inputs to a conditional argument.

The subsequent [arbitrary-width review of §§2–3](strip-general.md) covers estimate (1.1) and includes a direct general-parameter check of the local identities in uniform_local.py. The open questions below concern the later estimates.

## Input F

For bridges crossing a strip of integer height $h$ in row units, with one fixed bottom port and a free upper port, write $B_h$ for the sum of $\rho^\ell$, where $\rho=1/(2\cos(\pi/8))$ and $\ell$ counts the visited centers. Theorem 1.1 asserts

1. $B_h\asymp h^{-1/4}$.
2. $\sum_{\gamma\in B_h}\ell(\gamma)\rho^{\ell(\gamma)}\lesssim h^{13/12}$.
3. $B_h(\ell\ge c h^{4/3})\gtrsim h^{-1/4}$.
4. $B_h(\operatorname{diam}>x)\lesssim(1+x)^{-1/4}$ uniformly in $h$.

The fixed-height normalization matters. In particular, (3) is a positive fraction after normalization only because (1) is also available. Only (4) explicitly covers every integer height. Finite exceptions for (1) and (2) can also be treated by finite-state arguments.

## Independent finite checks of Theorem 2.1

Run Python with SymPy and python-flint, assertions enabled, in this directory using the command below.

    python -B exact_probe.py

For heights 1 to 6 the critical masses obtained by direct honeycomb transfer and by solving the interpolation equations are identical as elements of $\mathbb Q(e^{i\pi/16})$. The real columns below are rounded for display. Reproducing the last row takes much longer than the first five.

| Height | Reachable frontier states | Critical mass |
| ---: | ---: | ---: |
| 1 | 3 | 0.8284271247461901 |
| 2 | 7 | 0.7433960585957725 |
| 3 | 17 | 0.6891821178949238 |
| 4 | 42 | 0.6502397280393543 |
| 5 | 106 | 0.6202592795986179 |
| 6 | 272 | 0.5961087719938418 |

### Direct enumeration

Sweep columns of $2h$ centers. They form a chain, with the odd positions touching the previous column and the even positions the next one. The first and last centers can touch the bottom and top exterior ports. Specify the incoming matching of partial strands, the outgoing links and whether either exterior endpoint is chosen here. Degrees zero or two force all internal chain links from bottom to top. Reject an invalid final degree and any closed component. The new matching includes any already chosen bottom and top endpoints. A component joining both endpoints finishes the walk only if no other component remains. This is the transition rule in frontier.py.

Only nonempty columns are counted. Each finite path up to translation along the strip has precisely one first such column. Fixing the bottom port then gives exactly one representative. For critical transition matrix $P$ on unfinished states and vector $b$ of successful transitions, exact_probe.py solves $(I-P)u=b$ and $(I-P)v=\mathbf 1$. It certifies $v>0$ in the physical embedding using interval arithmetic. Thus $Pv<v$ componentwise, the spectral radius is strictly below one, and the empty-state entry of $u$ is the desired convergent sum.

### Functional calculation

In Theorem 2.1 put $A=DH$ with $D=2\cosh(\pi z/8)-1$. The conditions use $DH$, $D C_{3L/2}-C_{L/2}$, and the target $A=1$. The term $4D(-4)H(-4)$ becomes $4A(-4)$ and $D(0)=1$. All integrals now use $z\,dz/\sinh(\pi z/2)$. For $|a|<\pi/2$,
$$
 \int_0^\infty \frac{\sinh(a z)}{\sinh(\pi z/2)}\,dz
  =\sum_{\ell\ge0}\frac{2a}{((2\ell+1)\pi/2)^2-a^2}
  =\tan(a).
$$
The first identity follows by geometric expansion and the second from the logarithmic derivative of the cosine product. Product-to-sum with derivatives reduces all matrix entries to derivatives of the tangent. The term with $g=\sinh(Lz)/z$ removes the factor $z$ and gives a difference of two tangent values or their derivatives. The largest absolute parameter used is $7L/2<\pi/2$, so differentiation under the integral is justified for each finite order. All parameters are integer multiples of $\pi/16$. Evaluation at $z=2i$ and solving the system therefore use the same cyclotomic field as the direct transfer. Invertibility here is checked by successful elimination at each tested height.

These calculations test the signs, the two exterior ports, the factors $2$ and $4$ and the height convention in the interpolation statement. They do not prove the transfer identities at arbitrary width or the subsequent asymptotic estimates.

## Dependencies and power counting

* (1) uses Theorem 2.1 and the determinants of §§3.1–3.4. No periodic vacuum estimates enter this part. Positivity and normalization in the jet problem for general width are treated separately in strip-general.md.
* (4) follows from (1) and the positive contour comparison in Proposition 7.1. Centered triangular escape at scale $t$ is controlled by reversing paths from $O(t)$ side ports to order $t$ central sources, with strip width comparable to $t$. Intersecting a convex domain with a smaller centered triangle charges all large-diameter completed paths to its sloping sides. The contour cosine is bounded below by $\cos(3\pi/8)>0$.
* (2) uses Proposition 7.4 and the bounded-factor periodic normalization through §8. For each internal link, the strip occurrence mass with free starts is controlled by the two surrounding polygon sums. Two translated copies of the strip fit disjointly into a cylinder with even tilted period of order $h$ and transverse projection above twice the strip width. Convexity keeps each polygon disk inside its own copy. Independent enclosing systems then inject into a separating system at antipodal marks. The cylinder upper bound $O(h^{1/6})$ yields the single-strip bound $O(h^{1/12})$. Summing over $O(h)$ link representatives accounts for $\ell-1$ and translation restores a fixed starting port. The missing $B_h$ is absorbed by (1). This step does not require the unequal-mark bound of §9.
* (3) additionally uses Theorem 1.2 on unequal axial marks and the sewing estimates of §10. With the corner gain $(t/l)^\eta$ for $0<\eta<1/2$, the endpoint-bin sum costs a constant. Classifying by triangle type, translation modulo two and the two incident directions guarantees an eligible axial mark for nonaxial pairs with even displacement coordinates. The pair sum scales as
$$
 R^2 R^{-4/3}R^{15/8}\sum_{d\le CR} d^{1-15/8}=O(R^{8/3}).
$$
  The additional separation factor $R^{3/4}$ gives the second moment $O(R^{41/12})$. Pairs on axial lines cost $O(R^{37/12})$. The first moment is at least $cR^{25/12}$ on macroscopic chords by bulk link occupation. With chord mass at most $CR^{3/4}$, removal of small second-moment classes loses at most $C\sqrt\epsilon R^{25/12}$. Removal of chords shorter than $aR^{4/3}$ costs at most $CaR^{25/12}$. Cauchy–Schwarz then yields $R^{50/12-41/12}=R^{3/4}$ retained mass. The second sewing estimate preserves this order on bridge extensions. Dividing by $O(R)$ possible bottom ports and choosing $R$ comparable to the prescribed height gives the required order $h^{-1/4}$.

## Open verification tasks and alternative inputs

This review has not independently certified the periodic pairing and current algebra in §§4–6, the passage to bounded factors in §8.2, the evolution operators for unequal intervals in §§9.4–9.8, or the two-cut sewing bounds in §§10.1–10.2. The exponent checks in §10 assume those estimates. In particular, a test of small widths alone gives no assurance about any of these steps.

If only an even-length lower bound $u_n\ge n^{-7/16-o(1)}$ is needed, a second conditional route is [Renewal, §4 and Theorem 4.3](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Renewal-and-changes-of-law-for-critical-honeycomb-walks-September-26-2026/main.pdf), using [Cylinder amplitudes, Theorems 1.1, 1.2 and Proposition 11.2](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Cylinder-amplitudes-and-logarithmic-bridge-length-windows-on-the-honeycomb-lattice-September-26-2026/main.pdf). That route replaces the sharp fixed-height long-bridge assertion by a logarithmic window. It does not eliminate the need to justify other uses of F separately.

# Audit of the current transform, coercive estimate, and saturation

The reference is *Uniform marked-polygon estimates and sharp finite bridge moments*, dated 26 September 2026, [pinned PDF](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf). I checked §§5–6 against [the earlier review](uniform456.md). I take the homogeneous physical pairing and its finite formula, Proposition 4.1, as given in this note. In particular this is not a proof of the periodic eigenline argument, the finite bridge estimates or the endpoint result. Within that scope I found no material obstruction to the logarithmic exponents $3/8$, $5/24$ and $1/6$.

The most useful additional result is an alternative exact certificate for (5.9). It bypasses hyperbolic interpolation, the coefficient rounding table, and the Bernstein step. The last part gives a short trigonometric verification of the bulk constant. I also reran both Python checks in the earlier review, with positive results.

## 1. A second exact certificate for (5.9)

Run [polycheck.py](../checks/polycheck.py) with a standard Python 3 interpreter and assertions enabled. The input consists only of the integer shift arrays and the formulas of (5.7) and (5.9). The script uses integer arithmetic and rational evaluation. No downloaded tables or symbolic algebra package are used.

Take $t=\exp(Lp/12)$, $z=t^{12}$, $p>0$. In color sector $c=\pm1$ let $Y_c$ be the real symmetric dimensionless symbol on p. 42, after all three comparison subtractions there. Write

\[
 N=(1+t^6)^{(1-c)/2}d_c(t^{12}),\qquad
 P_c(u)=600N Y_c(1+u),\qquad t=1+u,
\]

where $N$ is evaluated at $t$, and

\[
 d_+=(z-1)(z^2-z+1)(z^2+z+1)^2,\qquad
 d_-=(z+1)(z^2-z+1)^3.
\]

Both multipliers are strictly positive for $u>0$. To check the arithmetic without trusting the coefficient strings in the paper, let $g=z^8-1$, $g_* =g+\sum_{j=0}^7 h_jz^j$ with $h$ from (5.7). Each $H(a;\sigma)$ and its inverted-argument version has denominator $g$ and numerator degree at most 8. The value $H_*=g_*/g$. Thus $d_c F_{ij}$ has denominator dividing $gg_*$ and, in that presentation, numerator of degree at most 23, including row and column 4. The eight values at $z=2,\dots,9$ determine a candidate degree-seven polynomial. Equality at all 24 distinct points $z=2,\dots,25$ proves its identity by clearing $gg_*$. The denominators are nonzero there, directly by domination of the leading term of $g_*$ or by the exact evaluations. The new script applies this test entry by entry, verifies cancellation of negative powers after the offsets, and exactly divides out the denominators of $p_1,p_2,p_3$.

In the $600N$ convention the coefficient of the symmetrized raw sum is $300(1+t^6)^{(1-c)/2}$. With $H=(4,5,0,4,9)^t$ the three subtracted numerators have coefficients $22c HH^t$, $900c f f^t$, $75\mathbf1_{c=1}ww^t$, using respectively the rational factors
\[
 N\frac{t^6(t^{12}-1)}{t^{24}-t^{12}+1},\qquad
 N\frac{t^6-1}{t^6+1},\qquad N\frac{t^6+1}{t^6-1}.
\]
The last factor is used only for $c=1$. This also checks the potentially ambiguous printed $3/2$ in $p_2$ and the use of the color eigenvalue sign.

Translate each polynomial by one with the binomial theorem. For a subset $S$ of $k$ columns let $\Delta(S)$ use the first $k$ rows. Starting with $\Delta(\varnothing)=1$, expand along row $k$,

\[
 \Delta(S)=\sum_{j=1}^k (-1)^{j+k} P_{k,S_j}\Delta(S\setminus\{S_j\}).
\]

The following are the exact coefficient supports in $u$ for all leading principal minors. **Every coefficient in each displayed interval is strictly positive**, and all other coefficients vanish.

| Sector | Size 1 | Size 2 | Size 3 | Size 4 | Size 5 |
|---|---:|---:|---:|---:|---:|
| $+$ | 0–84 | 2–168 | 4–252 | 6–336 | 8–420 |
| $-$ | 1–90 | 2–180 | 3–270 | 4–360 | 5–450 |

This proves positive definiteness on $u>0$ by Sylvester's criterion. The certificate also verifies $P_+(0)=2100ww^t$, $P_+'(0)=42P_+(0)$ and $P_-(0)=0$. On $w^\perp$ the first two terms of $P_+$ vanish in the quadratic form. Hence its four small eigenvalues are $O(u^2)$ by min-max, while its largest is bounded near zero. Since the determinant starts at order 8, each small eigenvalue is at least $c_0u^2$. The minus matrix is $O(u)$ with determinant starting at order 5, giving a lower bound $c_0u$ on every eigenvalue. Here $N_+\asymp u$ and $N_-\asymp1$. At infinity the degree of the determinant is five times that of the multiplier, and the normalized entries are bounded. By compactness this yields $\lambda_{\min}(Y_c)\gtrsim\tanh(Lp)$ on $p>0$. Returning to $2\pi/p$ units yields a uniform positive multiple of $(1+p^2)^{-1}I$.

On the plus block the required winding coefficient is $8\eta/(9Lp)$ because $WW^t$ restricts to $2ww^t$, $L=\pi/8$ and $\alpha=64/9$. The subtraction $\coth(Lp/4)/8\ge 1/(2Lp)$ covers this with room for $\eta=.55$. Skew reflection makes the symmetric part even, finishing (5.9). The raw high-frequency check in the script is on the **unsymmetrized** symbols. It gives $I+2c f f^t$ in the two sectors. At zero $d_+'(1)=9$, $(d_+F^{(+)})|_{z=1}=8ww^t$, and the minus sector is regular before restoring $2\pi/p$. Hence the leading pole in (5.10) is $\alpha WW^t/p^2$ and skew reflection gives the skew second coefficient.

## 2. Interface checks in §§5.1–5.3

I checked the following conventions at the transformations, where an unnoticed sign or diagonal term would invalidate the saturation comparison.

* With $q=\pm1$ the Weyl identity for one insertion is the elementary $2\times2$ factorization of the upper unipotent into the lower unipotent, Weyl matrix and another lower unipotent. Conjugation by $\exp(qH[\phi]/2)$ gives the middle factor $\exp(qH[\phi])W_q$ since $W_q$ reverses all Cartan modes. The projected external momenta are separate at each insertion. The oscillator trace is cyclic on oscillator states only. The right inverse shifts $h_{\rm in}$ by $-2q n_+$, the reflection changes the sign, then the left inverse shifts by $-2q n_-$. Thus $n_+-n_-=qH_g=lq-P_g$. In particular no additional charge condition couples the oscillator trace. The vacuum Weyl phase follows from the signs at $0,-q$ and alternating in steps of 2. The parity change of the total sign when the common integer increments is $\sum_g(P_g+n_{g,+}+n_{g,-})=\sum_g lq_g=0\bmod 2$. This matters because a half-integer shift in (5.6) would change the localization argument.
* For $p=c_*\nu>0$ the symmetrized same-ray contraction and the half-period contraction are $\nu\coth(bp)$ and $\nu\operatorname{csch}(bp)$. The ordered same-ray factors use $\nu(\coth(bp)\pm1)$. Applying the two reflections to the oscillator part and including the external inverse tests removes the unit term from the inverse-Cartan coupling. The symmetrized Cartan covariance is $K_0^{-1}$ by $\coth^2-\operatorname{csch}^2=1$. Completing the Gaussian tilt changes it to $K^{-1}$, since the prior covariance is $eK_0$ and the tilted covariance is $eK_0/(1-e)$. The determinant has exponent $-2$ per positive frequency from two colors and two real Fourier components. The scalar mean contributes $(m^2/2T)\sum \mathbf1^tK\mathbf1\,\widehat\rho^2$.
* At the Laurent zero one must expand the entire positional quadratic. Merely evaluating the constant of the bare matrix misses the winding phases. With $\beta=q^t\gamma'(0)=A_L+\pi l/2$ the rank-one double pole contributes $2\beta^2$ in the negative half quadratic. The first derivative of the offset pole and the branch row against the right variables give $-4A_L\beta-2\pi l\beta$. Their sum is $-(2A_L+\pi l)^2/2$. The other terms from the branch array are the position slopes of the two inverse phases $t(k_g+n_{g,-t})$ and the original left positions. Completion in the difference direction is legitimate since the difference between the actual vector and the saddle has zero value and first derivative in that direction, and the pole has order only two. The common direction has finite coefficient $h_*=9\pi^2/32$. Consequently the remaining scalar sum is an ordinary shifted Gaussian in the common integer, and (5.6) gives the unshifted dual lattice. These signs agree with the more detailed array calculation in the earlier review.
* For the trace convergence argument, fixed Fourier modes are polynomially bounded by the finite-dimensional strings on the levels of $N+H_0^2/4+nH_0/2$ for $E_{+,n},E_{-,-n}$. For the opposite pair use $-n$. At fixed Taylor order in a polynomial test parameter only boundedly many nonzero modes enter. Thermal damping dominates the exponential of $O(\sqrt{1+d})$ coming from the intervening zero modes at energy $d$. Radial separation gives summable geometric mode contractions, and displacements within a same-side group end at zeros. Actual test multipliers require a separate convergence argument on inverse configurations. For $A=5x/12$, $B=-x/4$, $U=A-B$, $\Lambda=\tanh(3x/2)$ or $\coth(3x/2)$, put $q=e/(1-e)$. The real inverse matrix after removing charge signs has base diagonal $\Lambda$, off-diagonal $\Lambda\cosh U-\sinh U$, and correction $-q\Lambda(\sinh A,\sinh B)^{\otimes2}$. Its determinant divided by $\Lambda\sinh U$ is
\[
 2\,\frac{\sinh(3x-U)}{\sinh(3x)}
 -q\big(\Lambda\sinh U-\cosh U+\cosh(A+B)\big).
\]
The first term is at least $(14/9)e^{-2x/3}$. Since $\Lambda<\coth U$ and $q\le e^{-x}$, the subtracted expression is at most $e^{-x}\cosh(x/6)$, strictly smaller for $x>0$. The diagonal is positive by $q\sinh^2(A)<1$, and the bound at $B$ follows likewise. Regularization at scale $(1+M)^{-1}$ costs $O_T(M\log(2+M))$ for $M$ inverse charges. The inverse offset term $-c_*(a_+-a_-)\sum_g n_{g,+}n_{g,-}$ dominates that cost at fixed differences. This justifies summation at fixed coefficient before the final contours are used.
* In the last contour move the only relevant crossed pair has labels $1,3$. The correction $(-1+2c)\operatorname{sgn}(i-j)$ on this pair is essential. Adding the bound label requires the two unit corrections in $F_{i4}$ to restore the high-frequency direction. The resulting same-color contact order for a bound self is $2+2-2=2$. The opposite-color order is four. Thus there is no position-dependent sign from permuting the identical lines. The factorial factors count disjoint matchings including multiple bindings. Recovering Fourier coefficients after proving final absolute convergence avoids an unproved reordering of the pre-deformation grand sum.

## 3. Spatial bound, continuation and localization

At real period the skew portion has purely imaginary quadratic energy on the real axis. The Laurent zero rule applied to $WW^t/p^2$ yields $S_w^2/T$ by neutrality. The formal change $n(p)\mapsto n(p)+ipjTv_0$, $W^tv_0=1$, at that mode gives $(S_w+jT)^2/T$. The remaining Fourier modes are the nonconstant coefficients of the staircase, so Parseval gives $\int (D+j)^2$. This calculation is on the symmetric part, after taking the real part of the original unshifted energy.

The off-color comparison has nonnegative position kernels. For the first summand expand $(2\cosh x-1)^{-1}$ as a positive series and write $\sinh(x/2)/x=\int_0^{1/2}\cosh(ux)\,du$. The inverse transform of $\cosh(ux)/\cosh x$ is the real part of a shifted sech transform, positive for $|u|\le1/2$. For the second summand use $\tanh(\lambda p)/p=\int_0^\lambda\operatorname{sech}^2(up)\,du$. There is no diagonal term between the two colors. The scalar comparison with $(1+p^2)^{-1}$ controls $Q$ because on unit-size intervals the squared counts of each species are bounded by the corresponding short-range quadratic and dominate the inverse-square convolution by Cauchy–Schwarz.

For the remaining positive semidefinite matrix $Y_0$, smooth before removing the diagonal terms. The large-frequency constant of $Y_0$ in $2\pi/|p|$ units is $B_0=I$ plus off-color $\tfrac12ff^t$, since the raw off-color constant is $2ff^t$ and the subtraction has constant $3ff^t/2$. After multiplication by $1-\exp[-\lambda(\sqrt{1+p^2}-1)]$, subtract $2\pi B_0(1-e^{-\lambda|p|})/|p|$. The residual and its distributional second derivative have norms tending to zero. Near zero the pole is canceled to order two and the subtracted cusp has derivative jump $O(\lambda^2)$. On the tails use integrability of the symbol after removal of the $1/|p|$ term and its differentiated estimates. The mismatch term is $O(\lambda e^{-\lambda|p|}/|p|)$ for $|p|\ge1$, with integrable vanishing derivative errors. Two integrations by parts bound the periodized cost by $o(1)Q$. The removed term transforms into $B_0\log(1+\lambda^2/s^2)$, nonnegative off contact. Its regular self is bounded below by $2\log\lambda$. Fixing small $\lambda$ proves (5.11) without a term quadratic in the total count on the wrong side.

For complex periods use the raw analytic symbol after subtracting the double pole and $M_*e^{-p^2}/p$. The finite Laurent part cancels the $d^2/(2T)$ in the Bernoulli kernel, so the double pole gives $T/12-\operatorname{sgn}(\Re d)d/2$ on the chosen branch. The simple pole gives the smoothed sign kernel by differentiating the Gaussian series. The regular remainder has analytic tails on the slightly bent Fourier rays because its non-Gaussian part is rational in $\exp(Lp/12)$ times $1/p$ apart from the pole subtraction. A fixed small shift and a shallow bend give the derivative bound $C(1+1/|\Re d|)e^{-\gamma|\Re d|}$ in a narrower sector away from zero. The graph displacement of each image is at most $C g^{-1}|\Re(d+\nu T)|$ with $g=\sqrt{\log m}$. The direct regular self stays fixed. Thus the total error is $O(g^{-1}Q)$, which (5.11) absorbs. Analytic continuation should not be applied directly to a real-axis symmetric inequality.

Let $r=2\pi(u+iv)$. Taking the real part in the tilt and using $\Im u_*=-\pi S_w/h_*$ gives in units $\pi^2/h_*$ the leading expression
\[
 \Re T\,(u^2-v^2)
 -\int [\eta(D+j)^2+2v(D+j)] ,
\]
with an error at most $C(N_0+1+|j|)$. The terms $j^2\Re T$ and $2jS_w$ cancel exactly. Integrality of $D+j$ yields a quadratic margin for $|2v|<.54<.55$. A larger fixed compact set of $v$ just costs $O(\Re T)$ extra for convergence. The linear $|j|$ term is harmless by the mean staircase bound.

The density $\rho(d)=\sinh(2a_0d)/(\sqrt3 L\sinh(3a_0d))$ has real part bounded below by $c e^{-a_0|\Re d|}$ on $|\Im d|\le5L/12$, where $3a_0(5L/12)=5\pi/12$. The signs $\sigma_i\delta_i>0$ on the three contributing species supply $-cm e^{-a_0|\Re s|}$ there. Extra displacement is away from the core and the images start at $\Re T/2$, so their errors are bounded per particle. The only negative winding species has chemical suppression. Consequently for $f_0=(\Re T/2-g-|t|)_+$,
\[
 \sum f_0(t_i)\le\int (D+j)^2+2\sum_{\sigma_i\ne0} f_0(t_i),
\]
by integration against the staircase and the Lipschitz bound. Reserving fractions of the suppressions yields a one-particle volume $O(g)$ and a bounded Gaussian $j$ sum. This proves a grand sum cost $\exp(O(g))$ with the factorials included. The same estimates on compact subdisks justify the analytic continuation from real period.

The transform $\widehat V\widehat\rho$ has nearest lower poles at $-2i,-8i/3$, both simple. This gives the periodized bulk $I+2Ae^{-2T}+O(e^{-8\Re T/3})$. It is essential to remove $2Am^2e^{-2T}$ by an analytic exponential factor before applying the maximum-modulus principle in the nome. The remaining error is $o(1)$ when $\Re T=(3/4)\log m+g$. The determinant integral is
\[
 \int_0^\infty \log[(1-e^{-x}+e^{-2x})(1-e^{-6x})/(1-e^{-8x})]\,dx
 =\pi^2(1/36-1/12-1/36+1/48)=-\pi^2/16.
\]
In the first term use $1-v+v^2=(1+v^3)/(1+v)$. The resulting $\pi\Re T/(16L)$ contributes $(3/8)\log m+o(\log m)$. The Gaussian coefficient $\Re T\,\Re(r^2)/(4h_*)$ contributes $2\Re(r^2)\log m/(3\pi^2)+o(\log m)$. These agree with Proposition 5.1.

## 4. Direct saturation check in §6

By Proposition 4.1 the normalized value at $y=i$ has numerator $2f_{2m}^2$ because $y+y^{-1}=0$. At the reference kernel $h_0=-\lambda\tan(\lambda d)/2$, $\lambda=4/3$, Schur's Pfaffian identity gives a square of tangent products with the prefactor $(\lambda/2)^{2m}$. The phase cancels since the real Pfaffian is squared. The $m(2m-1)$ pairs each have $B(u)\tan(\lambda u)\to-\lambda\sin^2 b$. This gives
\[
 P_0=\frac{4^m(\lambda/2)^{2m}(\lambda^2\sin^4 b)^{m(2m-1)}}
 {C^m D(0)^{m(m-1)}}=
 \left(\frac{\lambda^4\sin^8 b}{D(0)}\right)^{m^2}.
\]
Here $D(0)=\frac12\sin^2 b=C\sin^4 b$ with $C=2-\sqrt2$.

For the bulk integral, put $v=e^{-x}$. The rational multiplier of $dx/x$ is $2v^2(1-v^3)^2/[(1-v+v^2)(1-v^8)]$. Clearing the denominator against the stated length-24 numerator confirms its reflection symmetry and vanishing zeroth and first moments. Expansion in blocks of $v^{24}$ is allowed by positivity of each full block. Frullani integration within a block, followed by the paired sine product, gives, with $s_j=\sin(\pi j/24)$,
\[
 e^I=\frac{s_5^6 s_6^6 s_{11}^6}{s_2^2 s_3^2 s_8^8 s_9^8 s_{10}^2}.
\]
This needs no cyclotomic-field computation. Indeed $s_2s_{10}=1/4$, $s_5s_{11}=(1+\sqrt2)/4=s_9/(4s_3)$, $s_6=1/\sqrt2$, $s_8=\sqrt3/2$ and $s_3s_9=2^{-3/2}$. Substitution yields $2^9s_9^6/3^4=\lambda^4\sin^8 b/D(0)$. Thus $P_0=e^{Im^2}$ exactly.

Coalescing row and column variables first independently cancels the squared Vandermonde. The common factorials and signs in the resulting derivative matrices cancel from the ratio. Even-even and odd-odd entries vanish. Poles at $\pm a$ of residue $1/2$ contribute $(2l+1)!a^{-2l-2}$ to the negative derivative of order $2l+1$. Consequently the even-odd block is a Gram matrix with weight proportional to $p\sum_{a>0}e^{-a p}$ on $p>0$. The reference positive poles are $(2k+1)b$, the true ones are $b+k\pi,\pi-b+k\pi$. Reflection to the real line introduces only a common factor. The ratio is the determinant squared of multiplication by
\[
 R(p)=\frac{(1+e^{-2L|p|})(1-e^{-6L|p|})}{1-e^{-8L|p|}}
\]
compressed to even degrees through $2m-2$ in weight $p/\sinh(bp)$. The numerator minus denominator is $e^{-2L|p|}-e^{-6L|p|}\ge0$, with the ratio continuously extended at zero. Thus $\log R\ge0$.

Set $x=bp/\pi$, $w(x)=x/\sinh(\pi x)$. From $\int e^{dx}w(x)\,dx=\tfrac12\sec^2(d/2)$ and $F(t,x)=e^{2x\arctan t}/(1+t^2)$ one obtains $\int w F(t,x)F(u,x)\,dx=1/[2(1-tu)^2]$. Therefore $A_n=[t^n]F$ has squared norm $(n+1)/2$. For fixed real $x$, removing the two leading singular terms at $\pm i$ leaves a bounded analytic function in the unit disk. First-order Taylor cancellation controls the factors of real singular order one, and the imaginary powers stay bounded there for each fixed $x$. The remainder coefficients tend to zero by the square-sum bound. Hence
\[
 A_{2n}(x)=(-1)^n\Re[(4n)^{ix}a(x)]+o(1),\qquad
 |a(x)|^2=\frac{\sinh(\pi x)}{\pi x}.
\]
For $x\ne0$ the oscillatory weighted sum $\sum_{n\le m} n^{-1+2ix}$ is bounded, since the integral is bounded and the derivative is integrable at infinity. The weighted projection diagonal divided by $\log m$ consequently tends to $1/(2\pi)$ almost everywhere. No uniform asymptotic in $x$ is needed.

Apply the scalar Jensen inequality to each compression eigenvector, multiply by two because the determinant is squared, then use Fatou on the nonnegative integrand. With $u=L|p|=\pi |x|/3$ the lower coefficient becomes
\[
 \frac1\pi\int_{\mathbb R}\log R(\pi x/b)\,dx
 =\frac{2b}{L}\left(\frac1{24}-\frac1{36}+\frac1{48}\right)=\frac5{24}.
\]
At $r=i\pi/2$ the upper coefficient is $3/8-1/6=5/24$, giving saturation. The exceptional point $x=0$ has no effect.

Finally, after subtracting the harmonic upper expression and dividing by $\log m$ as in §6, the subharmonic functions are locally bounded above by $o(1)$ and tend to zero at $i\pi/2$. On each compact disk centered there the area inequality forces the integral of the negative part to vanish. A disk strictly inside such a disk supplies points converging to any chosen interior center with values tending to zero, by a diagonal sequence of shrinking radii. At each new center integrate over disks with a fixed buffer around these moving centers. A finite chain reaches zero inside $|\Im r|<.54\pi$. This gives $r_m\to0$ with saturation, which is weaker than pointwise convergence at zero. Nonnegative Laurent coefficients allow replacement by $\Re r_m$ for the lower estimate. Convexity of the real log partition bounds the nearby value by interpolation between zero and the appropriate fixed endpoint $\pm a$. The latter has a finite upper bound after subtraction of the bulk. Its coefficient tends to zero, forcing the lower coefficient at zero to be $3/8$. The upper estimate already gives the other direction.

The exponent difference $3/8-5/24=1/6$ therefore checks. These arguments yield logarithmic-scale asymptotics. An estimate within fixed multiplicative factors requires the additional work in §8.


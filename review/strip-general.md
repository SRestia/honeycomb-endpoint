# Strip crossing mass at arbitrary height, audit of Uniform §§2–3

The copy and hash are in [uniform-audit.md](uniform-audit.md). This note supplies an independent check of the reduction from finite honeycomb paths to the finite functional, then of the power bounds on that functional. Numbered equations refer to the upstream preprint. I find no missing estimate in §§2–3 needed for $B_N\asymp N^{-1/4}$. This is a mathematical review with exact checks of the local algebra. It does not certify the later periodic and marked-polygon estimates.

## 1. Basis conventions and exact identities

Use $L=\pi/8$, $b=3L$, $\gamma=b/2$, $s=e^{2iL}$, $\kappa=(2\cos L)^{-1}$. On the two spin-one sectors of $R$, the diagonal is $v$ and the off-diagonal is $a$. In the zero-spin sector the order is $+-,00,-+$. Matrix entry indices are output first. Complex conjugation of $W$ only changes $s$ to $s^{-1}$.

Run

    python -B uniform_local.py

with assertions enabled. This check uses the Python standard library. It compares both sides of the identities directly and avoids any appeal to the trigonometric interpolation arguments in the paper. Its coefficient ring is
$$
 \mathbb Z[X^{\pm1},Y^{\pm1},z,e]/(z^{16}+1,e^2)
$$
where $X=e^{it},Y=e^{iy},z=e^{i\pi/16}$. The angle triple $(a,b,c)$ represents the monomial $X^aY^bz^c$. Every occurrence of a sine in a numerator or denominator is scaled to $2i\sin$, by taking the monomial minus its inverse. The common scaling cancels in $R,D,K$. For $W$ the common denominator is $z^2+z^{-2}$. A sparse map specifies named input and output slots and a common denominator. Multiplication contracts exactly the equal labels between output of the right map and input of the left. Comparison permutes to the same slots and cross-multiplies if denominators differ. Each denominator must be a nonzero polynomial. Consequently equality is meromorphic, valid away from poles and extendible wherever the displayed sides are regular.

The 26 checks cover (2.2), both (2.3) relations, the Yang–Baxter equation, the two boundary inversion and exchange identities, both (2.4) relations, (2.5), and the following less immediate interfaces.

* For the four auxiliary spins $A,B,C,D$ set $V=K(t)_{AB}K(y)_{CD}$. The product
$$
 R_{AD}(t+y-b) R_{BD}(y-t) R_{AC}(t-y) R_{BC}(b-t-y)
$$
fixes $V$ modulo $e^2$. The inverse transpose of each exchange uses $R(-u)$ since $R(u)R(-u)^T=I$. Replacing $t,y$ by $b-t,b-y$ reverses all four argument signs, so the dual computation works with the other boundary variable. These variables act on separate sides.
* Put $G_r=R_{CA}(b-2t)K(t-L)_{BC}K(t+L)_{AD}$ and form $G_l$ by interchanging the two $K$ arguments and replacing $t$ throughout by $r=b-t$. Direct contraction gives $Z_{CD}G_r=W_{AB}K(t)$ and $W_{AB}^TG_l=Z_{CD}^TK(r)$. The identities include the mixed orientation of the fused spin slots.
* Write $\Pi=W(ZW)^{-1}Z$ with $ZW=\operatorname{diag}(2\kappa^2,1+2\kappa^2,2\kappa^2)$. Direct tests are $\Pi_{AB}R_{Bi}(0)R_{Ai}(2L)=R_{Bi}(0)R_{Ai}(2L)$ and $R_{Ai}(b)R_{Bi}(L)\Pi_{AB}=R_{Ai}(b)R_{Bi}(L)$. This accounts for the rank drop without assuming $WZ$ itself idempotent.
* The two column reductions are $K(0)=\bar\Omega$, $J_BK(4L)=\bar\Omega$. Their scalar pairings $K(b)^T\bar\Omega$ and $K(-L)^TJ_B\bar\Omega$ equal 1. There is no free normalization left at these parameters.

### From local identities to width $N$

Products on disjoint sites and distinct auxiliary spins commute. Thus $U_A U_B$ can be written in site order as a product of local two-row factors. The Yang–Baxter exchange telescopes, giving $R_{AB}(u-v)U_A(u)U_B(v)=U_B(v)U_A(u)R_{AB}(u-v)$. The two boundary exchanges give $T(t)=T(b-t)$, while shifting both rows by $\pm\pi$ conjugates the contracted slots by $J_AJ_B$, cancelled by the boundary shifts. The four exchanges above then give $[T(t),T(y)]=0$. At $t=0$ or $4L$, the $\bar\Omega$ column is invariant by the rank-one identity with the two slots reversed, shifting the second row by $\pi$ in the latter case. This proves $T(0)=T(4L)=I$.

For $T(t-L)T(t+L)$ swap the middle two auxiliary rows. In order $B,A,C,D$ their parameters are $t-L,t+L,r+L,r-L$. Each $BA$ factor preserves $\operatorname{im}W$ and acts there by the corresponding fused $R(t+\xi_i)$. Each $CD$ factor preserves $\ker Z$ and acts on its quotient by $R(r+\xi_i)$. At $t=L-\xi_i$ the first rank test sends all $AB$ inputs into $\operatorname{im}W$. At $t=L+\xi_i$ the second test kills the entire $CD$ kernel. Indeed for the latter, $r+L+\xi_i=b$ and $r-L+\xi_i=L$. Decompose the input column with $I-\Pi_{CD}$ and $\Pi_{CD}$. The kernel part either dies directly or lands in $\operatorname{im}W\otimes\ker Z$, annihilated by $G_l^T$. The other part lifts $W_{AB}K(t)$ from the quotient. The two fused boundary contractions therefore give
$$
 T(t-L)T(t+L)=T(t)\qquad (t=L\pm\xi_i).
$$
One works at generic rapidities before taking the homogeneous limit. In particular the auxiliary swap argument need not be nonsingular after coalescence.

## 2. Scalar crossing eigenvalue

### Loop expansion and flux

A nonzero site arrow is a directed occupied edge. At general parameters, read the first and second input slots from east and south and the outputs on west and north. The entries split as the empty configuration, the single arcs $en,sw$ of weight $a$, $es,nw$ of weight $h$, straight arcs of weight $v$, and the two pairings of respective weights $c,d$. Multiply by $s$ on the arrow $e\to s$ and $s^{-1}$ on $n\to w$, conjugating when reversed. For instance the output $+-$ from input $-+$ has the two alternatives $c+d/s^2$. These phases are the exponential of $i/4$ times the signed turn with a $+\pi/2$ correction on vertical outputs and $-\pi/2$ on vertical inputs, including the boundary half-turns with phase $s^{\pm1}$. Internal corrections cancel. For a closed simple component the two orientations sum to $s^2+s^{-2}=0$. The zero boundary variables thus force the empty-empty entry of every product to be 1. This does not require positive weights.

At $\xi_i=-L/2$ and $t=\gamma$, $k=0,l=1$ and $(a,h,v,c,d)=(\kappa,\kappa^2,\kappa^2,\kappa^2,0)$. Each of the paired triangles can be visited at most once. A single $en$ or $sw$ uses one center, the other single arcs use both and only the disjoint pairing $en,sw$ remains. The path weights are exactly the physical weights including the two terminal half-links.

For a physical boundary source, sum over prefixes ending at an incident link midpoint with phase $\exp(3iW/8)$ for the true signed turn $W$. An unvisited center has the two legal extensions of turns $\pm\pi/3$ summing to the input by $2\kappa\cos L=1$. When the center was visited, the loop formed by the return to its third half-edge can be traversed in reverse. The stem is exterior by simplicity and the boundary source. The two turns from the stem are $\pm(2\pi-2\pi/3)$ since the first turn changes from $+\pi/3$ on a positive closed loop to $-\pi/3$ when reached from the stem. These phases cancel. Summing the flux over all centers cancels each interior midpoint contribution once. For a convex tiled rectangle the terminal path turns lie in $[-\pi,\pi]$ by closing along a boundary arc with the two quarter-turns. Hence total unsigned exit weight is at most $\sec(3\pi/8)$.

This bound gives summability of fixed-bottom-port returns by exhaustion. The total top-exit mass at fixed width tends to zero with height. Extend each such path in one fresh row from its exit to a prescribed side by one $sw$ and then straight $ew$ arcs. The extra length is bounded in terms of the width. The resulting side endpoint fixes the height, and cutting back at the old top recovers the path. Summing over heights is therefore bounded by the side-exit mass times a width-dependent constant.

### Spectral passage

For a matrix entry of $T(\gamma)^m$ with zero boundary variables, a system of paths contains finitely many strands determined by at most $2N$ endpoints. Terms with a top-bottom strand tend to zero by dropping mutual avoidance and using the preceding uniform single-strand bounds. The remaining top and bottom arch systems converge to the product of their half-strip sums. For a fixed pair of systems the translated copies are eventually disjoint and the summable product gives dominated convergence. Thus the power limit is rank one, with empty-empty entry 1. Jordan normal form gives simplicity of the eigenvalue 1 and strict spectral radius less than one on the complementary subspace.

In a neighborhood of these rapidities the Riesz projection of this isolated eigenvalue is analytic. It admits a Taylor expansion over the two independent square-zero variables. At zero variables the empty-empty power entries remain identically one by loop cancellation. If the nearby eigenvalue and the empty-empty projection entry are $\lambda,A$, this gives $1=A\lambda^m+O(c^m)$, $c<1$. Taking consecutive ratios gives $\lambda=1$, then $A=1$. Commutation makes the line common, and taking the empty-empty entry of $T(t)T(\gamma)^m$ shows its eigenvalue is 1 for every regular $t$ at zero variables. Conservation of total spin places both dual and primal lines in spin 0, whereas either single boundary insertion changes total spin by one. The common eigenvalue is consequently $1+e_l e_r q(t;\xi)$. It equals the trace against the common rank-one projection, which is independent of $t$.

For $\xi_i=-L/2$, the mixed coefficient of the empty-empty entry of $T(\gamma)^m$ is $m q(\gamma;\xi)+O(1)$ by the spectral gap. Equivalently it is the sum over paths from right wall to left wall in the $2m$ row rectangle. Either wall insertion places exactly one positive terminal in either row of its pair with coefficient 1. All closed components cancel, and the right-left path has total turn zero after adding an exterior closing arc, so no phase or factor of two for orientation remains. Translate the starting port to a fixed height. Each finite crossing occurs in a fraction tending to one of the $2m$ possible translations, and total mass is bounded by the flux estimate. Dominated convergence yields $q(\gamma;\xi)=2 B_N$.

### Poles and limiting zeros

Write $u=t-\gamma,\ X=\cos(2u)$. The paired denominators of the $K$ tensors give a constant times $X+\cos(2L)$ and those of the two $R$ rows per site give
$$
  (X+\cos(2\xi_i-L))(X+\cos(2\xi_i+L)).
$$
Evenness and $\pi$ periodicity reduce the cleared numerator to a polynomial in $X$. As $u=iY,\ Y\to+\infty$, the first-row values tend to $v=1,\ a=h=0,\ c=-s,\ d=-s^{-1}$. Thus $c+d/s^2=0$ in the limit and the only possible off-diagonal transition is auxiliary $+\to-$. The second row has conjugate limiting coefficients and the reverse possible transition. In the mixed contribution the auxiliary pairs begin and end at $+0$ or $0+$. Off-diagonal transitions cannot survive since neither changes an auxiliary zero. The diagonal product on site spin zero is one for each of the two choices, by $cd=1$ at the limit. The product $l(t)l(b-t)$ is asymptotic to $e^{2Y}\sim2X$. Terms with fewer boundary insertions, including derivatives of the common projection, are $O(e^Y)$. Therefore the polynomial part is $4X+\rho$.

At homogeneous rapidities $p(u)=q(\gamma+u;\xi)$ has denominator dividing $(X+1)^N(X+\cos 2L)^{N+1}$. The values $T(0)=T(4L)=I$ give zeros at $3L/2,5L/2$. The fusion equation gives zeros of $q(\gamma+u-L)+q(\gamma+u+L)-q(\gamma+u)$ at $u=L/2\pm\xi_i$ by reflecting the original nodes. Their negatives are also zeros. Near $u=0,L$ all three scalar functions are regular for rapidities close to homogeneous. For generic rapidities the near-zero nodes and their negatives are distinct, giving multiplicities $2N$ and $N$ respectively in the limit, by local uniform convergence or divided differences.

### Finite functional

The integral of $\cosh(uz)\sinh(mz)/\sinh(\pi z/2)$ over $z>0$ is $(\tan(m+u)+\tan(m-u))/2=\sin(2m)/(X+\cos 2m)$. The expansion proof is in uniform-audit.md. The domain $|\Re u|\le5L/2$ leaves a positive margin for differentiating near $m=0,L$. The odd derivatives of orders $2j-1$ at zero have successive pole orders $j$ at $X=-1$ with nonzero leading coefficients. The derivatives of orders $0,\dots,N$ at $L$ have orders $1,\dots,N+1$ at $X=-\cos(2L)$. Thus these integrals span the entire proper rational part, with functions $1,x,\ldots,x^{N-1},g$ and the $L$ jets after division by the measure's $z$ factor. The two atoms $4D(-4),\rho$ give the polynomial part. Consequently $p(u)=\mathcal L(C_u/D)$. The addition formula gives
$$
 p(u-L)+p(u+L)-p(u)=\mathcal L(C_u)
$$
and the confluent zeros impose $\mathcal L(M)=0$. The two special zeros use $C_{3L/2}/D=C_{L/2}$ and $C_{5L/2}/D=C_{3L/2}+C_{L/2}-C_{L/2}/D$. This proves all constraints of Theorem 2.1.


## 3. Positive determinants and reduction to characteristic products

Write $c_1=C_{L/2},c_3=C_{3L/2},h_0=1/D,h_1=c_1/D$, and use $F_0=M+\mathbb R c_1,F=F_0+\mathbb R c_3,G=M+\mathbb R g,G_t=M+\mathbb R C_t$, $0<t<L$. Put $d=2N+1$ and $a_*=D(-4)>0$. As functions of $x=p^2$, the complete jets at labels $\beta=m^2$ of $C_{\sqrt\beta}(x)$ form bases. For $m=L$ a change of derivative variable is triangular with nonzero diagonal. At $\beta=0$ they are consecutive monomials up to positive factors.

The Taylor coefficients $\beta^j x^j/(2j)!$ give ordered evaluation determinants by Cauchy–Binet. Both power minors are nonnegative at ordered nonnegative labels and nodes, including complete jets. Indeed strictly increasing powers on $(0,\infty)$ have at most dimension minus one zeros counted with multiplicity in a nonzero combination, by dividing by the lowest power and applying Rolle. The sign follows by taking the Wronskian at 1. Confluence and the endpoint 0 follow by ordered limits. The first consecutive minor is strictly positive even for confluent labels or nodes at 0 by the ordinary confluent Vandermonde formula. The same argument works for all initial jet subspaces, giving Chebyshev flags. Absolute convergence follows from entire series on compacts. Gram integrals are finite because the largest sum of exponential parameters is $3L/2+L<3L=b$ while $d\mu\asymp(1+p)e^{-bp}\,dp$.

For ordered nodes $X=(x_i)_{i=1}^d$, normalize $\det F_0(X)\det G(X)\prod_i d\mu(x_i)$ as probability $\nu$. Since $g=\int_0^L C_t\,dt$, this is a positive mixture of the $G_t$ densities with the determinant-normalizing constants as mixing weights. Let $e_y f$ be $f(y)$ minus its $F_0$ interpolant at $X$, and $E_y f$ the analogous error for $F$ at $(0,X)$. The expectation of the first interpolant preserves all $G$ moments by integrating its Cramer minors. Explicitly, replacing a basis row in the first determinant by $f$ and integrating replaces the corresponding row in the Gram determinant by the moments of $f$. Consequently $\mathcal L(f)/(4a_*)=\nu[e_{-4}f]+\rho\,\nu[e_0 f]/(4a_*)$. Appending two rows $c_3,h_0$ and two columns at $0,-4$ instead gives the determinant of the two mean error vectors by the same row integration. Taking its Schur complement at each fixed $X$ yields
$$
 A_0 H_{0,-4}-A_{-4}H_{0,0}=\nu[(e_0 c_3)E_{-4}h_0],\qquad
 A_y=\nu[e_y c_3],\quad H_{j,y}=\nu[e_y h_j].
$$
The sign $e_0 c_3<0$ comes from bringing column 0 past $d$ columns. Tilt by $-e_0 c_3$ to obtain $\nu_3$. Eliminating $\rho$ via $\mathcal L(c_3-h_1)=0$ gives
$$
 \frac{\mathcal L(h_0)}{4a_*}=
 \frac{A_0\nu_3[E_{-4}h_0]+H_{1,-4}H_{0,0}-H_{1,0}H_{0,-4}}{A_0-H_{1,0}}.
$$
The estimates below imply that the denominator is nonzero for large $N$.

### Interlacing in Lemma 3.2

For fixed $0<y<z$ let $r(x)=(x+y^2)/(x+z^2)$. Also consider separately $y^2=2z^2=2N^{3/2}$. Both $r$ and its inverse are bounded independently of $N$ in each regime. With $G_t$ in place of $G$ the density pairs are $(F_0,G_t)$ and $(A,G_t)$, $A=\{f\in F:f(0)=0\}$. For the tilted pair, expanding the augmented determinant at 0 after subtracting constants gives the stated space $A$. Put $U=\{f\in M:f(0)=0\}$. The reductions are through
$$
 (M,M)\subset(F_0,G_t),\qquad
 (U,U)\subset(F_0\cap\{f(0)=0\},M)\subset(A,G_t).
$$
Each step raises both dimensions by one. For a pair $(V,B)$ of dimension $m$ the expected product is $\prod_{j=1}^m r(\lambda_j)$ for the roots of
$$
 \det\!\left[\int V B^T(x-\lambda)\,\frac{d\mu}{x+z^2}\right].
$$
Here the basis vectors are evaluated at $x$. This follows by evaluating at $\lambda=-y^2,-z^2$ and taking a determinant ratio. The leading determinant is nonzero by ordered positivity. Imposing vanishing at 0 preserves the Chebyshev property on the open interval, since the extra zero is already spent at the endpoint.

A real analytic nonzero function orthogonal to a dimension-$m$ flag has at least $m$ sign changes, by interpolating the smaller set of sign changes as simple zeros in a subspace of dimension one larger. Hence a root $\lambda$ admitting $(x-\lambda)f\perp B$, $0\ne f\in V$, must be positive if real. If nonreal, rotate the complex function by a uniform phase and take its real part. On a finite ordered grid off the zeros of $f$, each adjacent pair contributes its circular angle distance divided by $\pi$ to the mean number of sign flips. The contribution for $f$ alone is at most $m-1$, and the additional argument variation of $x-\lambda$ is strictly below $\pi$. The total is therefore strictly below $m$, uniformly in the grid for that root. A nested dense exhaustion contradicts the orthogonality lower bound by monotone convergence. Exceptional phases giving identically zero real parts have measure zero. This proves reality. Adjacent levels cannot share a root. A dual root vector of the larger second space cannot belong to the smaller second space by sign counting against the larger first space. Its addition to the smaller second space spans the larger one. A smaller primal root vector multiplied by $x-\lambda$ would be orthogonal to that whole space with at most $m$ flips, impossible.

Scale all positive $\beta$ labels together to zero. Newton divided differences, subtracting constants for the vanishing spaces, give continuous bases to the polynomial limit, including the Gram entries by exponential domination. At the limit the first chain uses the common weight $d\mu'=d\mu/(x+z^2)$. The other chain has weights $x^2 d\mu',x\,d\mu',x\,d\mu'$ after factoring the forced $x$'s. Consecutive degrees for a common positive measure strictly interlace by symmetric compression and absence of shared roots. For the change of weight let $p_k,p_{k-1}$ be monic orthogonal for $x\,d\mu'$. Then $(p_k-p_k(0)p_{k-1}/p_{k-1}(0))/x$ is monic orthogonal for $x^2d\mu'$ and alternates at the roots of $p_k$. The roots cannot pass an adjacent level in the continuous deformation, proving interlacing throughout. Monotonicity and bounded range of $\log r$ give a constant product ratio at each inclusion independently of $t$. Thus it suffices to treat the symmetric pairs.

### Polynomial approximation of $M$ and $U$

For $d\mu_c\propto dp/\cosh(cp)$ normalized to mass one, $\alpha=\pi/(2c)$, the transform of $\cosh(mp)$ is $\sec(\alpha m)$ for $|m|<c$. This follows by substituting $v=e^{2cp}$ in the full-line transform and evaluating the beta integral. The product identity gives
$$
 A_m=\cos(\alpha m)\cosh(mp),\quad w_m=\tan^2(\alpha m),\quad
 \langle A_m,A_n\rangle_{\mu_c}=(1-w_m w_n)^{-1}.
$$
Expand $A_m=\sum_j P_j(x)w_m^j$ near zero. The leading power in $P_j$ has nonzero coefficient and comparison of inner products gives orthonormality. For real $|m|<c/2$ the sum of squared coefficients equals the squared norm, so the expansion holds in $L^2$ with its derivatives on compact subintervals by geometric convergence.

Choose $2L<c<b$. For $h\in M$ of unit $\mu_c$ norm its coefficients for $j\ge N$ are $q^j P(j)$ with $q=w_L<1$ and $\deg P<N$. At $j=N,\dots,2N-1$ this gives $|P(j)|\le q^{-2N}$. Lagrange interpolation at these nodes gives for $j\ge2N$ the bound $q^{-2N}(Cj/N)^N$, by bounding the sum of the reciprocal factorial products by $2^{N-1}/(N-1)!$. Thus coefficients decay as $e^{-c_1 j}$ for $j\ge C_2 N$. The polynomials themselves satisfy $|P_j(p^2)|\le C_3^{j+1}e^{cp/4}$ by taking a sufficiently small circle in the generating variable $w$. The projection through $C_2N$ has exponentially small $\mu_c$ norm on $p>C_4N$ for $C_4$ large. Since $h$ differs from that projection by an exponentially small norm, it has a fixed positive fraction of its norm on $[0,C_4N]$. There $\mu\gtrsim e^{-C_5N}\mu_c$ and globally $\mu\lesssim\mu_c$. Increasing the projection degree to $C_6N$ therefore gives relative error $\le e^{-N}$ in $\mu$ norm uniformly in $h$.

For a symmetric space the product expectation is the compression determinant of multiplication by $r$ in $L^2(\mu)$. The projection above has singular values $1+O(e^{-N})$ on the given space, so after orthonormalization its image changes that determinant by a factor $\exp(O(Ne^{-N}))$ using the uniform positive lower bound for $r$. Enlarging the space decreases this determinant if $r\le1$ and increases it if $r\ge1$, by the Schur complement. A codimension-one change costs at most a bounded factor. Both spaces contain the degree $<N$ polynomials vanishing at 0. It therefore suffices to estimate the polynomial compressions at $n=N$ and $n=\lceil C_6 N\rceil$.

### Polynomial compression bounds

Let $R_{W,n}$ be the degree-$<n$ compression determinant and let $K_{n,W'}$ be squared evaluation norm on degrees $\le n$. With $dW'=dW/(x+z^2)^2$ one has
$$
 R_{W,n}(r^2)=K_{n,W'}(-y^2)/K_{n,W'}(-z^2).
$$
Indeed the coefficient matrix of $(x+v^2)x^j$, $0\le j<n$, has signed maximal minors the vector of evaluation at $-v^2$ up to overall sign. The induced Gram determinant is consequently the full degree-$\le n$ Gram determinant times $K_{n,W'}(-v^2)$ by the adjugate identity.

For $\mu_c$ and fixed $v>0$ write $s_v=cv/\pi$. Substitution $w=-u^2$ into the generating series at $-v^2$ gives
$$
 \sum_{j\ge0}(-1)^j P_j(-v^2)u^{2j}
 = (1-u^2)^{-1/2}\cosh(2s_v\operatorname{artanh}u).
$$
Near $u=\pm1$ its modulus is comparable to $|1\mp u|^{-1/2-s_v}$ since one exponential dominates. On the rest of the closed disk it is bounded. Parseval on radius $r$ therefore gives the weighted sum of $|P_j(-v^2)|^2$ with weights $r^{4j}$ comparable to $(1-r)^{-2s_v}$. Taking $r=e^{-1/n}$ gives the upper bound $Cn^{2s_v}$ for the unweighted first $n+1$ terms. At $r=e^{-A/n}$ the tail beyond $n$ is at most $Cn^{2s_v}\sum_{k\ge0}2^{2ks_v}e^{-4A2^k}$ by that upper bound. A large fixed $A$ makes this smaller than half the full weighted sum. Thus $K_{n,\mu_c}(-v^2)\asymp n^{2s_v}$.

Take $c=b$ now. For fixed $y,z$ and $W=\mu$ or $r\mu$, the measure $W'$ lies between constants times $\mu_b/(x+Y^2)^2$ and $\mu_b$ for any fixed $Y>\max(y,z)$. For the upper evaluation bound divide each polynomial by $x+Y^2$, leaving a lower-degree polynomial plus $g_Y=(x+Y^2)^{-1}$. Its coefficients on the $\mu_b$ basis satisfy
$$
 b_j=\frac1Y\int_0^\infty e^{-Ym}
 \frac{(-\tanh^2(\alpha m))^j}{\cosh(\alpha m)}\,dm,\qquad
 |b_j|\asymp(j+1)^{-1/2-s_Y}.
$$
Indeed integrate $\cos(mp)$ against $e^{-Ym}/Y$ and pair the generating function at imaginary argument with the jet basis. Substitution $v'=e^{-2\alpha m}$ leaves a bounded positive multiple of $(v')^{s_Y-1/2}((1-v')/(1+v'))^{2j}$, giving the two bounds by integration below $1/(4(j+1))$ and exponential decay above this scale. Dyadic Cauchy–Schwarz using the kernel estimate gives $\sum_{j\ge n}|b_jP_j(-v^2)|=O(n^{s_v-s_Y})$. The full series at $-v^2$ equals $g_Y(-v^2)$ by inserting the integral and the generating function at $u=\tanh(\alpha m)$, justified by this absolute sum and constant sign inside each coefficient integral. The residual after projection onto degrees $<n$ has norm at least $(\sum_{j\ge n}|b_j|^2)^{1/2}\gtrsim n^{-s_Y}$ by Bessel's inequality. Hence its normalized evaluation is $O(n^{s_v})$, the same order as the original space. The lower bound follows from $W'\lesssim\mu_b$.

Thus $R_{W,n}(r^2)\asymp N^{2b(y-z)/\pi}$ in both fixed-parameter cases. Cauchy–Schwarz on the product ensemble gives the upper bound for $R_{W,n}(r)$ at half the exponent. The matching lower bound for $W=\mu$ follows from $R_{\mu,n}(r^2)=R_{\mu,n}(r)R_{r\mu,n}(r)$. For $y^2=2z^2=2N^{3/2}$ instead, $W'\gtrsim z^{-4}\mu_{b+\epsilon}$ and testing on a constant gives $K_{n,W'}(-z^2)\gtrsim z^4$. The same generating function on radius $e^{-1/n}$ bounds $K_{n,\mu_{b+\epsilon}}(-y^2)$ by $\exp(O((1+y)\log n))=\exp(o(N))$. This proves both conclusions of Lemma 3.2 and the exponentially small probability of $x_{N-1}<N^{3/2}$, since each of the first $N-1$ factors is then at least $3/2$.

## 4. Residuals and the normalizing coefficient

### Translation, monotone interpolation and positive products

At evaluation $-a$ with $a=0,4$, translate by $w=x+a$. The nodes $w_i=v_i+a$ are positive, where $v_i=x_i$ or the augmented list $(0,X)$ for $E_{-4}$. Retain the first $N$ polynomial rows as $1,w,\ldots,w^{N-1}$. For Taylor minors $D_J(x)$ of the remaining nonzero-label jet rows at powers $J=(j_i)$, all $j_i\ge N$, positivity at zero follows from the power determinant. Increasing one exponent with no exponent collision gives
$$
 D'_J=\sum_i(j_i+1)D_{J+\mathbf e_i},\qquad
 D'_J(0)\le\frac{\sum_i\beta_i}{2(2N+1)}D_J(0)=\theta_N D_J(0).
$$
Indeed in the pure power determinant the sum of singly incremented columns is the old determinant times $\sum_i\beta_i$ by expansion and confluence. Factorials contribute $(j_i+1)/[(2j_i+2)(2j_i+1)]$. The recurrence has nonnegative coefficients, so iteration gives $0\le D_J^{(k)}(0)\le\theta_N^kD_J(0)$. The largest label sum is $(N+5/2)L^2$. Thus $4\theta_N\to L^2<\log 2$ and $|D_J(-a)-D_J(0)|<D_J(0)$ for large $N$. Cauchy–Binet in both the evaluation determinant and the augmented error determinant expresses each error as a convex combination of errors for monomial spaces retaining the initial $N$ powers. Absolute convergence follows by expanding the finitely many determinant entries as absolutely convergent series.

For $h_0=1/D$ and $h_1=c_1/D$, the order-$1/2$ entire denominator $D$ has simple zeros at $-s_k$ with $s_k=((2\pi k+\pi/3)/L)^2$ for $k\in\mathbb Z$. The numerator $c_1$ has zeros at $-b_k$ with $b_k=((2k+1)\pi/L)^2$ for $k\ge0$. The genus-zero products follow either from the trigonometric products or the order bound and normalization at 0. After translation and normalization by $h_j(-a)$, reciprocal linear factors are Laplace transforms of exponentials of rates $s_k-a$. In $h_1$ pair each $b_k$ with the smaller $s_k$ of the same nonnegative index. The resulting factor is a mixture of the exponential and a point mass at zero, the latter with probability $(s_k-a)/(b_k-a)$. The series of random summands converges by finite total mean. Its sum $Z_j$ has survival probability bounded above by $C e^{-(\lambda_*^2-a)t}$, with $\lambda_*=\pi/(3L)=8/3$, since the independent remainder after removing the smallest rate has finite exponential moment at that rate. For $h_0$ the lower bound is $e^{-(\lambda_*^2-a)t}$ by the first summand.

The interpolation error at zero for a Laplace transform increases if a monomial exponent is increased within its rank. To see this first prepend an $e^{-tw}$ row to any ordered power list at positive increasing nodes. Multiplying columns by $e^{tw}$ reduces the first row to 1. The coefficient matrix of the remaining rows $w^j e^{tw}$ is a submatrix of the exponential of $t$ times the upper shift, totally nonnegative by the limit of products of nonnegative upper bidiagonals. Expansion into power minors proves the prepended determinant is nonnegative. Integrating in $t$ gives the same for the Laplace transform. By Cramer the old coefficient at zero-based rank $i$ has sign $(-1)^i$ allowing zeros. The new error on the old power has the same sign, by bringing the evaluation column at 0 first and the old power to position $i$. Their product is the change in the error. Applying this comparison successively from the largest power down gives a lower bound from the full consecutive list and an upper bound from just the first $N$ powers at the smallest $N$ nodes. For the upper comparison send the largest exponent to infinity first after normalizing its value at the largest node to one. Its other values tend to zero, so the column and row can be removed, then repeat.

For a consecutive list the error on $e^{-tw}$ at zero is the distribution function at $t$ of $Y$, the sum of independent exponentials of rates $w_i$, by the distinct-rate partial fraction formula. The errors on $h_j(w-a)$ therefore equal $h_j(-a)\Pr(Y\le Z_j)$. The survival bounds give an upper estimate by a constant times
$$
 \prod_{i\le N}\frac{v_i+a}{v_i+\lambda_*^2}
$$
and on $h_0$ a lower estimate by a constant times the full product. On $x_{N-1}\ge N^{3/2}$ truncation changes the product by a factor $\le\exp(O(N^{-1/2}))$. The complementary event contributes exponentially little. For $a=0$ the upper estimate can use any fixed $y^2>0$ in place of 0, then send $y\downarrow0$ in the exponent. For $a=4$ use $y=2$, with a constant extra factor if the initial node is 0. Lemma 3.2 now gives $|H_{j,0}|\le N^{-1+o(1)}$, $|H_{j,-4}|=O(1)$ and $\nu_3[E_{-4}h_0]\asymp N^{-1/4}$, since $b\lambda_*/\pi=1$ and $b(\lambda_*-2)/\pi=1/4$.

### Lower bound for $-A_0$

Write $O(X)=-e_0 c_3$. Increasing node $i$ within its rank changes $e_0 c_3$ by the old interpolation weight at 0 times the new error at the old node. The two signs are $(-1)^i$ and $(-1)^{d+i}$ by ordered determinants, so $O$ is increasing. The density ratio $\mu/\mu_b$ is proportional to
$$
 z\,\frac{\cosh(4z)+\cosh(2z)-\cosh(3z)}{\sinh(4z)},\qquad z=L\sqrt{x}.
$$
Its coefficient ratios $(2j+1)(1+4^{-j}-(9/16)^j)/4$ increase. The first increment is positive by substitution, and from $j=1$ the bracket alone increases. Positivity of the denominator coefficients then proves monotonicity by cross multiplication of derivatives.

For fixed $G_t$, a positive increasing tilt of the one-particle measure increases the expectation of $O$ under the ordered pair density. On a finite strict grid the conditional distribution in a single slot shifts upwards if any other coordinate increases. In the common support, for two candidate values $s<t'$ and two values $a<b'$ of the other slot, fix the remaining columns. The Plücker identity gives the difference of the cross products as $D(s,t')D(a,b')\ge0$, where the moving columns are appended. Restoring the two original slots changes both terms by the same overall positive sign. Each factor on the right is positive because the two arguments fill the same ordered gap among the fixed columns, hence move past each fixed column twice or not at all. This comparison holds for both determinants and the extra weight tilt reinforces the increasing conditional likelihood ratio. When several coordinates move, raise them from right to left to keep all intermediate tuples ordered. The conditional supports shift upwards as intervals. Common-quantile random single-site updates starting from the same tuple thus preserve order. The finite chains are irreducible by moving successively to the smallest tuple, and have positive holding. The order persists at equilibrium. Compact approximation for $\min(O,M)$ is legitimate because it is bounded and continuous off collisions and the collision set has zero measure. Exhaustion and then monotone convergence give the required expectation inequality for $O$.

It remains to estimate $\nu[O]$ with $\mu_b$ and $G_t$. For $A_m$ as in §3 above, its mean interpolated value at 0 as a function of $w=w_m$ has denominator $Q(w)=\prod_i(1-w b'_i)$ with $b'_i$ the transformed labels of $G_t$, and numerator degree $<d$. Indeed the preserving moments are jets of $1/(1-w b')$ and the zero-label jets of orders $0,\ldots,N-1$ contribute degree at most $N-1$ before multiplication by $Q$, whose degree is $d-N$. The other labels give the same degree bound by cancellation of their own factors. It matches $A_m(0)=1/\sqrt{1+w}$ with multiplicity at the transformed labels $a'_i$ of $F_0$. Pairings are still convergent at $w=1$, where $m=3L/2$, by the strict exponent margin. Write
$$
 (1+w)^{-1/2}=\int_1^\infty\frac{ds}{\pi\sqrt{s-1}(s+w)}.
$$
For the integrand $1/(s+w)$ the polynomial interpolation error after multiplying by $Q$ has a numerator vanishing at all $a'_i$ and value $Q(-s)$ at $w=-s$ after clearing $s+w$. At $w=1$ this gives sign $(-1)^d$ and modulus
$$
 \frac1{1+s}\prod_i\frac{1+s b'_i}{1-b'_i}
 \prod_i\frac{1-a'_i}{s+a'_i}.
$$
Both label lists are in $[0,1/3]$ and agree except for one entry. At $s=1$ the expression is bounded below by an absolute constant and its logarithmic derivative is bounded by $Cd$ for $1\le s\le1+1/d$. Integration there gives a lower bound $c d^{-1/2}$. The change from $A_{3L/2}$ to $c_3$ is a fixed positive factor. Transfer by the increasing tilt and then the positive mixture yields $-A_0\gtrsim N^{-1/2}$ uniformly.

Finally the determinant quotient in §3 has main coefficient $1+O(N^{-1/2+o(1)})$ in front of $\nu_3[E_{-4}h_0]$ and remainder $O(N^{-1/2+o(1)})$. The latter is strictly smaller order than the positive main term. Since $2B_N=\mathcal L(h_0)$ and $a_*>0$, this gives $B_N\asymp N^{-1/4}$ as claimed.


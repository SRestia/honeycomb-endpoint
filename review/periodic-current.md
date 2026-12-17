# Periodic vacuum, physical contraction and current normalization

Source [Uniform marked-polygon estimates and sharp finite bridge moments](https://github.com/openai/math/blob/4eaee87548250b2682affda7d05d947c05554bae/preprints/Uniform-marked-polygon-estimates-and-sharp-finite-bridge-moments-September-26-2026/main.pdf), §§4–5.1. I used the same file as in [the strip audit](uniform-audit.md). This review checks the periodic vacuum and the interface to the current calculation. It supplements [the independent §§4–6 review](uniform456.md). No result from §§7–10 is required for this part.

Run from this directory in ordinary Python with SymPy and python-flint installed, assertions enabled.

    python -B uniform_local.py
    python -B uniform_periodic.py
    python -B uniform_pairing.py 7
    python -B uniform_zero.py
    python -B uniform_weyl.py

The first two use only the standard library. The third is an end-to-end test on small cylinders. The fourth compares symbolic coefficients including the two integer charges and all position moments in the zero harmonic. The last is a finite exact test of the Weyl phase. The checks of general parameters below are separate from the finite-height or low-energy tests.

## A. Operators and scalar normalizations

### A.1 Local checks

Use tensors and slots from [strip-general.md](strip-general.md), with $s=e^{i\pi/4},S=\sin 2L,\xi=s^{\pm2}$, twist $K(\xi)_{pp}=\xi^p$. Write $T$ for the twisted single row on total site spin zero. The new program uniform_periodic.py verifies the following at arbitrary spectral parameters by cross multiplication in the same Laurent ring. In these formulas the auxiliary slot is $A$, and $B,C$ are sites.
$$
\begin{aligned}
R_{AB}(t)R_{AC}(y)R_{BC}(y-t)
 &=R_{BC}(y-t)R_{AC}(y)R_{AB}(t),\\
R_{AB}(t)R_{AC}(t+2L)W_{BC} &= W_{BC}R_{AF}(t+L),\\
R_{AB}(t)R_{AC}(t+b)\Omega_{BC} &=\Omega_{BC} I_A.
\end{aligned}
$$
It checks the twists on the fused slots, the rank-one auxiliary collapse at $R_{BI}(0)R_{AI}(b)$ and both twist signs. Here $\Omega^T\Omega=1$ while $\bar\Omega^T\Omega=3$. The two-site checks additionally evaluate the entire spin-zero row after tracing out the auxiliary spin. The site transpose gives the two arguments $b-t,b-y$ and the reciprocal twist. Cyclic movement of the former first site $B$ to the end intertwines by $K_B(\xi)$. For more sites the partial transpose follows by crossing at each tile with auxiliary phases telescoping. Cyclic movement follows from
$$
 K_A R_{AB}=K_B^{-1}R_{AB}K_B K_A
$$
and cyclicity of the auxiliary trace between blocks with disjoint site sets. This last restriction matters because the local factors have operator-valued entries.

Yang–Baxter and twist conservation give commutation. At $T_j=T(-v_p+jL)$ the two traced row products $T_0T_2$ and $T_0T_3$ each have a local rank drop at $p$. All other factors preserve the surviving image and act there as the fused row or identity. Since the entire image lies in the surviving subspace, the trace on its quotient is zero. This proves $T_0T_2=T_1$ and $T_0T_3=I$, whence $T_1T_3=T_2$.

### A.2 Occurrence and simplicity of the vacuum

In the empty-empty entry of any product there are only closed components. The lifted square diagram gives tangent winding $\pm 2\pi$ on a contractible simple component. A simple essential component has primitive horizontal winding. Indeed its disjoint infinite lifts in a containing band are ordered by vertical separation, and period translation cannot act transitively on more than one such lift while preserving their order. Its turn per period is zero by closing arbitrarily many lifted periods above a highest point. Thus the orientation factors in the two cases are $i,-i$ or $\xi,\xi^{-1}$. The loops cancel and the empty entry is always 1. This gives an algebra character on the finite-dimensional commuting algebra because every word has entry 1. A generic linear combination of finitely many rows separating the joint characters shows that this character occurs. Its primary projection has empty-empty entry 1 by evaluation of the polynomial projection at the character.

At positive imaginary infinity in a single site rapidity the five local weights tend to $0,0,1,s^{-3},s^3$. On site spin $p$ the diagonal auxiliary block is $K_A(s^{-3p})$ and the only remaining off-diagonal site transition is $-1\to+1$. The site-zero block splits off. Sending the test argument $t$ to the opposite infinity in this limiting row acts on the two other reduced spin sectors by $1+\xi s^{-6p}+\xi^{-1}s^{6p}$, equal to $-1$ or $3$. This distinguishes the vacuum character. The opposite site infinity reverses the exponents. A generic linear combination therefore has a simple eigenvalue on the smaller vacuum and no such eigenvalue on either other block. Since this is an open condition, adjoining generic sites preserves algebraic simplicity and analyticity of the normalized rank-one projection at the limiting point.

The same induction works with an imposed pair difference $0,\pm L,\pm2L,\pm b$ modulo $\pi$. For positive difference $u=L,2L,b$, choose the sample with zero first tile argument. On the three-dimensional sector the first two power traces are $1$ and $1+2c(u)^2$, verified identically for arbitrary $u$ in the script. The two eigenvalues besides the known 1 are $\pm c(u)$ and $|c(u)|<1$ here. Negative differences can sample at the other site. At coincidence take both tile arguments equal to $L$. The nonempty principal submatrix has diagonal $\kappa^4$ and off-diagonal entries of modulus $\kappa^4$ for either twist. Its spectral radius is at most $2\kappa^4<1$. The empty resolvent entry is $(z-1)^{-1}$ by expansion at infinity. Its cofactor does not vanish at 1, so this eigenvalue is simple. This establishes regularity at generic points on the indicated hyperplanes.

Write the projection as $P^\xi=w^\xi\ell^\xi$, both factors normalized to one at the empty index. Rationality follows by solving the eigen-equations over the rapidity field. Site transpose gives $\ell^\xi(v)=w^{\xi^{-1}}(-v)^T$. To fix the scalar of the exchange relation, take any two nonempty sites with all remaining sites empty on the output of a product acting on the empty column. After loop cancellation one arch remains. Its lift cannot extend by more than one period, since it would interlace its translate. The two possible displacements give turns $\pm\pi$ and seam factors $1$ or $\xi$. The resulting $+-, -+$ entries have the same factor times $s^{-1},s$. This remains true on the polynomial projection. In reversed site order their contributions to the empty entry of the exchange cancel by $s^2+s^{-2}=0$. Thus the exchange and cyclic intertwiners carry no scalar. The relation persists at the fusion points by regularity and forces the right images $W$ and $\Omega$. Their embedded empty entries equal one. The two extra terms in the left contraction vanish by the same two-arch phase calculation, fixing left fusion as well.

### A.3 Pole bound

After clearing the maximum pole orders of all entries of $w^\xi$ on the torus and removing coordinate factors, the common denominator is even in each $e^{iv_j}$ by spin-sign covariance. The divisor is symmetric by the invertible exchange except at the treated pair differences, where there are no poles. The symmetric group therefore acts on the defining polynomial by scalars. The alternating case would force divisibility by a coincidence factor, already excluded. Common shifts of the rapidities similarly impose homogeneity. Conjugation on real rapidities combined with reversing spins preserves the normalized column, so reciprocal conjugation preserves its divisor. With $d_N^\xi$ the single-variable degree in $e^{2iv_j}$ the total degree is $N d_N^\xi/2$. Centering by $e^{-id_N^\xi\sum v_j}$ bounds all trigonometric degrees of the resulting $F_N^\xi$ by $d_N^\xi$. The same holds for $F_N^\xi w^\xi$ by the finite single-site limits.

On spin zero the row approaches $I$ at both imaginary infinities of $t$. Its $2N$ simple cotangent residues for generic rapidities commute and sum to zero. Let $\mathcal R$ be their column and $X_j=T_j-I=c_j\mathcal R$. The fusion relations give annihilating rows $c_0-c_1+c_2+X_0c_2$ and $c_1-c_2+c_3+X_1c_3$. On the vacuum, ordered second row then first at each site, this matrix is skew with entries $r(y_k-y_j)$ at nodes $v_p,v_p+L$ for
$$
 r(u)=\cot(u+3L)-\cot(u+4L)+\cot(u+5L).
$$
The sum row of ones may replace any row. The determinant over the commuting algebra annihilates every residue by the adjugate identity. On a nonvacuum primary block some residue is invertible, since otherwise the entire eigenvalue function would be 1. Thus the determinant equals its scalar vacuum value times the projection.

For $J_N=\mathrm{Pf}(H)\prod_{j<k}p(v_k-v_j)$ with $p$ on p. 26, the pair prefactor has pole orders 2 at 0 and 1 at $\pm L$. Coinciding nodes cancel these orders. The possible between-pair Pfaffian poles at $\pm2L,\pm b$ have orders at most 1 and 2. At $4L$ the residue block is rank one, leaving at most a simple pole. The respective zeros of $p$ cancel all of them. Its growth at infinity has degree 3, and the Pfaffian entries stay bounded there. This gives degree at most $3(N-1)$ with fixed parity. The finite two-site test in the script gives
$$
 t_*=r(L)=-1/(1+S),\qquad
 J_2=\cos u\bigl(S t_*-(t_*^2/2)\cos2u\bigr).
$$
At the two roots $\cos 2u=-1-\sqrt2$ the first two cofactor differences cannot vanish together by the identity
$$
 r(u-L)+r(u+L)-2r(u)=\sin(2u)\left(-2/x+6/(x+S)-4/(x+1)\right),
 \quad x=\cos2u .
$$
At $4L$ their simple residues survive after multiplication by the simple zero of $p$. These three roots modulo $\pi$ are simple.

For generic pole counting, separate the other imaginary parts widely. Near each potential pair, distant sites have identical limiting couplings from their two nodes into every remaining node, including an appended constant node. Skew elimination of such a pair contributes $t_*$ without changing any other coupling. Divide away the nonzero leading exponential factors of the distant $p$'s. On small circles around each two-site root the renormalized Pfaffian and the relevant renormalized cofactor converge uniformly. This also covers $4L$ since the prefactor removes its poles for those cofactors. Rouché gives three simple roots per cluster with at least one nonzero cofactor, exhausting the degree. The discriminant and common-root exceptions are algebraic, so this open test suffices for generic fixed remaining rapidities.

At $4L$ itself the scalar is generically nonzero for $N\ge3$. For three sites $0,4L,e$ the single-contraction residue uses the sums of the two nodes in each of the first two pairs. The first entry $\cot(e+2L)+\cot(e+5L)$ has a simple pole at $e=3L$ multiplying the regular nonzero $\cot 2L+\cot5L=C$. All other determinant terms are regular there. Double contractions have no residue by the two-site calculation. Distant-pair elimination gives the higher-size assertion. The operator rows are regularized at both participating sites by replacing the second fusion equation with $T_0T_3=I$ and multiplying the retained first equation by the vanishing pair difference. The replacement row $c_0+c_3+X_0c_3$ is regular. In the retained row the singular $c_1,c_2$ are only simple and $X_0$ is regular. On the vacuum the new determinant is up to sign the squared vanishing difference times $\det H$, with nonzero limit. This excludes the exceptional divisor.

Away from the pair hyperplanes, a simple Pfaffian zero admits a sum-row replacement with a simple determinant zero, since $\mathrm{Pf}(H) H^{-1}\mathbf 1$ has a nonzero component there. Thus the generic one-variable denominator of the projection has degree at most $3(N-1)$. The maximum pole orders of its two factors add at each divisor because the projection contains every product of entries and both include the constant 1. This gives $d_N^i+d_N^{-i}\le3(N-1)$. The base $N=2$ follows directly. In sector order $+-,00,-+$ the vector is $(s^{-1}E,1,sE)$ with $E=S\sin u/(Q(u)-(s^2/\xi)\sin(b-u)\sin(2L-u))$. The script verifies this for both twists and arbitrary test argument. The two denominators before cancellation are $\cos L\sin2u$ and $\cos L+\sin L\cos2u$ respectively. The resulting degrees are 1 and 2.

### A.4 Wheel multiplicities and the scalar Pfaffian

At $(u,u+2L,u+5L)$ perturb the last two coordinates by $z,z'$. On $z=0$ the cleared vector is in the image of $W_{12}$. On $z'=z$ and $z'=0$ it is a scalar times the two columns $b_0,c_0$ of §4.3 by the two-site deletion, cyclic movement and spin-sign covariance. The image assertion extends across intersections by polynomial continuity. The smaller columns in $b_0,c_0$ are regular for generic spectators. In the successive empty spectator limits, membership of $\gamma b_0-\lambda c_0$ in the image forces $\gamma=\lambda$ at third-site spin 0 and $\gamma s^p=\lambda(\xi/s)^p$ at spin $p=\pm1$. Hence $b_0$ is nonzero modulo the image and the two classes are independent for $\xi=-i$. These are open rank conditions. The vector vanishes at the wheel for either twist. For negative twist its derivatives along the two lines are scalar multiples of those two classes, with difference in the image since it is the derivative along $z=0$. Both derivatives therefore vanish. The scalar denominator, its empty component, inherits these wheel orders.

Restricting to $(u,u+b)$ the smaller-list denominator divides the scalar by fusion. The wheel factors for each remaining rapidity $z$ are $\sin(z-u+2L)\sin(z-u+3L)$ raised to power $a=1$ or 2 respectively. They are independent of the smaller denominator since it has no $u$ argument. Thus $d_N^\xi\ge d_{N-2}^\xi+2a$ and the two lower bounds saturate the preceding upper bound. For $\xi=i$ the centered degree bounds imply that after dividing by the scalar fusion factors the quotient is constant. Indeed no Laurent span or monomial shift remains in the other variables and common translation removes the $u$ dependence. In the $2L$ fusion the smaller denominator includes the fused site $u+L$. Coprimality of the additional wheel factor $\cos(z-u-L)$ is exactly absence of a $4L$ divisor in the smaller list, valid for $N\ge4$. Sizes 2,3 are checked directly. The script tests both size-three scalar identities using $f_3=1/\sqrt2+\sum_{j<k}\cos(2v_k-2v_j)/2$. Fix the $2L$ coefficient to one by scaling. Applying the $b$ and $2L$ fusions to disjoint pairs in the two orders gives the same cross factor $\cos(r-L)\cos(r-2L)\cos(r+L)\cos r$ with $r$ the displacement of the pair origins. This propagates the coefficient $2\cos b$ of the $b$ fusion.

For the proposed Pfaffian $f_N$, a pole of $h=\cos/B$ is cancelled by its factor $B$ in the prefactor. At coincidence the two equal nodes cancel the simple pole in $B$. The degrees are at most $N-1$, the parity is $(-1)^{N-1}$ in each variable and the signs of simultaneous permutations of the product and Pfaffian cancel. At $b$ only the paired contraction survives, and $B(d)B(d-b)=-\cos(d-L)\cos(d-2L)$. Together with $a_N/a_{N-2}$ this gives the same coefficient $2\cos b$ for both parities. The difference has $2(N-1)$ distinct prescribed roots modulo $\pi$ in the last variable for generic others, more than its parity-reduced degree. This proves identification by induction. At the last rapidity's positive or negative imaginary infinity, the paired limits of $B/\cos$ and $h$ are opposite unit imaginaries. For even $N=2l$, the constant last column becomes the appended one of the odd Pfaffian, with factor $(\pm i)^{2l-1}(\mp i)a_{2l}/a_{2l-1}=\sqrt2$. For odd $N=2l+1$ subtract the constant multiple of the appended column and row before contracting those two slots. The factor is $(\pm i)^{2l}a_{2l+1}/a_{2l}=\sqrt2$. This also gives the normalized vector limit with an empty site.

### A.5 Physical pairing

$U=2f_N^2\ell^{-i}\prod_{j\le m}K_j(iy)w^i$ is polynomial because $\ell^{-i}=w^i(-v)^T$ and $f_N(-v)=f_N(v)$. Exchange and inverse exchange commute with the same-group twist, so the product is symmetric within each group. Each variable has period $\pi$ by cancellation of the component spin signs. The two normalized fusions pass through the twists unchanged, and the infinity reduction multiplies the smaller $U$ by 2 after division by the squared cosine product.

For $G$, a same-group pair at zero has only simple possible poles since at most one shifted kernel factor is singular. Their residues cancel by exchange. At $L$, the $00$ and $+-$ residues cancel since $CR_s(0)=4$ and the products against every spectator agree. The remaining apparent poles cancel against $D$. There are $1-\alpha_i\alpha_j$ kernel factors for each pair. The growth degree in $v_i$ is bounded by
$$
 \sum_{j\ne i,\ {\rm same}}(2+2\alpha_i\alpha_j)
 +\sum_{j,\ {\rm cross}}(2-2\alpha_i\alpha_j)
 =2(N-1)-2\alpha_i^2
$$
by equal group sums. At imaginary infinity only $\alpha_i=0$ survives after dividing by squared cosines. The phases from the $aL$ shifts in $P_{0a}$ cancel by equal group sums and the remaining factor is 2. The script checks all spectator identities at the two fusions for both kernels, including
$$
 2\lim_{d\to2L}D(d)R_s(d-L)=1,\qquad
 \lim_{d\to b} D(d)R_s(d-L)R_s(d-2L)=1.
$$
Thus $G-U$ drops two degrees at infinity and is divisible by all within-group $D$ factors by induction. The residual bounds $2(n-m)$ and $2(m-n)$ eliminate unequal nonempty group sizes. If one group is empty the bound in the nonempty group alone is negative, except the direct initial sizes. In the balanced case the only possible residual is a constant.

At $(x_1,\ldots,x_m,x_m+b,\ldots,x_1+b)$, deletion from the inside out gives the right product of $\Omega_{A_jB_j}$. For $w^i(-v)$ move the last site to the front, then delete from the outside in. Expressing back in the original order gives the twist $K_{B_j}(i)$ on $\Omega_{B_jA_j}$. The paired factors at spin $p$ on $A_j$ are $s^{-p},i^{-p}s^{p},(iy)^p$, whose product is $y^p$. Thus $Z=(1+y+y^{-1})^m$. The scalar square gives $2f_N^2=C^m\prod_{j<k}D(x_k-x_j)^2$ by the cosine identity checked in the script. On the label side $R_c(b+L)=0$ forces the first label at least the second in each pair. Equal group sums force equality individually. The three site weights each give $C$ before the $y$ weight. The nine possible external label combinations have unit interaction after removing the two $D$ factors, checked by the identity $R_s(d)^2R_c(d+b)R_c(d-b)=1$ with appropriate shifts. This eliminates the balanced constant.

At $v=0,t=L$, consider the powers of the row at fixed circumference. Lift one fixed endpoint of each strand separately. Ignoring mutual avoidance gives an upper bound because every allowed two-arc tile contains two disjoint triangle visits. After cancelling closed loops the absolute phases are one. A through-strand from a fixed bottom port has mass at most the planar strip mass $O(H^{-1/4})$ across height $H$, with the axes interchanged. All endpoint arch sums are bounded by lifting to the half-plane and the flux bound of §2. For systems without through-strands the two end systems are disjoint for all sufficiently large heights once fixed, so dominated convergence gives a rank-one limit with empty entry 1. The physical projection is therefore analytic in a neighborhood of homogeneous rapidities. A genuine minimal denominator divisor through this point would produce poles at generic points arbitrarily close, so $f_N(0)\ne0$.

Taking the lower and upper powers with twists $i,-i$ and inserting the segment twist thus yields the stated pairing. Orient a contractible component with interior on the left, or an essential one with the lower end on the left. Its phase before the upper twist switch is $i$. For indicators $a,b'$ that the respective marks are on the left, the upward seam from the first mark changes the sign by $(-1)^a$, and the segment contributes $(iy)^{a-b'}$. The forward factor $i(-1)^a(iy)^{a-b'}$ plus its inverse is zero for $a=b'$ and $y+y^{-1}$ otherwise. Positive exhaustion for $y>0$ is valid. Every separating polygon uses a distinct edge across the segment, so the Laurent degree is bounded independently of height.

### A.6 Exact end-to-end tests

The independent program uniform_pairing.py uses $\mathbb Q(e^{i\pi/8})$ in three calculations.

1. For the homogeneous positive-weight row, construct each spin-zero matrix entry by propagating the auxiliary arrow fixed at the seam and enforcing spin conservation through the tiles. Solve for the normalized eigenvector $w$ by representing multiplication by a field element as an $8\times8$ rational matrix. Verify every equation including the omitted empty one.
2. At a collision write $h(v)=\sum h_j v^j$. For the confluent kernel the entries in indices $i,j=0,\dots,N-1$ are $(-1)^i\binom{i+j}i h_{i+j}$, with an appended first unit column and negative row for odd size. This follows by extracting the leading Vandermonde from the paired Taylor determinant or by divided differences in rows and columns. Each $B$ contributes leading $-\sin^2 b/(v_k-v_j)$, so $f_N(0)$ is the confluent Pfaffian times $a_N(-\sin^2 b)^{N(N-1)/2}$.
3. Evaluate the label sum off collisions, giving both groups centrally symmetric distinct integer slopes $u_i$ within the group and $v_i=u_i v$. Each coefficient is invariant under $X=e^{2iv}\mapsto X^{-1}$ by permuting slopes within each group. It is a polynomial in $X+X^{-1}$ of degree at most $(N-1)\sum|u_i|$. Interpolate the value at 2 from field values $X=2,3,\dots$ away from all poles. Negative powers of $y$ give the same coefficients by the simultaneous spin and slope reversal.

For $N=1,\dots,7$ the dimensions were $1,3,7,19,51,141,393$. For every $0\le m\le \lfloor N/2\rfloor$ and $|h|\le m$ all comparisons were equalities in the field:
$$
 [y^h]G=2f_N(0)^2 i^h\sum_{\sum_{j\le m}p_j=h} w_p^2 .
$$
The square here is a bilinear square, with no conjugation. The test uses the proven degree bound in the third step. It verifies the numerical constants and orientations by separate algebraic constructions.

## B. Residues, traces and the Laurent finite part

### B.1 Pole splitting and contour signs

After normalizing by the all-plus term, lowering a label $a$ inserts particles at $x-jL$ for $1\le j\le 1-a$. For either kernel $H$ and sites at separation $u$, the external contribution is
$$
 \prod_{j=1}^{1-a} H(u+jL)
 \prod_{k=1}^{1-b'}H(u-kL)
 \prod_{j,k}\frac{H(u+(j-k)L)}
 {H(u+(j-k+1)L)H(u+(j-k-1)L)}=P_{ab'}(u).
$$
The first check of uniform_zero.py performs all 18 comparisons. With $A=\operatorname{res}_{-L}R_s=1/\sin(2L)$, $\tau=\sin(2L)/\sin L$, the single weight is $\tau A=2/\sqrt C$. A bound double has weight $\tau^2 A R_s(-2L)A/(R_s(0)R_s(-2L))=1$. The joint same-color interactions of two centers have vanishing orders $2,1,2$ at coincidence for single-single, single-double and double-double respectively. Hence splitting the $m$ poles first gives at most one center per site for each color. Factorials cancel the assignments to distinguishable centers. Coalescence is valid on the enclosing contours.

Write $X=\sum q_i w_i$. In the periodized product use symmetric shifts $\{0,\pm1,\pm2\}$ with multiplicities $(2,-1,+1)$ for same color, and $\{\pm3,\pm4,\pm5\}$ with multiplicities $(-1,1,-1)$ for opposite colors, in units $L$. The potential uses $\{\pm1,\pm4\}$ with multiplicities $(-1,1)$. The first moments vanish. The total pair multiplicity is $2q_iq_j$ and the total potential multiplicity is zero. Under $w_i\mapsto w_i+T$ the quotient of the product is $\exp(-4q_i X-2T)$ by neutrality. Reindexing the theta sum gives the reciprocal. This proves periodicity before binding and therefore for each bound center, with residue coordinate held fixed. The regularized collision slope is analytic and nonzero near nome 0, fixing the branch of $\tau_T$ by $\tau_\infty=\tau$.

For the first deformation begin at heights $L-\epsilon,L+\epsilon$ of opposite orientations. Move the positive doubles to $\epsilon$. Their second member remains above $L$. Same-color interactions with a bound center cannot have poles since adding the multiplicity list to its one-step shift cancels all negative orders. The only crossing while moving positive singles down to zero is their pole with a negative single at separation $-iL$ in $w$. Its $z=iw$ difference is $+L$, contributing the negative of the internal double residue. The sign from the negative partner and the sign from top minus bottom contour orientation multiply to $+1$. All bindings are disjoint, since any additional pole touching a bound pair is removed by the paired interaction. For $p,n$ positive and negative singles and $j$ matches, the number of assignments divided by $p!n!$ is $1/((p-j)!(n-j)!j!)$. Summing therefore cancels all positive double contours. The remaining negative single and double lines can be taken to $5L/2$ and $(31L/20,51L/20)$ without crossing other poles. The nearest cross-color pole is at $3L$ and all elementary separations stay below that value.

### B.2 Zero mode and contact conventions

For real $T$, Poisson summation of the theta series gives the factor $\sqrt{\pi/(2T)}$ and the exponential $2X^2/T-\pi^2 l^2/(2T)+2\pi i l X/T$. Neutrality gives $2X^2=-2\sum_{i<j}q_iq_j(w_i-w_j)^2$. This removes the quadratic growth of the periodized factors. For a shift $u$ and $U=u\bmod\pi$, the integrated logarithmic image terms equal $-(U^2-\pi U+\pi^2/6)$ by geometric expansion. The average of the leading real linear term minus its quadratic correction on $[0,T]$ is $T/6$. Together with the factor $1/2$ per shifted hyperbolic sine, the pair constant is $q_iq_j(T/3-2\log2)$. The remaining branch count is
$$
 W_{ij}=\frac1{2\pi}\sum h(2u-2U+\pi\mathbf1_{U>0}).
$$
In particular the apparent half-index of an internal double at contact is accounted for by its one-sided residue, not by a mutual winding. For any two complete preliminary species the mutual index is integral.

With the Fourier sign of the preprint, the nonzero-mode negative coefficient of a single shifted log, prior to the $1/T$ factor, is $(2\pi/p)e^{pU}/(e^{\pi p}-1)$ for $0<U<\pi$. Integrating it against $e^{2ijU}$ on $[0,\pi]$ and dividing by $\pi$ gives $2/[p(p+2ij)]$, equal to the sum of the leading sawtooth and image-log coefficients. At $U=0$ take the arithmetic midpoint, which contributes $\pi/p$ to the one-sided value. The logarithmic contact subtraction at the same position is separate. For the diagonal nonzero-mode sum with regular part $L_*$ after removing $-2\log|d|$, the original collision definition implies
$$
 \tau_T^2=\exp(T/3-2\log2-k_{gg}/T-L_*).
$$
Since $\sum_{i<j}q_iq_j$ is minus half the elementary count, the measure remaining after adding the regular diagonal is exactly $ds/(2\pi)$. The regular part for $K_0$ includes $-2\log(2\pi/T)$, converting this to $ds/T$ together with the thermal contraction. At a simple bound pole the self terms plus twice the regular part of the mutual logarithm give the fused regular part. Dividing out the unit-residue singularity leaves only a phase determined by the contour orientation.

### B.3 Weyl signs and independent momentum resets

The oscillator basis can be taken as monomials in $H_{-j}$ with $H_j=2j\partial_{H_{-j}}$. For vertex $E_q$, the positive-mode exponential acts by translating each $H_{-j}$ by $-2q\zeta^{-j}$. The creation exponential multiplies by $\exp(qH_{-j}\zeta^j/j)$. Normal ordering gives the factor $(1-\eta/\zeta)^{2qq'}$. The opposite-sign pole terms are $\zeta\eta/(\zeta-\eta)^2+\eta H(\eta)/(\zeta-\eta)$, since the spin shift contributes $\zeta\eta$ and the first derivative of the normal-ordered vertex contributes $H(\eta)/\eta$. Taking opposite radial expansions gives the stated level-one commutators. At fixed $d=N+H_0^2/4$ the zero Fourier generators act in a finite-dimensional $\mathfrak{sl}_2$ representation, so
$$
 W_q=e^{E_q[1]}e^{-E_{-q}[1]}e^{E_q[1]}
$$
flips $H_j$ and sends $E_q$ to $-E_{-q}$. The vacuum signs on momenta $0,-q$ are positive by the one- and two-dimensional representations. The oscillator-ground coefficient of $E_q$ taking $h$ to $h+2q$ is one. Conjugation therefore alternates the Weyl sign at successive steps of 2, giving $(-1)^{\lfloor(1+qh)/2\rfloor}$. Conjugating the ordinary unipotent identity by $\exp(qH[\phi]/2)$ now gives (5.5).

The script uniform_weyl.py constructs the two constant modes directly on each energy shell through $8+1/4$ by the translation and multiplication just described. For a monomial with old and new oscillator multiplicities $v_j,u_j$, the one-mode coefficient is
$$
 \sum_{c=0}^{\min(u_j,v_j)}
 \binom{v_j}c(-2q)^{v_j-c}(q/j)^{u_j-c}/(u_j-c)! .
$$
Equality of total energies enforces the zero power of $\zeta$. The script evaluates the nilpotent exponentials over rational matrices, testing the commutator, the unipotent decomposition and the Weyl action on 383 basis states in 18 shells. The sign on an arbitrary monomial includes the additional factor $(-1)^{\sum u_j}$ for the oscillator flips. Both signs of $q$ passed.

Only oscillators are traced between the two colors. At each insertion the momentum matrix element has its own incoming and outgoing momenta $H-qk,H+qk$. This independent reset is essential with unequal left counts. For $k$ original currents, replacing the ordered factor $(1-\eta/\zeta)^2$ by $-(\eta/\zeta)|1-\eta/\zeta|^2$ gives a phase exponent $qH$ at every insertion and sign $(-1)^{\binom k2}$. After reflection let the inverse counts on the right and left of the Weyl element be $n_+,n_-$. The reflected momentum is $-(H-qk-2qn_+)$, so
$$
 n_+-n_-=qH=lq-P,\qquad
 \text{Weyl sign exponent}=\left\lfloor(1-k-n_+-n_-)/2\right\rfloor.
$$
The inverse monomial exponents are $-q(H-qk)+n_+=k+n_-$ on the right and $q(H-qk)-2n_++n_-=-k-n_+$ on the left. Increasing the common count by one changes the combined original and Weyl sign exponent by $n_++n_-$ modulo 2. The original contour contributes $P$ more, so the change is $lq$ modulo 2 in each color, zero in total. There is no half-integer shift in the subsequent Poisson sum.

### B.4 Independent full finite-part calculation

In uniform_zero.py take $L$ as the unit of length and scale the Fourier frequency accordingly. Order the ten species as $R_+,R_-,S_+,D_+,S_-,D_-,I_{++},I_{+-},I_{-+},I_{--}$. Direct expansion of the multiplicity arrays gives
$$
 W_{R,L'}=\begin{pmatrix}-1&-1&0&0\\0&0&-1&-1\end{pmatrix},\quad
 W_{L',L'}=0,\quad W^V_{L'}=(-1,-2,-1,-2)^T,
$$
$$
 L^{-2} k_{RR}=\begin{pmatrix}34/3&20/3\\20/3&34/3\end{pmatrix},\qquad
 h_*=18L^2=3\pi b/4.
$$
All formulas below use scaled quantities. Write $n$ for raw counts, $q$ for charges with double slots counted twice and inverse slots zero, $a_q$ for charge-weighted offset sums, $A_L=a_q^T n$. Set $n_R=(K-S_+-2D_+,K-S_--2D_-)$ and use the two matching equations to eliminate $n_{g,+}$ in terms of $n_{g,-}$. All remaining counts, $K,l,m$ and the first position sums $r_i=i\sum s_i/L$ for every non-right species are independent symbolic variables. The three matrix coefficients of $p^{-2},p^{-1},1$ are
$$
 A=4qq^T,\quad B=4(a_q q^T-q a_q^T)-16W,\quad F.
$$
Here $F$ uses the finite Bernoulli sums at every offset. Its right-inverse entries in the same color are $16t_i a_i$, and its inverse-inverse entries are $-16|a_i-a_j|t_it_j$. All other inverse entries vanish. Choose $p_1$ agreeing with $r$ off the right slots and satisfying $q^Tp_1=A_L+4l$, and allow arbitrary second moments $p_2$. Then the right rows of $An$ and $Ap_1+Bn$ vanish identically. This checks the leading and simple poles of the saddle.

Writing $V_0$ for the potential constants, direct multiplication of the full Laurent series with $\gamma(p)=n+pp_1+p^2p_2+\cdots$ gives
$$
 -\tfrac12 n^TFn+p_1^TBn+\tfrac12p_1^TAp_1-n^TAp_2
   +m(n^TV_0-16p_1^T W^V).
$$
The script verifies as a polynomial identity that this equals the independent contour expression
$$
\begin{aligned}
 &-\tfrac12 n_{RL}^T F_{RL,RL} n_{RL}+m n^TV_0
 -\tfrac12(2A_L+8l)^2+16l\, q^T r \\
 &\quad -16\sum_{i\in L'} r_i(Wn)_i-16m\,r^TW^V
 +16\sum_{i\in I'} t_i(k_{g_i}+n_{g_i,-t_i})(r_i-a_i n_i)
\end{aligned}
$$
where $RL$ denotes the first six slots. This comparison includes all same-color and opposite-color interactions without imposing equality of the separate colors' left-particle counts. It also verifies the change of source to $n-(m\mathbf1,0)$. Replacing $m$ by $m\widehat\rho$ in that change does not affect the finite part because $\widehat\rho-1=O(p^2)$ and the common right channel has at worst a simple pole against other species.

The saddle $v_*=-K^{-1}Jn(p)$ has no common-channel singularity by the winding constraint. Its difference channel is regular because the difference eigenvalue of $K$ begins at $8/p^2$. The two right-row equations just checked force the difference between the trial right vector and the saddle in that channel to be $O(p^2)$. Its square contributes zero to the finite part. The common residual is $-h_*(\bar v-u_*)^2/T$. Thus the integer Gaussian sum has exactly the shift in (5.6) with no alternating sign. The projected trace argument and the independent finite-part check agree on the zero-mode normalization.

This note addresses through §5.1. The separate analytic convergence, contour continuation and coercivity estimates beginning in §5.2 are covered in the companion review cited at the top.


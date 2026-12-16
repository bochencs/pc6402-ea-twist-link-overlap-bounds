# Exact finite-volume twist-response, link-overlap, and distance-weighted site-overlap inequalities for zero-field Gaussian Edwards–Anderson spin glasses

## 1. Model and twist response

On the nearest-neighbor torus of side $L\ge3$ in dimension $d\ge2$, count each unoriented edge once. There are $N=L^d$ vertices and $M=dN$ edges. Spins are signs, $b_e=\sigma_i\sigma_j$ for $e=\{i,j\}$, and the $J_e$ are independent standard Gaussians. Write $\mathbb E$ for disorder expectation. At fixed finite $\beta>0$ use the positive pressure convention

$$F(J)=\beta^{-1}\log\sum_\sigma \exp(\beta J\cdot b).$$

Brackets denote the periodic Gibbs law with these weights, or its independent replicas at the same disorder. Write $m=\langle b\rangle_J$, $C=\operatorname{Cov}_J(b)$. The diagonal reflection $T_j$ negates the axial edges from layer $j$ to $j+1$ modulo $L$ in direction one. Set $T=T_1$ and

$$D=F(J)-F(TJ),\quad W=\mathbb E D^2,\quad A=\|\nabla D\|^2,\quad S=\mathbb E A,\quad H=\mathbb E\|\nabla^2D\|_F^2.$$

Gradients are in disorder coordinates; matrix norms are Frobenius. In particular $A=\|m(J)-Tm(TJ)\|^2\le4M$. The transport sign compares the two derivatives in the same coordinates. At positive temperature this is a squared response, not a count of interface edges. Let $Q=b^1\cdot b^2/M$ and $V=\mathbb E\operatorname{Var}^{\otimes2}_J(Q)$. This is a **thermal** variance averaged over disorder, not the total variance, which adds $\operatorname{Var}(\langle Q\rangle_J)$.

**Twist inequalities.** For every such box,

$$LW\le S,\qquad (L-1)S\le H\le 2\beta^2M^2V,\qquad S^2\le W(S+H). \tag{1}$$

**Seam symmetry.** For $2\le j\le L$, reversing spins in layers $2,\ldots,j$ changes precisely the bond signs on seams 1 and $j$. This bijection uses zero field and works across the wrap even for odd $L$. Thus $F(T_1T_jJ)=F(J)$ and $F(T_jJ)=F(T_1J)$. Consequently $D(T_jJ)=-D(J)$ for every $j$, including 1 by involution. Hence $\mathbb E D=0$ and $W$ is the variance.

### Hermite proof

Expand $D=\sum_\alpha c_\alpha h_\alpha$ in orthonormal products of probabilists' Hermites for the Gaussian law. Reflection in the coefficient integral gives

$$c_\alpha=-(-1)^{\sum_{e\in\text{seam }j}\alpha_e}c_\alpha.$$

Each of the $L$ disjoint seams therefore carries odd total degree on the support. Put $w_k=\sum_{|\alpha|=k}c_\alpha^2$; then $w_k=0$ below $L$. Differentiation in coordinate $e$ lowers its index by one with factor $\sqrt{\alpha_e}$. These coefficient identities follow by Gaussian integration by parts: $D$ grows at most linearly and its first two derivatives are bounded at fixed volume. For each fixed derivative the surviving indices remain distinct. The ordered second-derivative weights sum to $\sum_e\alpha_e(\alpha_e-1)+\sum_{e\ne f}\alpha_e\alpha_f=k(k-1)$. Parseval gives

$$W=\sum_k w_k,\qquad S=\sum_k kw_k,\qquad H=\sum_k k(k-1)w_k.$$

The lower bounds follow termwise, and Cauchy–Schwarz gives $S^2\le W\sum_k k^2w_k=W(S+H)$. Equivalently the remainder is $\sum_{k<l}(k-l)^2w_kw_l$.

### Periodic variance closure

Gibbs differentiation gives $\nabla F=m$ and $\nabla^2D=\beta(C-B)$ with $B=TC(TJ)T$. Both matrices are positive semidefinite, so $\operatorname{tr}(CB)=\|C^{1/2}B^{1/2}\|_F^2\ge0$. Reflection preserves the marginal disorder law; no independence of sectors is needed. Thus $H\le2\beta^2\mathbb E\|C\|_F^2$. For any vector observable $Y$ with thermal mean $\mu$ and covariance $G$, independent replicas give

$$\operatorname{Var}^{\otimes2}_J(Y^1\cdot Y^2)=\|G+\mu\mu^t\|_F^2-\|\mu\|^4=\|G\|_F^2+2\mu^tG\mu.$$

Indeed the second moment sums the squares of all joint second moments. Taking $Y=b$ yields $\mathbb E\|C\|_F^2\le M^2V$, completing (1).

### Independent conditional Poincaré proof of the lower bounds

Freeze the disorder off seam $j$. Oddness centers $D$ conditionally, so the standard Gaussian Poincaré inequality on that seam, averaged over the frozen coordinates, gives $W\le\mathbb E\sum_{e\in\text{seam }j}D_e^2$, where $D_e=\partial_eD$. Summing gives

$$LW\le S_\parallel:=\mathbb E\sum_{e\parallel 1}D_e^2\le S.$$

For any $e$, differentiating the symmetry leaves $D_e$ odd on every seam not containing $e$, at least $L-1$ seams. Applying the same conditional inequality on each and summing their disjoint contributions gives $(L-1)\mathbb E D_e^2\le\mathbb E\sum_f D_{ef}^2$. Sum over $e$ to obtain $(L-1)S\le H$ without Hermites.

From $LW\le S\le4M$ alone one gets only $W\le4dL^{d-1}$. The directional sum has just $N$ terms bounded by four, recovering **$W\le4L^{d-1}$**. This unconditional surface estimate is not claimed as new. See Pierluigi Contucci, Cristian Giardinà and Claudio Giberti (arXiv:0811.2472, introduction); L.-P. Arguin, C. M. Newman, D. L. Stein and J. Wehr (arXiv:1403.1208, introduction); C. M. Newman and D. L. Stein (arXiv:2407.17506, discussion of earlier surface bounds); and Hexiang Wang, Keheng Zhu and Mauris Chueng (arXiv:2607.18326, Theorem 3, Eq. (16), §7.1, explicit one-seam estimate).

### Fixed-box optimality

Write $g(x)=\log\sum_\sigma e^{x\cdot b}$ and $h(x)=g(x)-g(Tx)$. Factoring $2^N\prod_e\cosh x_e$ out of the partition sum leaves the sum over even edge subsets of $\prod_{e\in E'}\tanh x_e$: every other subset has a spin entering oddly. A subset odd across one seam is odd across every seam by summing degrees modulo two in the intervening slab. Size $L$ then requires only axial edges, and evenness forces a complete straight row. The common factor cancels. In the logarithm about the empty-subset term 1, every product contributing odd parity contains an odd factor; additional nonconstant factors raise its degree. Since $\tanh x=x+O(x^3)$, the first homogeneous term of $h$ is

$$P(x)=2\sum_{\text{axial rows }R}\prod_{e\in R}x_e,\qquad \deg P=L.$$

For $j=0,1,2$, Taylor-expand $\nabla^j h$ through order $L-j$. Derivatives of order $L+1$ are uniformly bounded on real arguments: derivatives of the log sum are joint cumulants of bounded bond variables, finite sums of products of moments. As $D=\beta^{-1}h(\beta J)$, homogeneity and the Taylor remainder give

$$\left\|\beta^{1-L}\nabla^j D-\nabla^jP(J)\right\|\le C_{L,d}\beta\|J\|^{L+1-j}.$$

The right side tends to zero in Gaussian $L^2$. The $L^{d-1}$ row monomials are orthonormal and purely of degree $L$. Therefore

$$\beta^{2-2L}(W,S,H)\longrightarrow4L^{d-1}(1,L,L(L-1))\qquad(\beta\downarrow0).$$

Thus $S/W\to L$ and $H/S\to L-1$. Neither lower constant can increase uniformly over positive temperatures at fixed size. This says nothing about optimality of the upper factor two, localization, or low-temperature behavior.

## 2. Localization and scaling

For every real $a$ and $K,u>0$,

$$u\,\mathbb P\{|D-a|\le K,\ A\ge uM\}\le K\sqrt{S/M^2+2\beta^2V}. \tag{2}$$

The positive Gaussian number operator $\mathcal N=J\cdot\nabla-\Delta_J=\sum_e\partial_e^*\partial_e$ acts by $k$ in degree $k$. Hence $\mathbb E(\mathcal ND)^2=S+H$. For $\epsilon>0$ take a smooth slope in $[0,1]$ equal to one on the **closed** interval $[a-K,a+K]$, tapering to zero in exterior strips of width $\epsilon$ and zero farther out. Center its primitive $f$ between its extrema; then $\|f\|_{∞}\le K+\epsilon$. Gaussian integration by parts gives

$$\mathbb E[A;|D-a|\le K]\le\mathbb E[f'(D)A]=\mathbb E[f(D)\mathcal ND]\le(K+\epsilon)\sqrt{S+H}.$$

Take the infimum over $\epsilon$, without any assumption about endpoint atoms. Restrict the left side to $A\ge uM$, divide by $M$, and insert (1). This proves (2).

At fixed $\beta$, if $V\to0$, then $S/M^2\le4/M$ makes the joint probability vanish for every bounded cost window and fixed positive response fraction. The bound is uniform in its center. If $D$ is tight, choose a large fixed window first and then remove its tail: $A/M\to0$ in probability and also in mean since $A/M\le4$. A positive lower bound on the joint probability along a subsequence instead forces positive lower limit of $V$ there.

If $W=L^{2\theta+o(1)}$, $S=L^{d_s+o(1)}$ and $V=L^{-\kappa+o(1)}$, comparing powers in (1), using $S+H\le LH/(L-1)$ for the last bound, yields

$$2\theta+1\le d_s,\qquad d_s+1\le2d-\kappa,\qquad 2d_s\le2\theta+2d-\kappa.$$

Here $d_s$ describes a mean squared response, not a presumed geometric dimension. In three dimensions $V=O(L^{-3})$ forces $S=O(L^2)$; concentration alone gives no such rate.

## 3. Direct equilibrium comparison

Use all ordered site pairs $X_{ij}=\sigma_i\sigma_j$, torus graph distance $r_{ij}$, $q=N^{-1}\sum_i\sigma_i^1\sigma_i^2$ and $U=\mathbb E\operatorname{Var}^{\otimes2}_J(q^2)$. No twist enters the following estimate:

$$\frac1{N^2}\sum_{ij}r_{ij}\mathbb E\langle\sigma_i\sigma_j\rangle_J^2\le\beta^2 M\sqrt{UV}. \tag{3}$$

**Prior input.** Wei-Kuo Chen, Heejune Kim and Arnab Sen (CKS), arXiv:2404.09409v4, **Lemma 2.2 and Proposition 2.4**, give the positive-temperature gauge character and connecting support for the even short-range model. Their support-size floor implies the total-degree floor used here. Sourav Chatterjee (arXiv:2301.04112, §2.1, Lemma 1 and corollary) is the zero-temperature precursor. Mriganka Basu Roy Chowdhury and Shirshendu Ganguly (arXiv:2507.10507) treat the zero-temperature spectral sample.

For completeness, flip the spin at vertex $v$ and all incident coupling signs. The correlation $\langle X_{ij}\rangle_J$ transforms by $(-1)^{1_{v=i}+1_{v=j}}$. Reflecting a nonzero Hermite coefficient thus forces the odd-multiplicity edges to have precisely $i,j$ as odd vertices for $i\ne j$. Each component has an even number of odd vertices, so a path connects them. Total degree is at least its length and hence at least $r_{ij}$. The diagonal is constant with distance zero. Parseval as in §1 and Gibbs differentiation give

$$\sum_{ij}r_{ij}\mathbb E\langle X_{ij}\rangle_J^2\le\sum_{ij}\mathbb E\|\nabla\langle X_{ij}\rangle_J\|^2=\beta^2\mathbb E\|\operatorname{Cov}_J(X,b)\|_F^2.$$

At fixed disorder form matrices $P,R$ with columns $\sqrt{p_\sigma}(X-\langle X\rangle)$ and $\sqrt{p_\sigma}(b-m)$, respectively, for each Gibbs probability $p_\sigma$. Then

$$\|PR^t\|_F^2=\operatorname{tr}(P^tP R^tR)\le\|P^tP\|_F\|R^tR\|_F=\|PP^t\|_F\|RR^t\|_F.$$

The last equality follows by cyclicity of trace. Since $X^1\cdot X^2=N^2q^2$, the replica identity gives $\mathbb E\|PP^t\|_F^2\le N^4U$ and $\mathbb E\|RR^t\|_F^2\le M^2V$. Disorder Cauchy–Schwarz and division by $N^2$ prove (3).

### What remains open here

If $\mathbb E\langle q^2\rangle\ge c>0$, choose $\delta>0$ small enough that $(2\delta L+1)^d/N<c/2$ eventually. This bounds the contribution of pairs closer than $\delta L$ to $N^{-2}\sum_{ij}\mathbb E\langle X_{ij}\rangle^2=\mathbb E\langle q^2\rangle$. Thus $UV\ge(c\delta L/(2\beta^2M))^2$, only order $L^{-4}$ in three dimensions. Order-one $U$ and $V$ of order $L^{-3}$ pass this test. Moreover, $U$ omits sample-to-sample fluctuations.

Reversing half an even torus relative to a configuration gives $q=0$ but only two disagreeing faces, so $Q=1-4/(dL)$. This is geometry, not an equilibrium construction. Nothing here turns arbitrary periodic pairs into twists. The estimates do not exclude annealed equilibrium TNT (concentrating link overlap but nonconcentrating $|q|$), even subsequentially, or decide replica symmetry breaking versus droplet or chaotic-pairs pictures.

## 4. Further context and limits of comparison

- Pierluigi Contucci, Cristian Giardinà and Claudio Giberti, arXiv:0811.2472, study interaction flips, concentration and interpolated overlap identities. Louis-Pierre Arguin and Michael Damron, arXiv:1010.2677, study random overlap structures and metastates. These are distinct comparisons.
- L.-P. Arguin, C. M. Newman, D. L. Stein and J. Wehr, arXiv:1403.1208 and arXiv:1601.07933; L.-P. Arguin, C. M. Newman and D. L. Stein, arXiv:1803.02308; and C. M. Newman and D. L. Stein, arXiv:2407.17506, discuss fluctuations or disorder chaos. Restricted differences between selected states cannot simply replace the optimized full-box periodic/antiperiodic difference here.
- C. M. Newman and D. L. Stein, arXiv:2611.31584, proof of Theorem 5.1, use parallel seams and relocation for ground-state critical droplets. The seam geometry itself is not a priority claim.
- For excitation geometry and state interpretation compare F. Krzakala and O. C. Martin, arXiv:cond-mat/0002055; C. M. Newman and D. L. Stein, arXiv:cond-mat/9612097 and arXiv:cond-mat/0103616; and C. M. Newman, N. Read and D. L. Stein, arXiv:2204.10345. Fixed-window visibility and global periodic overlaps are different questions.
- C. Itoi and Y. Sakamoto, arXiv:2606.18752v2, §5.2, Eqs. (5.4)–(5.5), assert bond-overlap self-averaging for almost every inverse temperature. No step relies on that assertion. Even applicable total concentration would supply a premise for (2), not a rate or a site-overlap law at every temperature.

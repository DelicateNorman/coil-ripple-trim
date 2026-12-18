# How much ripple survives current correction?

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Research note for review, 18 December 2026.

## 1. The scale at which the power supplies matter

Measure the axial positions of an array of circular coils, then adjust every current separately. How much normal field remains on an interior cylinder? We study the effect of a hard limit on each power supply. Two arrays with the same absolute placement errors can require very different currents (Section 8).

Use the following dimensionless model throughout. All logarithms are natural.

- The winding radius is one. The axial period is $2\pi$. There are $N=2M+1$ coaxial circular filaments per period, at $z_j=2\pi(j+s_j)/N$, $0\le j<N$. The only defects are axial shifts in units of the pitch. Write $s_j=tX_j$.
- The currents are $w_j/N$, with $\sum_j w_j=N$ and $|w_j-1|\le\tau=1/4$. Call such weights admissible. They may depend on the entire sample. Set
$$
 m_n(w)=\frac1N\sum_j w_j e^{-inz_j},\quad T_n=nK_1(n)I_1(n/2),\qquad
 E_N=\min_{w\ {\rm admissible}}\left(2\sum_{n\ge1}T_n^2|m_n(w)|^2\right)^{1/2}.
$$
Here $I,K$ are modified Bessel functions. Section 2 derives this vacuum RMS radial field at radius $1/2$, normalized to mean interior axial field. The minimum exists by compactness and uniform convergence; zero would require a finite atomic measure to be uniform by Fourier uniqueness.
- For the random model take independent uniform $X_j$ on $[-1,1]$. For each **fixed** real $b$, take sufficiently large odd $N$ and set
$$
 \lambda=\log N,\qquad t=\frac{\tau}{2\log\lambda+b},\qquad
 D_N(b)=\frac{\lambda}{N}\left(M+2\log E_N\right).
$$
The sign is chosen so that more ripple gives larger loss. A loss of one unit corresponds to a factor $\exp(N/(2\log N))$ in RMS field relative to $\exp(-M/2)$.

**Question.** Does $D_N(b)$ converge in probability to a deterministic value for every fixed $b$? If so, determine this function, including its zero set. A characterization by a limiting variational problem with matching upper and lower bounds would count.

**Partial result.** There are absolute $c,C,B>0$ such that with probability tending to one, for each fixed $b$,

$$
 \begin{aligned}
 -O(\lambda^2/N)&\le D_N(b)\le C e^{-b/2}+o(1),\\
 b\ge B &: \quad |D_N(b)|=O(\lambda^2/N),\\
 b\le -B &: \quad D_N(b)\ge c e^{-b/2}.
 \end{aligned}
$$

The general upper estimate holds even for arbitrary $|X_j|\le1$. These bounds leave an unknown transition and do not determine the loss even far on its positive side.

\newpage

## 2. From coil currents to moments

Take no applied uniform field and require the exterior field to decay. With the mean axial field scaled to unity, the azimuthal current sheet at radius one is the periodic distribution $2\pi\sum_j(w_j/N)\delta(z-z_j)$. The zero harmonic gives unit interior axial field and zero radial field. In units with permeability absorbed, the azimuthal vector potential of harmonic $n>0$ solves
$$
 A''+A'/r-(r^{-2}+n^2)A=-m_n\delta(r-1).
$$
Regularity at the axis, decay, continuity and the jump in $A'$ give
$$
 A=m_n I_1(n\min(r,1))K_1(n\max(r,1))
$$
by the Wronskian [6]. Taking $-\partial_z$ and applying Parseval gives Section 1. In particular,
$$
 T_n\sim 2^{-1/2}e^{-n/2},\qquad
 0<c_0 e^{-n/2}\le T_n\le C_0 e^{-n/2}\quad(n\ge1).
$$
Equal currents on the unshifted grid give RMS asymptotic to $e^{-N/2}$; the term at $n=N$ cannot be changed by trimming that grid. Our random reference is different: $M$ complex modes cost $2M$ real constraints in addition to total current.

Two useful implications follow for any $1\le K\le M+1$.

1. If admissible currents cancel modes 1 through $K$, then $E_N\le C e^{-K/2}$, since $|m_n|\le1$.
2. If no admissible currents make $\max_{1\le n\le K}|m_n|\le N^{-4}$, then $E_N\ge c N^{-4}e^{-K/2}$.

Thus polynomial slack in a lower certificate is inexpensive. In contrast, proving that **exact** cancellation fails need not give a useful field bound.

Manufacturing and subsequent corrections motivate the model [1,2]. See also the finite solenoid comparison [7] and the Gaussian misalignment model in the COMPASS-U preprint abstract [8]. We use a straight periodic solenoid to isolate discreteness and bounded current control. This is a field error on a prescribed surface, not a change in quasisymmetry, pressure equilibrium, or particle confinement. In particular the current settings have no quantization or measurement noise. Results on perturbed quadrature [3,4] and infinitesimal Fourier reweighting [5] provide comparisons, but neither a matrix condition number nor an average error decides the maximum current required.

## 3. A filtered current equation

Use pitch coordinates $x=Nz/(2\pi)$ and grid Fourier frequencies $\theta_n=2\pi n/N$, $-M\le n\le M$. Write $D$ for the periodic differentiation matrix with multiplier $i\theta_n$ (acting on $e^{i\theta_n j}$), and $S=\operatorname{diag}(s_j)$. Grid indices are cyclic. The exact evaluation operator mapping uniform samples of a trigonometric polynomial of degree at most $M$ to its shifted samples is
$$
 A=\sum_{k\ge0} S^k D^k/k!,\qquad \|A-I\|_2\le e^{\pi t}-1 .
$$
Here and below the matrix 2-norm is the induced Euclidean norm. In particular all systems used at small $t$ are nonsingular when within this norm distance $<1$ of the identity. The real matrix $D$ is skew. Consequently $A^T w$ has normalized Fourier coefficients $m_n(w)$ throughout this band, with the convention $\widehat v_n=N^{-1}\sum_j v_j e^{-i\theta_n j}$.

For integer $R\ge2$ use $D_R$ with multiplier $i\theta$ up to $|\theta|=\pi-\pi/R$, joined linearly to zero at $\pm\pi$. Let $A_R^T$ denote the series for $A^T$ with $D^{2k+1}$ replaced by $D_R D^{2k}$ (retaining the minus sign). Thus
$$
 A_R^T w=w-D_R S w+H_R w,\quad
 \|A_R^T-I\|_2\le e^{\pi t}-1,\quad
 \widehat{A_R^T w}_n=m_n(w)\quad(|\theta_n|\le\pi-\pi/R).
$$
This modifies only which frequencies are enforced; it does not linearize the physical moments.

\newpage

### Kernel bounds

In the convention $(D_R v)_j=\sum_{h\in\mathbb Z} d_h v_{j-h}$ with periodic $v$, elementary integration of the two linear pieces gives
$$
 d_0=0,\qquad d_h=\frac{(-1)^h}{h}\frac{\sin(\pi h/R)}{\pi h/R}\quad(h\ne0).
$$
These are absolutely summable so their periodization gives the exact sampled multiplier. For $1\le |h|\le R$ the difference from $(-1)^h/h$ is $O(|h|/R^2)$, and the absolute tail beyond $R$ has bounded sum. Hence $\|D_R\|_\infty\le 2\log R+C$, using the maximum absolute row sum. The Fourier series of $-\theta^2$ has absolute sum $\pi^2$ (constant magnitude $\pi^2/3$ and other magnitudes $2/h^2$). Thus $\|D^{2k}\|_\infty\le\pi^{2k}$, and summing the even terms of order at least two and the odd terms of order at least three gives
$$
 \|H_R\|_\infty\le C(t^2+t^3\log R).
$$

### Local mass of the currents

Suppose $3/4\le w_j\le5/4$ and
$|m_n(w)-\mathbf1_{n=0}|\le N^{-4}$ for $|n|\le N/4$. Then uniformly in cyclic intervals $J$ of length at most $N$,
$$
 \sum_{j\in J}w_j=|J|+O(1).
$$
Here is a proof avoiding any quadrature sign assumptions beyond the stated box. Take a real even smooth function $\phi$ supported in $(-\pi/2,\pi/2)$, with $\phi(0)=1$. Its sampled kernel
$$
 g(x)=N^{-1}\sum_{|n|\le M}\phi(\theta_n)e^{i\theta_n x}
$$
has $\sum_{l=0}^{N-1}g(x-l)=1$. Also $|g(x)|\le C(1+\operatorname{dist}(x,N\mathbb Z))^{-4}$ by four finite differences in the sum (each difference of order four is $O(N^{-4})$ and $|1-e^{2\pi ix/N}|\gtrsim\operatorname{dist}(x,N\mathbb Z)/N$). Thus $\sum_{l\in J}g(j+s_j-l)$ differs from $\mathbf1_{j\in J}$ by an amount summable over $j$ with bounded sum of absolute values: at distance $d$ from the nearer endpoint the tail is $O((1+d)^{-3})$, since $|s_j|<1/2$. For each $l$, $\sum_j w_j g(j+s_j-l)=1+O(N^{-3})$ by the assumed moment bounds. Summing over $J$ proves the claim.

By partial summation, uniformly in either direction, $1\le L\le M$,
$$
 \sum_{h=1}^L w_{j\pm h}/h=\log L+O(1).
 \tag{1}
$$
Using just $w_j\le 5/4$ here would give the wrong leading coefficient.

## 4. A deterministic construction

Take $R=\lfloor\lambda\exp(b/2-A_0)\rfloor$, for a sufficiently large absolute constant $A_0$. For every fixed $b$, eventually $2\le R\le M$ and $t\log R\le1$. Increase the shift amplitude continuously from 0 to $t$, using the same $X$. Solve $A_R^T w=\mathbf1$ throughout. The system is uniformly invertible by Section 3, so the weights are real and continuous, start at one, sum to $N$ and integrate through $K=\lfloor N(1-1/R)/2\rfloor$.

At a first contact with either current limit, (1) holds. For any amplitude $u\le t$ up to that contact, Section 3 and positivity give
$$
 |w_j-1|\le u\sum_{1\le |h|\le R}\frac{w_{j-h}}{|h|}+Cu+C u^2
 \le t(2\log R+C').
$$
The constants are independent of $A_0,b$ for sufficiently large $N$ at fixed choices. Choosing $2A_0>C'$ makes this strictly below $\tau$, a contradiction. Section 2 now yields $D_N\le C e^{-b/2}+o(1)$ for every shift pattern.

The same construction can be used at finite size: solve once and check the box and moment residuals. The proof is asymptotic and makes no assertion that this choice of $R$ is optimal.

\newpage

## 5. When all $M$ harmonics can be removed

For the full operator, keep the odd powers together:
$$
 A^T w=w-DV_s w+U_s w,\quad
 V_s=\sum_{k\ge0}\frac{D^{2k}S^{2k+1}}{(2k+1)!},\qquad
 U_s=\sum_{k\ge1}\frac{D^{2k}S^{2k}}{(2k)!}.
$$
For $\|s\|_\infty\le t$, Section 3 gives $\|V_s-S\|_\infty\le Ct^3$, $\|U_s\|_\infty\le Ct^2$. We cannot simply multiply the first of these errors by the full row norm of $D$, of order $\log N$.

To control distant coils even before proving feasibility, define $v(s)$ by
$$
 v=\operatorname{clip}_{[1-\tau,1+\tau]}\left(\mathbf1+(I-A^T)v\right)
$$
coordinatewise. For large $N$ this is a Euclidean contraction with factor below $1/2$. It agrees with the exact solution whenever the latter is in the box, including at a first contact.

**Dependence on the sample.** Both $v(s)$ and $V_s v(s)$ are Euclidean Lipschitz functions of $s$ with absolute constants. Indeed, for any $w$ in the box,
$$
 \|(S^k-(S')^k)w\|_2\le (5/4)k t^{k-1}\|s-s'\|_2.
$$
Summing with the derivative norm bounds gives a uniform Lipschitz estimate on $A^T w$ at fixed $w$. Absorbing the contraction proves the estimate on $v$; the same series argument for $V_s$ proves the other one. Both maps commute with cyclic shifts.

By differentiation of the Dirichlet kernel, the full row of $D$ at displacement $0<|h|\le M$ is
$$
 d_h^*=\frac{\pi(-1)^h}{N\sin(\pi h/N)},\qquad d_0^*=0.
$$
For $L=\lceil\lambda\rceil$ the part $q$ of any row with $|h|>L$ has zero sum by oddness and norm $\|q\|_2\le C/\sqrt L$. Thus
$$
 F(X)=q V_{uX} v(uX),\qquad 0\le u\le t,
$$
has mean zero by cyclic invariance in law and Lipschitz constant $\le Ct/\sqrt L$ in $X$.

### Uniform tail estimate

For clarity, if a function of independent uniforms on $[-1,1]$ is $a$-Lipschitz in Euclidean distance, then deviations of size $y$ from the mean have probability at most $2\exp(-c y^2/a^2)$. Indeed the uniforms are coordinatewise $2\Phi(G)-1$ for a standard normal vector $G$ and normal CDF $\Phi$, a Lipschitz transformation with constant at most one. For smooth $a$-Lipschitz $f$ and an independent copy $G'$, Jensen bounds the centered exponential moment by that of $f(G')-f(G)$. Write the latter difference as the integral of $\nabla f(Y)\cdot Y'$ along $Y=G\cos r+G'\sin r$, $0\le r\le\pi/2$. At fixed $r$ the velocity is an independent standard normal, so Jensen over $r$ bounds the exponential moment at parameter $h$ by $\exp(h^2 a^2\pi^2/8)$. Optimize and approximate general Lipschitz maps by smoothing.

Apply this estimate at $N+1$ equally spaced amplitudes in $[0,t]$ and all $N$ centers. With probability tending to one, $|F|\le C_1 t$ simultaneously, for a sufficiently large absolute $C_1$. The bound extends with an additional $o(t)$ to every amplitude by the Lipschitz estimate in $s$ and mesh error $\le t/\sqrt N$ in Euclidean distance.

On this event, suppose the solution of $A^T w=\mathbf1$ first touches a current limit. At contact $w=v$, so the distant contribution is controlled, and (1) holds. In the near row we may replace $V_s w$ by $S w$ at cost $O(t^3\log L)=O(t^2)$. Since $d_h^*=(-1)^h/h+O(|h|/N^2)$ there,
$$
 \tau\le t(2\log L+C_2).
$$
For sufficiently large fixed $b$ this is impossible. All $M$ harmonics can then be removed with high probability, giving $D_N\le O(\lambda/N)$ on that event.

\newpage

## 6. An obstruction unaffected by unused modes

We next consider sufficiently negative fixed $b$. Pick $A_1>0$ large, set
$$
 R=\lfloor\lambda\exp(b/2+A_1)\rfloor,\quad
 Q=32R,\quad K=\lfloor N(1-1/Q)/2\rfloor,\quad P=8R.
$$
Suppose admissible weights make $|m_n|\le N^{-4}$ for $1\le n\le K$. We will force a contradiction on a likely event. Write $f=A_Q^T w-\mathbf1$. Its Fourier coefficients have magnitude at most $N^{-4}$ through $K$, including zero. Elsewhere they are unrestricted. Nevertheless
$$
 \|f\|_\infty\le C,\qquad
 f_j=w_j-1-(D_Q S w)_j+O(t^2),
 \tag{2}
$$
since $t\log Q\le1$ eventually. The constant is absolute.

### An array of test sites

Let $a_l\ge0$, $l\in\mathbb Z$, sum to one and decay faster than any inverse power, with $\sum_l a_l e^{ilx}$ supported modulo $2\pi$ in $|x|\le\pi/4$. Such a sequence is obtained by normalizing the squared magnitudes of the Fourier coefficients of a nonzero smooth bump supported in $(-\pi/8,\pi/8)$; the resulting series is a normalized autocorrelation. Fix it once and for all.

At a base point $j_0$ use $j_l=j_0+Pl$, $\sigma_l=(-1)^l$. Then
$$
 \left|\sum_{l\in\mathbb Z} a_l\sigma_l f_{j_l}\right|\le N^{-3}.
 \tag{3}
$$
Indeed, the multiplier of frequency $\theta_n$ is the series at $\pi+P\theta_n$. When $|n|>K$, $\theta_n$ is within $\pi/Q$ of $\pi$ modulo $2\pi$. Since $P$ is even and $P/Q=1/4$, the multiplier vanishes. Each remaining coefficient costs at most $N^{-4}$. This test works with cyclic indexing even if $P$ does not divide $N$.

### A pattern with probability at least $\exp(-C_3 R)$

Take $r_l=\lfloor R/(1+|l|)^2\rfloor$. For every $l$ with $r_l>0$ require
$$
 \sigma_l(-1)^h\operatorname{sgn}(h) X_{j_l-h}\ge 1-|h|/r_l
 \qquad(1\le |h|\le r_l).
 \tag{4}
$$
The finitely many neighborhoods are disjoint: spacing is $8R$ and the total span is $O(R^{3/2})=o(N)$. The probability at each such site $j_l$ of meeting the whole set of inequalities around it is
$$
 \left(\frac{r_l!}{(2r_l)^{r_l}}\right)^2\ge(2e)^{-2r_l}.
$$
The claimed pattern probability follows by summing $r_l$. There are at least $c N/R^{3/2}$ independent placements using disjoint blocks. Once $A_1$ is fixed, choose $b$ sufficiently negative that $C_3 \exp(b/2+A_1)<1/2$. Then at least one complete pattern occurs with probability tending to one.

### Why the currents cannot compensate

At every constrained center, the near part of $\sigma_l(D_Q S w)_{j_l}$ is at least $t(2\log r_l-C)$ by (1), positivity and (4): the linear slack $|h|/r_l$ costs only $O(t)$ after division by $|h|$, and replacing the kernel by $(-1)^h/h$ costs $O(t)$ too. The absolute remainder from $|h|>r_l$ is at most $Ct(1+\log(Q/r_l))$, including the summable tail beyond $Q$. Thus
$$
 \sigma_l(D_Q S w)_{j_l}\ge t\big(2\log R-C[1+\log(1+|l|)]\big).
$$
This bound extends to $r_l=0$ by increasing $C$, since then $\log(1+|l|)>\tfrac12\log R$ and the whole row costs at most $Ct(1+\log R)$. For $r_l>0$ we used $r_l\ge R/(2(1+|l|)^2)$.

\newpage

Average with $a_l$, using its finite logarithmic moment. By (2), (3) and the box constraint,
$$
 t(2\log R-C_4)\le \tau+Ct^2+N^{-3}.
$$
But $2\log R=2\log\lambda+b+2A_1+o(1)$. Fix $2A_1>C_4+1$ before choosing the range of negative $b$ as above. This gives the contradiction. Section 2 implies
$$
 D_N\ge \frac{\lambda}{N}(M-K-O(\log N))=
 \frac{e^{-A_1-b/2}}{64}+o(1)
$$
with high probability. The pattern is related to the alternating example of Yu and Townsend [4, (4.1)]. Using many centers with decreasing radii makes its probability large enough while suppressing the unknown high frequencies **exactly** in (3).

## 7. Ruling out an anomalously small field

We still need a floor when the box permits full cancellation through $M$. We prove that, with high probability at each fixed $b$, no admissible choice makes all $|m_n|\le N^{-4}$ for $1\le n\le M+1$. Merely counting parameters would not exclude a near coincidence.

Fix a realization, let $p(x)$ of degree at most $M$ in the pitch convention interpolate $e^{i\theta_{M+1} x}$ at the $N$ shifted points, and put
$$
 g(x)=p(x)-e^{-i\theta_M x},\qquad
 h(x)=e^{i\theta_{M+1} x}-p(x).
$$
The first exponential aliases to $e^{-i\theta_M x}$ at integers. The difference at shifted points is bounded by $2\pi t$. By the inverse bound for $A$ and Parseval the Euclidean norm of the Fourier coefficients of $g$ is $O(t)$, and the absolute sum of coefficients of $h$ is $O(\sqrt N)$.

Call index $j$ good if $\sup_{|u|\le t}|g'(j+u)|\le1$. For each realization all but $O(Nt^2)$ indices are good. Indeed this supremum is bounded by $|g'(j)|+\int_{-t}^t |g''(j+v)|\,dv$. The two grid RMS derivative norms at any common shift $v$ are $O(t)$ by Parseval and $|\theta_n|\le\pi$, giving the assertion by the triangle inequality in Euclidean norm. Cyclic invariance gives $\Pr(0\text{ is bad})=O(t^2)$: a cyclic relabeling translates both exponentials by an integer, with the same unit phase factor, and interpolation is unique.

Condition on all shifts except $s_0$. If there is an $s_0$ with index zero good and the proposed near cancellation possible, fix any such value and form $h$ there. Its integral mean has magnitude $O(N^{-7/2})$: its weighted sum divided by $N$ is zero at the interpolating nodes, and the nonconstant modes cost at most $N^{-4}$ times their absolute coefficient sum. At any other successful $s'_0$, using **the same polynomial** but possibly different currents, the weighted average is therefore also $O(N^{-7/2})$. Only site zero can contribute. Since its weight is at least $3/4$, $|h(s'_0)|\le C N^{-5/2}$.

On $[-t,t]$ the imaginary derivative of $e^{i\theta_{M+1} x}-e^{-i\theta_M x}$ is $2\pi+O(t^2)$ uniformly. Goodness bounds the correction by one. As $h(s_0)=0$, every successful $s'_0$ is within $C N^{-5/2}$ of $s_0$. By uniform conditional density, the total success probability is at most
$$
 O(t^2)+O(N^{-5/2}/t)=o(1).
$$
Section 2 with $K=M+1$ now proves the general lower estimate of Section 1. This also completes the zero-loss result there for sufficiently large $b$.

\newpage

## 8. A finite test with identical absolute errors

Index $N=31$ by $-15\le j\le15$. Compare
$$
 s_j^{\rm out}=\operatorname{sgn}(j)/25,\qquad
 s_j^{\rm alt}=(-1)^j\operatorname{sgn}(j)/25 .
$$
Both have $s_0=0$. They even have the same multiset of signed shifts. These tests fix the pitch errors directly rather than sampling at some $b$. The supplied finite certificate proves
$$
 E_{31}^{\rm out}<2.81\cdot10^{-6},\qquad
 E_{31}^{\rm alt}>1.06\cdot10^{-5}.
$$
These are bounds on the optima, not claimed optimum settings.

**Upper bound.** Use the listed even rational current vector. Check the box and total exactly, then bound the defining square sum through $n=64$. For $n\ge2$,
$$
 I_1(n/2)\le e^{n/2},\qquad
 K_1(n)\le e^{-n}\int_0^\infty e^{-(n-1)x^2/2}\,dx\le 2 e^{-n}.
$$
For the latter use the integral with integrand $e^{-n\cosh x}\cosh x$ [6], $1+x^2/2\le\cosh x\le e^{x^2/2}$. Thus $2T_n^2\le 8n^2 e^{-n}$, with ratio of successive majorants below $1/2$ from $65$ onwards. Add $16\cdot65^2 e^{-65}$ to cover the entire tail.

**Lower bound.** For the second grid take $q(z)=\sum_{n=0}^{15}q_n\cos(nz)$ from the certificate. Every admissible choice gives
$$
 0<\delta=\frac1N\sum_j\left(q(z_j)-\tau|q(z_j)|\right)-q_0
 \le \sum_{n=1}^{15}q_n\operatorname{Re}m_n(w).
$$
Cauchy gives $E_{31}^{\rm alt}\ge \sqrt2\,\delta/(\sum_{n=1}^{15}q_n^2/T_n^2)^{1/2}$. No symmetry of candidate currents is assumed here. The test was found by fitting a cardinal polynomial at site zero, but only its rounded rational coefficients and the displayed inequalities enter verification.

**Cross-checks.** A separate full real interpolation solve gives currents between 0.946 and 1.057 for exact cancellation through 15 in the first case. In the second it requires $0.69726<w_0<0.69727$. These facts alone would not imply the RMS separation.

For a normalization check, the radial Biot–Savart integrand of a ring is proportional to $z\cos\varphi/(z^2+d^2)^{3/2}$ with $d^2=5/4-\cos\varphi$. The axial transform of $(z^2+d^2)^{-1/2}$ at $n>0$ is $2K_0(nd)$ [6]. Differentiating in $z$, including the $1/(4\pi)$ Biot–Savart factor and dividing the periodic Fourier coefficient by the mean interior field, gives the transfer magnitude as
$$
 \left|\frac{n}{\pi}\int_0^\pi \cos\varphi\,K_0\left(n\sqrt{5/4-\cos\varphi}\right)\,d\varphi\right|.
$$
Numerical quadrature agrees with Section 2 on six modes. The finite checks are independent of the asymptotic probability bounds.

\newpage

## 9. What remains

The construction spends a fixed band of modes on every sample, whereas the obstruction needs an atypical sequence of local errors. Their constants need not match. There might be cheaper patterns than (4), or a way of using the unused modes that varies with the observed defects. Even a sharp threshold for full interpolation would not, by itself, determine the ripple when interpolation is infeasible. This distinction is why the question concerns the optimized physical field.

### A finite optimization criterion

For the given shifts let $k(\eta)$ be the largest $0\le k\le M$ for which cancellation through $k$ is possible with total $N$ and trim $\eta$. Each feasibility test is linear. Equivalently, for every real trigonometric polynomial $p$ of degree at most $k$ and circular mean $\bar p$,
$$
 \left|\sum_j p(z_j)-N\bar p\right|\le\eta\sum_j |p(z_j)|.
$$
Indeed this compares each projection of the required moment correction to the support function of the image of the current box centered at zero. Finite-dimensional separation gives sufficiency. The constant term tests total current together with the other constraints.

Write $L(\eta)=(M-k(\eta))\lambda/N$. For each fixed $b$, with probability tending to one,
$$
 L(\tau+2N^{-3})-O(\lambda^2/N)\le D_N(b)
 \le L(\tau)+O(\lambda/N).
$$
For the right side use Section 2. For the left take $K=k(\tau+2N^{-3})+1$. If $K=M+1$, Section 7 suffices. Otherwise, suppose admissible weights at trim $\tau$ had moments bounded by $N^{-4}$ through $K$. Form a real grid vector $r$ with normalized Fourier coefficients $-m_n(w)$ for $1\le|n|\le K$ and zero otherwise. Then $\|r\|_2\le N^{-3}$ by Parseval. Adding $(A^T)^{-1}r$ to the weights changes each by at most $2N^{-3}$, preserves total current and cancels the moments exactly, a contradiction. Section 2 gives the bound. Thus a common limit of the two bandwidth statistics suffices, but we have not proved that the small relaxation is harmless.

### References

1. P. F. Gil and A. A. Kaptanoglu, [The ability to build vacuum stellarators is predetermined](https://arxiv.org/pdf/2612.20126v1), especially (1), (6) and Fig. 4. Their error statistic and tolerance criterion differ from ours.
2. F. Wechsung, A. Giuliani, M. Landreman, A. Cerfon and G. Stadler, [Stochastic and a posteriori optimization to mitigate coil manufacturing errors in stellarator design](https://arxiv.org/pdf/2203.10164v2), correction levels CL2 and CL3. Their optimization includes geometric adjustments.
3. A. P. Austin and L. N. Trefethen, [Trigonometric Interpolation and Quadrature in Perturbed Points](https://arxiv.org/pdf/1612.04018v1).
4. A. Yu and A. Townsend, [On the stability of unevenly spaced samples for interpolation and quadrature](https://arxiv.org/pdf/2202.04722v1), Theorem 4.1, Appendix B and Section 6.4. Alternating shifts, positivity and oversampling.
5. E. Wind-Andersen, [Alias Geometry and Density Compensation in Perturbed Fourier Sampling](https://arxiv.org/pdf/2611.02379v1). Gram error and first-order recovery under jitter.
6. NIST Digital Library of Mathematical Functions, [§10.28](https://dlmf.nist.gov/10.28), [§10.32](https://dlmf.nist.gov/10.32), [§10.40](https://dlmf.nist.gov/10.40). Wronskian, integral representations and large-argument expansions.
7. N. Nouri and B. Plaster, [Comparison of magnetic field uniformities for discretized and finite-sized standard cos $\theta$, solenoidal, and spherical coils](https://arxiv.org/pdf/1307.0864v1). Finite coil geometry and uniformity.
8. Kripner et al., [Toroidal magnetic field ripple in the presence of misaligned toroidal field coils on the COMPASS-U tokamak](https://doi.org/10.1016/j.fusengdes.2022.113378); [preprint abstract](https://doi.org/10.2139/ssrn.4165431) for the Gaussian misalignment comparison.

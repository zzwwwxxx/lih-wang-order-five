# The Lih–Wang inequality in order five

**Wenxuan Zhu**  
29 November 2026

Computer-assisted proof for all real order-five doubly stochastic matrices and every $t\in[1/2,1]$.

## 1. Statement and proof structure

Let $\Omega_5$ be the set of nonnegative real $5\times5$ matrices with all row and column sums equal to one. Let $J=J_5$ have every entry $1/5$.

**Theorem.** For every $A\in\Omega_5$ and every $t\in[1/2,1]$,

```math
\begin{aligned}
&\mathrm{per}(tJ+(1-t)A)\\
&\quad\le t\mathrm{per}(J)+(1-t)\mathrm{per}(A).
\end{aligned}
```

The permanent is the sum of the products indexed by all 120 permutations. No restriction on the support of $A$ or the length of a Birkhoff decomposition is imposed. The proof combines an exact rational certificate for the midpoint with an elementary coefficient bound, the published HD(5,4) theorem, and a Bernstein-basis argument.

## 2. Centered expansion and the cubic bound

Put $B=A-J$, $s=1-t$, and $d=\mathrm{per}(J)=24/625$. Since $B$ has zero row and column sums,

```math
\begin{aligned}
p(s)&=\mathrm{per}(J+sB)\\
&=d+c_2s^2+c_3s^3+c_4s^4+c_5s^5.
\end{aligned}
```

Write $R=\sum_{ij}b_{ij}^2$ and $T=\sum_{ij}b_{ij}^3$. Direct expansion gives

```math
c_2=\frac{3}{125}R,\qquad c_3=\frac{4}{75}T.
```

Indeed, if $\sigma_k(B)$ denotes the sum of all $k\times k$ subpermanents, then $\sigma_1(B)=0$, $\sigma_2(B)=R/2$ and $\sigma_3(B)=2T/3$, while the coefficient multiplier is $(5-k)!/5^{5-k}$. The last two identities follow by inclusion–exclusion over equal row and column indices: zero margins eliminate partitions with singleton blocks.

**Lemma.** $c_3\ge-c_2/3$.

For a probability vector $x\in\mathbb{R}^5$, set

```math
F(x)=20\sum_i x_i^3-9\sum_i x_i^2+1.
```

Let $m=\min_i x_i$ and $\delta=1-5m$. If $\delta=0$, then $x$ is uniform and $F(x)=0$. Otherwise write $x=m\mathbf{1}+\delta q$, where $q$ is a probability vector with at least one zero coordinate. Put $q_2=\sum_iq_i^2$ and $q_3=\sum_iq_i^3$. Cauchy gives $q_2\ge1/4$ and $q_3\ge q_2^2$, hence

```math
\begin{aligned}
F(q)&\ge20q_2^2-9q_2+1\\
&=(5q_2-1)(4q_2-1)\ge0.
\end{aligned}
```

Expanding directly,

```math
F(x)=\delta^2\left[(1-\delta)(3q_2-3/5)+\delta F(q)\right]\ge0.
```

Apply this to the five rows of $A$ and add. Centering gives $T+(3/20)R\ge0$, which is equivalent to the lemma.

## 3. Published input and normalization

K. A. Kopotun, *On Some Permanental Conjectures*, Linear and Multilinear Algebra 36 (1994), 205–216, [DOI: 10.1080/03081089408818290](https://doi.org/10.1080/03081089408818290), proves the Holens–Djoković inequality for $k=4$, $n\ge5$. [Author's original PDF](https://home.cc.umanitoba.ca/~kopotunk/Publications/k-lma.pdf).

With $\sigma_k(A)$ denoting the sum of **all** $k\times k$ subpermanents, the required specialization is

```math
\sigma_4(A)\ge\frac{1}{5}\sigma_3(A).
```

The general multiplier is $(n-k+1)^2/(nk)$, giving $4/20=1/5$. This uses HD(5,4), not the top-order HD(5,5) assertion.

Compare the coefficients of $z^2$ and $z$ in

```math
\mathrm{per}(A+zJ)=(1+z)^5p\!\left(\frac{1}{1+z}\right).
```

They give

```math
\begin{aligned}
\sigma_3(A)&=\frac{24}{5}+\frac{75}{2}c_2+\frac{25}{2}c_3,\\
\sigma_4(A)&=\frac{24}{25}+15c_2+10c_3+5c_4.
\end{aligned}
```

Thus the published inequality is precisely

```math
c_4\ge-\frac{3}{2}(c_2+c_3).\qquad\text{(HD4)}
```

## 4. Extending the midpoint to the full interval

Let $P=\mathrm{per}(A)-d=c_2+c_3+c_4+c_5$. The chord gap factors as

```math
(1-s)d+s\mathrm{per}(A)-p(s)=s(1-s)Q(s),
```

where

```math
\begin{aligned}
Q(s)&=c_2+(1+s)c_3\\
&\quad +(1+s+s^2)c_4\\
&\quad +(1+s+s^2+s^3)c_5.
\end{aligned}
```

Set $u=2s$. For $0\le u\le1$, the cubic Bernstein expansion is

```math
Q(s)=\sum_{j=0}^3\beta_j\binom{3}{j} u^j(1-u)^{3-j},
```

with

```math
\begin{aligned}
\beta_0&=P,\\
\beta_1&=\frac{7P-c_2}{6},\\
\beta_2&=\frac{17P-5c_2-c_3}{12},\\
\beta_3&=\frac{15P-7c_2-3c_3-c_4}{8}.
\end{aligned}
```

Section 5 certifies the midpoint gap

```math
F(A)=\frac{\mathrm{per}(A)+d}{2}-\mathrm{per}\!\left(\frac{A+J}{2}\right)\ge0.
```

Since $F(A)=Q(1/2)/4=\beta_3/4$, this implies $15P\ge7c_2+3c_3+c_4$. Using (HD4), $c_3\ge-c_2/3$ and $c_2\ge0$ gives

```math
15P\ge\frac{11c_2+3c_3}{2}\ge5c_2.
```

Consequently $\beta_0\ge c_2/3\ge0$ and $\beta_1\ge2c_2/9\ge0$. Also,

```math
\begin{aligned}
17P-5c_2-c_3
&\ge\frac{44c_2+36c_3+17c_4}{15}\\
&\ge\frac{37c_2+21c_3}{30}\ge c_2.
\end{aligned}
```

Hence $\beta_2\ge c_2/12\ge0$, while $\beta_3\ge0$ follows from the certificate. All Bernstein basis functions are nonnegative on $[0,1]$. Therefore $Q(s)\ge0$ for every $s\in[0,1/2]$, proving the theorem for every $t\in[1/2,1]$. The endpoints and $A=J$ are included directly.

## 5. The finite rational midpoint certificate

### 5.1 The original polynomial target

For 25 variables $X=(x_{ij})$, let $r_i=\sum_jx_{ij}$ and $h=(\sum_ir_i)/5$. Let $\mathcal{R}$ be averaging over row permutations, column permutations and transposition. Define the homogeneous degree-six polynomial

```math
\begin{aligned}
H(X)&=50000\mathrm{per}(X)+1920\prod_i r_i\\
&\quad-\sum_{\sigma\in S_5}\prod_i(5x_{i,\sigma(i)}+r_i),\\[4pt]
\mathcal{T}(X)&=\mathcal{R}\left[\frac{h}{100000}H(X)\right].
\end{aligned}
```

At $A\in\Omega_5$, $h=r_i=1$, so $\mathcal{T}(A)=F(A)$. Each verifier reconstructs the target from all $5^5=3125$ row assignments and all 120 permutations. For a monomial $\prod_ix_{i,j_i}$, its degree-five integer coefficient is

```math
\begin{aligned}
&1920+50000\mathbf{1}_{\{j_1,\ldots,j_5\}=\{1,\ldots,5\}}\\
&\quad-\sum_{\sigma\in S_5}6^{|\{i:j_i=\sigma(i)\}|}.
\end{aligned}
```

Multiplying by $\sum_{ij}x_{ij}$ gives denominator 500000. The rebuilt target is compared coefficient by coefficient with the saved exact data.

### 5.2 Why each Gram block is nonnegative

Work modulo the equal-row-and-column-sum relations, with common sum $h$, and put $W_{ij}=5x_{ij}-h$. Every seed, degree, monomial weight and integer group-algebra operator is specified in [certificate_data.json](certificate_data.json).

For the first 56 blocks, an operator $E$ satisfies $E=E^*$ and $E^2=\kappa E$, with $\kappa>0$. It acts only by variable permutations and belongs to the stabilizer of the corresponding monomial weight $w$. Put $z_i=E(\mathrm{seed}_i)$, and let $g$ be the positive integer normalization stored in the data. The block represents

```math
\frac{1}{\kappa g}\mathcal{R}\left[w\,z^{\mathsf{T}}Qz\right].
```

Its coefficient map uses

```math
\begin{aligned}
&\mathcal{R}(w\,\mathrm{seed}_i\,E(\mathrm{seed}_j))\\
&\quad=\frac{1}{\kappa}\mathcal{R}(w\,E(\mathrm{seed}_i)E(\mathrm{seed}_j)).
\end{aligned}
```

This identity follows from self-adjointness, $E^2=\kappa E$, invariance of $w$, and group averaging. The verifiers reconstruct the operators from their specified $YY^*$ definitions and check these identities and the required commutation and stabilizer conditions exactly. No completeness claim about a sum-of-squares cone is needed.

The 56 blocks consist of 24 unweighted cubic-square blocks, 17 quadratic-square blocks weighted by $x_{11}x_{12}$, and 15 quadratic-square blocks weighted by $x_{11}x_{22}$. Group averaging includes the corresponding positions throughout the matrix. The remaining ten blocks have the form $\mathcal{R}(w\ell^{\mathsf{T}}Q\ell)$, where $w$ is a specified product of four distinct entries and $\ell$ is an explicit vector of linear forms.

All 66 Gram matrices $Q$ are rational positive definite matrices. Every weight is nonnegative at $X\ge0$. Each displayed averaged weighted square is therefore nonnegative on $\Omega_5$.

### 5.3 Exact coefficient identity modulo the ideal

Degree-six monomials reduce to 156 orbit coordinates under $\mathcal{R}$. The $156\times315$ integer matrix $E_0$ is reconstructed by multiplying specified degree-five monomials by the first-row-sum minus the second-row-sum and then averaging. Every column vanishes on $\Omega_5$.

The stored integer projection $\Pi$ is checked by exact arithmetic to satisfy

```math
\begin{aligned}
\Pi E_0&=0,\\
\mathrm{rank}(E_0)&=130,\\
\mathrm{rank}(\Pi)&=26.
\end{aligned}
```

Thus $\ker\Pi=\mathrm{col}(E_0)$. Each verifier rebuilds the Gram coefficient maps and checks all 26 rational equations

```math
\Pi[\text{sum of the 66 blocks}]=\Pi[\mathcal{T}].
```

It follows that the difference is an explicit member of the reconstructed relation space and vanishes on $\Omega_5$. The block sum is nonnegative, so $F(A)=\mathcal{T}(A)\ge0$. Section 4 completes the full-interval argument.

The certificate has 1939 independent upper-triangular rational parameters. The 66 Gram blocks give 336 strictly positive exact LDL pivots. Historical independent integer Bareiss/Sylvester checks also passed; the two distributed full verifiers use exact rational LDL checks. Floating-point eigenvalues, solver statuses and hash tests are not proof inputs.

## 6. Reproducibility, dependencies and status

The exact certificate and all three Python programs are included in this repository. Python 3.10 or later and the standard library suffice. Run:

```sh
python -I verify.py
python -I verify_alternate.py
python -I verify_bridge.py
```

The first two reconstruct and certify the midpoint representation. The third checks the finite polynomial identities and rational linear implications in the interval bridge; it does not reprove Kopotun's external theorem or replace the analytic nonnegativity argument. The recorded [primary](verification/primary.json), [alternate](verification/alternate.json) and [bridge](verification/bridge.json) outputs are included. Both midpoint verifiers passed: 3,125 row assignments, 120 permanent terms, 26 exact coefficient equations and 66 positive definite Gram blocks (336 positive pivots). Recorded midpoint verification times were 10.935 s and 14.671 s; these are verification costs, with no speedup claim. The exact certificate occupies 909,084 bytes.

The external mathematical input is HD(5,4). The cubic bound and the interval argument are proved above. The finite certificate and exact checks establish the midpoint without numerical sign decisions. This record concerns order five only. General dimension remains outside the theorem, and this note makes no claim of external peer review, publication priority or complete formalization.

Prepared with assistance from OpenAI Codex in the derivation, exact computation and exposition. The saved verification results are reproducibility evidence, not an external review.

### References

1. K. A. Kopotun, *On Some Permanental Conjectures*, Linear and Multilinear Algebra 36 (1994), 205–216. [DOI](https://doi.org/10.1080/03081089408818290).
2. D. K. Udayan and K. Somasundaram, *Lih Wang's and Dittert's conjectures on permanents*, Special Matrices 12 (2024), 20240006. [DOI](https://doi.org/10.1515/spma-2024-0006).
3. G.-S. Cheon and I. M. Wanless, *An update on Minc's survey of open problems involving permanents*, Linear Algebra and its Applications 403 (2005), 314–342. [DOI](https://doi.org/10.1016/j.laa.2005.02.030).
4. Y. Lavi, *Lih–Wang convexity inequality*, Minc's list, Conjecture 34. [Research status page](https://yair-lavi.com/mincs-list/conjecture-34/index.html). This listing is background, not a proof input.

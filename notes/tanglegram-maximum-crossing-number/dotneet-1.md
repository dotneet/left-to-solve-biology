# A uniform bound of 17 on the normalized tanglegram error

Write $\gamma(n)$ for the largest minimum crossing number over all binary tanglegrams on $n$ matched leaves. For independent fair signs put
$$
 \mu(s)=\mathbb E|\epsilon_1+\cdots+\epsilon_s|,\qquad
 C=\frac12\sum_{j\ge0}2^{-j}\mu(2^j),\qquad
 D_n=\frac12\binom n2-\gamma(n).
$$

**Theorem.** For every positive integer $n$,
$$
 \boxed{\displaystyle Cn-D_n\le 17\,n^{3/4}.}
$$
Equivalently this gives the upper bound $\gamma(n)\le n(n-1)/4-Cn+17 n^{3/4}$. A second estimate gives $D_n>n$ for $n\ge300000$ without using biased signs. The exponent is known to be sharp along powers of two. This note reduces the uniform constant 3500 in (III) below. It does not determine an optimal constant or an exact value of $\gamma$.

Here are the dependencies, all by **sturdy4days**. The labels preserve the order of the earlier series.

* [I, desk #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md), in particular the split potential, geometric bound and integral for sign sums in Sections 2–5.
* [III, desk #5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md), especially the use of two different cuts and of triangle defects. This extends the method of [II, #5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md).
* [IV, desk #5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md), Sections 1–3 on biasing a subset of the signs, including the case of an arbitrary shift.

Three changes will be useful. A scalar potential at a merge controls the **square** of the triangle defect without choosing an intermediate cut. A quantitative version of the biased-sign estimate interpolates directly between two cut prices. Finally the budget of smaller children can be integrated against a continuous weight. The proof of the biased-sign estimate, including the small exceptional cases, is at the end.

## 1. The cut prices

Identify matched labels. With child sets $A_1,A_2$ at a left vertex $u$ and $B_1,B_2$ at a right vertex $v$, put
$$
 H_{uv}=|A_1\cap B_1||A_2\cap B_2|-|A_1\cap B_2||A_2\cap B_1|,
 \qquad G=\max_{x,y} x^\mathsf{T} H y
$$
for arbitrary signs at internal vertices. Each pair of labels contributes at its two lowest common ancestors. Independent child switches give precisely these row and column sign changes, so $2D_n$ is the least possible $G$.

A cut at $q\ge1$ makes groups of the maximal subtrees with at most $q$ leaves. The top vertices have size greater than $q$. All other internal vertices are called small. For a left split $u$ write
$$
 W_u(q)=\mathbb E\left|\sum_{|v|>q}H_{uv}\epsilon_v\right|.
$$
The transpose version is $W'_v(p)$. These quantities decrease weakly as the opposite threshold increases, by conditioning. Let $a,b$ count the two child sets by opposite group, and let $m=a+b$. Use $\|\cdot\|$ for Euclidean norm. Write
$$
 c=\sqrt{2/\pi},\qquad K=\frac{c}{2-\sqrt2},\qquad c_0=\sqrt2.
$$
Recall the following potential from I. Let $T$ interpolate linearly between $T(2^i)=2^{i-1}\sum_{j\ge i}2^{-j}\mu(2^j)$. For a nonzero count vector $z$ use $F(z)=C\|z\|_1$ on one occupied group, $F(z)=T(\|z\|_1)$ on distinct groups (every occupied count is one), and $F(z)=K\|z\|$ otherwise. The first two rules agree on a unit. Put
$$
 P=F(a)+F(b)-F(m),\qquad \tau_u(q)=\|a\|+\|b\|-\|m\|.
$$
By I, $P\le W_u(q)$ and $F(z)\le c_0\|z\|$. For the slight numerical tightening in the latter, $T(s)\le K\sqrt s$ for $s\ge2$ by summing $\mu(2^j)\le c\,2^{j/2}$ for $j\ge1$ and interpolating. Summing through $j=4$ gives
$$
 C\le\frac12+\frac14+\frac{3}{16}+\frac{35}{256}
       +\frac{16\binom{16}{8}}{32\cdot 2^{16}}+\frac{1.363}{\sqrt{32}}<\sqrt2.
$$
Here $1.36<K<1.363$.

For the table of group intersections at cuts $(p,q)$ let $S_L(p,q)$ be the sum of row norms and $S_R(p,q)$ the sum of column norms. Summing the small left potentials telescopes to at least $Cn-c_0 S_L(p,q)$. The transpose lower bound uses $S_R(p,q)$. For any cuts,
$$
 G\ge \sum_{|u|\le p} W_u(q)+\sum_{|v|\le q} W'_v(p).                    \tag{1}
$$
Each of the mixed rectangles can attain its expectation by first choosing its top signs and optimizing its small signs. They have disjoint sign variables. Negating both sets of signs in one rectangle if necessary makes the sum of the other two contributions nonnegative.

## 2. A merge inequality

Write $A=\|a\|_1\le\|b\|_1$, $s=|u|$, $\alpha=A/s$ and $V=\sum_{|v|>q}H_{uv}^2$. For every $f>0$ we claim
$$
 \boxed{\displaystyle
 \tau_u(q)^2\le \frac{2 A}{\sqrt{3s}}\sqrt V,\qquad
 \tau_u(q)\le f W_u(q)+\frac{A}{\sqrt6 f\sqrt{s}}.}                    \tag{2}
$$

As in III, $\tau_u(q)\le\|a-\alpha m\|$. Indeed, if $a,b$ have lengths $X,Y$ with angle $\phi\in[0,\pi/2]$, the defect is $2XY(1-\cos\phi)/(X+Y+\|m\|)$. This is at most $XY\sin\phi/\|m\|$, the distance from $a$ to the line through $m$.

Use the opposite group tree, dropping empty groups and suppressing unary merges. At every node define $M=a/\alpha$ and $z=M-m$ using the respective totals there, so $M\ge0$, $z\ge-m$ and at the root $(m,M,z)=(s,s,0)$. At a merge with integer masses $x,y\ge1$ and children $l,r$, put $d^*=y z_l-x z_r$. This is the original determinant divided by $\alpha$, up to sign. All dropped coefficients are zero.

For $\eta>0$ write
$$
 L(h)=\sum_{i=1}^{h-1}2(1-\sqrt{2\eta i})_+\le
 \int_0^{1/(2\eta)}2(1-\sqrt{2\eta t})\,dt=\frac1{3\eta}.
$$
We have the pointwise charge
$$
 -2z_l z_r\le \eta(d^*)^2
 +M_l[L(x+y)-L(x)]+M_r[L(x+y)-L(y)].                                  \tag{3}
$$
Only opposite signs need proof. Orient them as $z_l=u_0>0$, $z_r=-v_0<0$ with $v_0\le y$. First take $v_0=y$. Subtract the square charge and divide by $M_l=x+u_0$ to obtain
$$
 y\left(2-\frac{2x}{x+u_0}-\eta y(x+u_0)\right)
 \le 2y(1-\sqrt{2\eta xy})\le L(x+y)-L(x).
$$
The last sum has $y$ terms with indices at most $x+y-1\le xy$. For general $v_0$ apply this bound with $u_0 y/v_0$ and $y$, and multiply back by $(v_0/y)^2$. The new multiplier of the $L$ difference is at most $x+u_0$.

The left side of (3) is $z_l^2+z_r^2-z_{\rm parent}^2$. All $M$ terms telescope as well. Hence
$$
 \sum_{\rm groups}z_j^2\le\eta V/\alpha^2+s/(3\eta).
$$
Minimize in $\eta$ (let it tend to infinity if $V=0$) and multiply by $\alpha^2$. This gives the first bound of (2). The second follows from $W_u(q)\ge\sqrt{V/2}$ and AM–GM.

## 3. Cumulative estimates

Use
$$
 \lambda=8,\quad t=\lambda\sqrt n,\quad N=n^{3/4},\quad
 E_L=\sup_{q\ge t}\sum_{|u|>t}\tau_u(q)
$$
and its transpose $E_R$. Telescoping the norms above the left cut gives
$$
 S_L(t,q)\le\sqrt{nq}+E_L\qquad(q\ge t),                                 \tag{4}
$$
since the count vector at the root has total $n$ with each entry at most $q$. Similarly $S_R(p,t)\le\sqrt{np}+E_R$ for $p\ge t$. Keep the slack
$$
 U=\frac{G-2Cn}{N}+c_0\left(2\sqrt\lambda+\frac{E_L+E_R}{N}\right)\ge0
$$
by (1) at $(t,t)$ and (4).

For $y\ge1$ define
$$
 X(y)=\frac1N\sum_{t<|u|\le ty^2}W_u(t).
$$
We need two bounds, also valid after transposing. For $0<\theta\le1/9$,
$$
 \begin{aligned}
 X(y)&\le U+c_0\sqrt\lambda(y-1),\\
 X(y)&\le U/\theta+2\theta c_0\sqrt\lambda(y-1).
 \end{aligned}                                                          \tag{5}
$$
For the first, take cuts $(ty^2,t)$ in (1). Retain the indicated left rows and telescope only up to $t$ on each side. The costs are at most $c_0 S_L(t,t)$ and $c_0 S_R(ty^2,t)$.

For the second, we use this local version of the biased-sign argument of IV, proved in Section 5. At any split with determinant vector $d$ on the opposite top, take independent signs $\xi$ with means bounded in magnitude by $\theta$ on a subset $J$, fair elsewhere. Let $W_0$ be the fair expected absolute sum with $J$ omitted. If $m$ has a repeated group take any real $w$. For distinct groups take $w=0$. Then
$$
 \mathbb E|d\cdot\xi+w|\ge (1-2\theta^2)P+2\theta^2 W_0.                 \tag{6}
$$

At cuts $(t,t)$ take the right top signs independently fair. Optimize the left small signs against them (ties fixed). Conditional on those top signs, choose the left top signs independently. On $J=\{u:t<|u|\le ty^2\}$ give each sign conditional mean $\theta$ times the sign of its coefficient from the right top, and elsewhere mean zero. This earns $\theta N X(y)$ on the top rectangle in expectation. Finally optimize all small right signs. Their coefficients include fixed shifts from the small left signs. In the distinct case the shift vanishes, since no two labels of the split are together in a left group.

Apply (6) to each small right split. Its $W_0$ is exactly $W'_v(ty^2)$. The two terms in (6) therefore telescope, using the local lower bound on $W_0$ at the coarser left cut. Including the optimized left small signs,
$$
 G\ge\theta N X(y)+2Cn-c_0\left[S_L(t,t)+(1-2\theta^2)S_R(t,t)
                          +2\theta^2 S_R(ty^2,t)\right].
$$
This counts every matrix entry once. Substituting (4) proves (5).

The budget for smaller children uses a different measure. With $A_u$ the smaller child size,
$$
 \frac1n\sum_{t<|u|\le ty^2}A_u\le\frac12+\log_2 y.                    \tag{7}
$$
Use $\Phi(s)=s(1+\log_2(s/t))/2$ for $s>t$ and zero below or at $t$. At a split of size $s>t$ it drops by at least $A_u$. When both children are larger than $t$ this is the binary entropy bound $H_2(\alpha)\ge2\alpha$ on $[0,1/2]$. When only the larger is above $t$, use $(1-\alpha)\log_2(1/(1-\alpha))\ge\alpha$. Both follow by concavity and the endpoints. If neither is above $t$ the claim follows from $s/2\ge A_u$. Sum up to the frontier at $ty^2$.

## 4. Integrating the two prices

Use the positive continuous weight
$$
 h(y)=
 \begin{cases}
 1/2 & 1\le y\le2,\\
 1/y & 2\le y\le16,\\
 1/16 & 16\le y\le32,\\
 2/y & 32\le y\le64,\\
 (64/y)^{3/4}/32 & y\ge64.
 \end{cases}
$$
Both $h$ and $g(y)=1/(y h(y))$ decrease weakly to zero. At $y_u=\sqrt{|u|/t}>1$ take $f=a_0 h(y_u)$ in (2), with $a_0=8/(25c_0)$. As $q\ge t$ implies $W_u(q)\le W_u(t)$, the first price summed and divided by $N$ is at most
$$
 a_0\int_1^\infty X(y)(-h'(y))\,dy
 \le a_0\left(F_1 U+G_1 c_0\sqrt\lambda\right).
$$
Use the first bound of (5) on $[2,16]$, and the second from $32$ onward with $\theta=1/9$ up to $64$ and $\theta=\sqrt{64/y}/9$ after that. Direct integration gives
$$
 \begin{aligned}
 F_1&=\frac{7}{16}+\frac9{32}+\frac{27}{32}=\frac{25}{16},\\
 G_1&=\ln 8-\frac7{16}+
 \frac29\left(2\ln 2-\frac1{32}+6-\frac{3}{160}\right)<3.28 .
 \end{aligned}
$$
For example the last interval uses $z=y/64$ and $-dh=(3/128)z^{-7/4}\,dz$. There are no point masses at the joins.

For the second price, $n/(N\sqrt t)=1/\sqrt\lambda$. By (7), integrating against $-g'$ or interchanging the finite sum and the integral gives
$$
 \frac1n\sum_{|u|>t} A_u g(y_u)
 \le \frac{g(1)}2+\frac1{\ln2}\int_1^\infty g(y)\frac{dy}{y}
 = J=\frac92+\frac7{2\ln2}<9.56 .
$$
Thus for either side,
$$
 \frac{E_L}{N}\le a_0(F_1 U+G_1 c_0\sqrt\lambda)
                      +\frac{J}{a_0\sqrt{6\lambda}} .
$$
In the definition of $U$ the coefficient $2 c_0 a_0 F_1$ is exactly one, so the $U$ terms cancel. We obtain
$$
 \frac{2Cn-G}{2N}\le c_0\left[(1+c_0 a_0 G_1)\sqrt\lambda
                   +\frac J{a_0\sqrt{6\lambda}}\right]
 =4\left(1+\frac{8G_1}{25}\right)+\frac{25J}{8\sqrt{12}}<17 .
$$
The estimates use only $0.693<\ln2<0.694$ and $\sqrt{12}>3.46$. Taking the minimum of $G$ over all inputs proves the theorem subject to (6).

### A finite-size consequence without biasing

The first bound of (5) alone gives a useful alternative. For $n\ge16$ change $\lambda$ to 4 throughout Section 3, put $Y=n^{1/4}/2$ and take $f=1/(2c_0 y_u)$ in (2). Then $1<y_u\le Y$ for every contributing vertex. The first price uses
$$
 \frac{X(Y)}Y+\int_1^Y\frac{X(y)}{y^2}\,dy
       \le U+c_0\sqrt\lambda\ln Y,
$$
and the second uses (7) just at $Y$. After the same cancellation we get
$$
 \frac{Cn-D_n}{n^{3/4}}\le
 B(Y):=\sqrt2(2+\ln Y)+\frac2{\sqrt6}\left(\frac12+\log_2 Y\right).
$$
In particular $D_n>n$ for every $n\ge300000$. Indeed the function $B(Y)/Y$ is decreasing for $Y\ge11.7$ by differentiation, $23.4^4<300000$, and
$$
 B(11.7)<1.415(2+2.46)+0.817(1/2+2.46/0.693)<0.412\cdot23.4.
$$
Here $\ln(11.7)<2.46$ by the exponential series. For $C>1.412$, sum the exact terms through $j=8$ and bound the remaining tail below by $1.36(1-1/2048)/\sqrt{512}$ using $f_*$ from Section 5.1. This finite-size argument only needs the fair sign bounds of I.

## 5. Proof of the interpolation (6)

Write $B_\theta=\mathbb E|d\cdot\xi+w|$, $W=\mathbb E|d\cdot\epsilon|$, $V=\sum d_i^2$ and $S=\sum_{i\in J}d_i^2$. Always $B_\theta\ge W_0$ by conditioning on $J$ and symmetry of the other signs. It suffices to show $B_\theta\ge P$ whenever possible. We can assume $V>0$, as otherwise $P\le0$.

### 5.1. Two estimates that allow any shift

First, $B_\theta\ge(1-\theta)W$. Represent **every** sign by a fair sign with replacement probability $\theta$, using replacement means scaled by $1/\theta$, including zero where needed. Condition on replacement positions and values. The untouched signs are symmetric, so discarding the shift and all replacement values only lowers the expectation. Jensen over the positions, with fair signs fixed, gives the bound.

Second, the integral proof in I and IV gives the following convenient weighted form. Ignore zero coefficients and take positive weights $w_i$ summing to one, all at most $1/2$. With $\lambda_i=\mathbb E\xi_i$,
$$
 B_\theta\ge\sum_i\sqrt{w_i}|d_i|(1-\lambda_i^2)
           f_*(1/w_i),\qquad
 f_*(p)=\frac2{\pi\sqrt p}\int_0^\infty
                         \frac{1-|\cos v|^p}{v^2}\,dv.                    \tag{8}
$$
Indeed use the absolute moment integral, bound the real part of the characteristic function by its modulus, then apply weighted AM–GM to the product. For $p=1/w_i\ge2$, convexity bounds $(\cos^2 v+\lambda_i^2\sin^2 v)^{p/2}$ by $(1-\lambda_i^2)|\cos v|^p+\lambda_i^2$. Changing variables in each integral proves (8). Section 2 of I gives $f_*(p)\ge 1/\sqrt2$ for $p\ge2$ and $f_*(p)\ge c(1-1/(4p))$.

Let $q_*=\max_i d_i^2/V$. If $q_*\le1/2$ take weights $d_i^2/V$. We obtain both
$$
 B_\theta\ge(1-\theta^2)\sqrt{V/2},\qquad
 B_\theta\ge c\sqrt V\left(1-\frac{\sum d_i^4}{4V^2}
                                   -\theta^2\frac S V\right).           \tag{9}
$$
For $1/2<q_*\le61/100$, put weight $1/2$ on a largest coefficient and divide the remaining $1/2$ proportionally to squares. Now (8) gives
$$
 B_\theta\ge(1-\theta^2)\sqrt V(\sqrt{q_*}+\sqrt{1-q_*})/2.
$$
For $q_*>61/100$ use $W\ge\sqrt{q_*V}$ by conditioning and the first estimate of this subsection. With $\theta\le1/9$ all three bounds give
$$
 B_\theta\ge c\sqrt{3V/4}.                                                \tag{10}
$$
Indeed both $(80/81)(\sqrt{61}+\sqrt{39})/20$ and $(8/9)\sqrt{61}/10$ exceed $0.692$, whereas $c\sqrt{3/4}<0.692$.

### 5.2. Reductions according to the split

A mixed pair is a merge of two mass-one groups from opposite children of the split. Let $k$ count mixed pairs, so they contribute $k$ unit coefficients. Put $R=V-k$.

**Distinct groups.** For $s\ge4$, concavity of $T$ bounds $P$ by $2T(s/2)-T(s)$, the dyadic interpolation of $\mu$ at $s/2$. In particular $P\le c\sqrt{s/2}$. If the two child sizes differ, the gcd inequality of I and integrality give $V\ge\sum|d_i|\ge s-\gcd(A,s-A)\ge 2s/3$. Apply (10).

For equal child sizes we have $V-s/2\ge R/2$ as in IV. In detail, start at the root of the pruned group tree, balanced between the two colors. Recurse while both children are balanced. At a first unbalanced split of a node with counts $(j,j)$ the determinant is a nonzero multiple of $j$. At $j=1$ we have a mixed pair. For $j\ge2$ the squared mass $V'$ at and below the split is at least $j^2\ge2j$, so $V'-j\ge V'/2$. These stops partition all labels, with only zero determinants above them. Thus for $s\ge4$ with equal children we get $P\le c\sqrt{V-R/2}$.

For $s=2$ we have one unit coefficient. At $s=3$ we have $P=1$ and either two unit coefficients or one coefficient of magnitude two, the latter covered by $B_\theta\ge(8/9)W$. We handle all distinct cases with only unit nonzero coefficients below.

**Repeated groups, one child concentrated.** We show $P\le(8/9)W$. When both children occupy just one group each, coincident groups give $P=0$. Otherwise for sizes $r,h$ we have $W=rh$, and
$$
 P/W\le (C-K/\sqrt2)(1/r+1/h)
 \le \tfrac32(1.42-1.36/\sqrt2)<8/9
$$
because $r+h\ge3$. Suppose then that one child has $r$ labels in group $j$ and the other has count vector $b$ on at least two groups. Write $M=\sum_{i\ne j}b_i\ge1$. The coefficients from the path of group $j$ have magnitudes $r$ times the sibling counts. Splitting each sibling count into independent units can only decrease the fair expectation by the convex chord inequality, so $W\ge r\mu(M)$. Moreover
$$
 P/r\le C-K(\|b+r e_j\|-\|b\|)/r
$$
with $e_j$ a coordinate unit. The norm difference quotient increases weakly in $r$ and in $b_j$ and decreases in the outside norm. For $M\ge5$ use $\mu(M)\ge15/8$. For $M=3,4$ use $\mu(M)\ge3/2$ and quotient at least $\sqrt{17}-4$. For $M=1$ use quotient at least $\sqrt2-1$. For $M=2$ concentrated off $j$ we have $W=2r$. With two distinct outside units, $r\ge2$ or $b_j\ge1$ by repetition, so the quotient is at least $\min\{(\sqrt6-\sqrt2)/2,\sqrt6-\sqrt3\}$. These give the claimed bound.

**Repeated groups, neither child concentrated.** Here I, Sections 3 and 5, gives
$$
 P\le\max\{K\sqrt V/2,\ c\sqrt{V-R/2}\}\quad(R>0),\qquad
 P\le cV/\sqrt{V+1}\quad(R=0).
$$
In the first estimate use $P\le K\tau$ and I (3). In the second, after contracting all mixed pairs every remaining merge has determinant zero. All remaining groups outside the pairs therefore have common counts in the two children, with at least one positive such count. If their squared sum on one side is $u\ge1$, the defect is $2\sqrt{k+u}-\sqrt{2k+4u}$, giving the stated bound.

Thus $R\ge V/2$ is covered by (10) in all remaining cases, since $K/2<c\sqrt{3/4}$. As in IV, $R=1$ implies $V\le2$. Indeed after contracting the mixed pairs there is just one merge with nonzero determinant, of magnitude one. Its two child count vectors and their sum are primitive. Neither child can contain a parallel merge, since a sum of two parallel nonzero integer vectors has gcd at least two. At most one child is a contracted pair. The sum is unbalanced, since a primitive balanced sum would be $(1,1)$ and the merge would itself be mixed. All other branches attached above it are parallel to this unbalanced vector and cannot contain a contracted pair. Thus $k\le1$.

### 5.3. Unit coefficients with no shift

In the distinct case with all nonzero coefficients of magnitude one, $w=0$. Absorb coefficient signs into the biases. By affinity in each mean it suffices to take means $\pm\theta$ on the affected units. Pair as many opposite biases as possible. As in IV, each such pair has the law of two fair signs whose sum is erased to zero with probability $\theta^2$, independently. The unpaired biased signs have a common bias. Their absolute sum stochastically dominates the fair one, since the likelihood ratio at absolute value $j$ is proportional to $\cosh(j\operatorname{arctanh}\theta)$, increasing in $j$. The other terms are symmetric, so averaging absolute value over them gives an even convex function of the remaining sum. Replacing these unpaired signs by fair ones therefore gives a lower bound.

For $l$ opposite pairs and $i$ erasures the loss from $W$ is $\mu(V)-\mu(V-2i)$. This is convex in the integer $i$, since walk returns at successive even times have decreasing probabilities. For $l>0$ use the chord from zero to $l$. The expected loss is at most $\theta^2(\mu(V)-\mu(V-2l))\le\theta^2(W-W_0)$. For $l=0$ the loss is zero. This implies (6) since $P\le W$ and $W_0\le W$.

### 5.4. Interpolating the other rows

There remain $R=0$ with repeated groups, and $2\le R<V/2$. For $R=0,V=1$ we have $P\le c/\sqrt2$ and $W=1$, so assume $V\ge2$. Define
$$
 P_*=\begin{cases}
 cV/\sqrt{V+1}& R=0,\\
 c\sqrt{V-R/2}& R\ge2.
 \end{cases}
$$
Then $P\le P_*$ in both cases, including the possible first entry $K\sqrt V/2$ above. We can use (9) since each square is at most $\max(1,R)\le V/2$. The unbiased part of its second bound exceeds or equals $P_*+cL/\sqrt V$ with
$$
 L=\begin{cases}1/12 & R=0,\\ R/16 & R\ge2.\end{cases}
$$
Indeed at $R=0$ use $1-\sqrt{V/(V+1)}\ge1/(2(V+1))$ and subtract $1/(4V)$. For $R\ge2$ we have $\sum d_i^4\le V-R+R^2$, so by $\sqrt{1-R/(2V)}\le1-R/(4V)$ the margin in units of $c/\sqrt V$ is at least $(R-1)(1-R/V)/4\ge R/16$.

Set $H_*=(P_*-W_0)\sqrt V/c$. It suffices to prove
$$
 \theta^2(S-2H_*)\le L.                                                   \tag{11}
$$
In fact (9) will then give $B_\theta\ge(1-2\theta^2)P_*+2\theta^2 W_0$. For $R'= \max(1,R)$,
$$
 P_*\ge c\sqrt V\left(1-\frac{R'}{2V}\right).
$$

Let $m_0$ be the number of mixed pairs outside $J$. If $m_0\ge V/5$, write the fair sum defining $W_0$ as the walk $S_{m_0}$ plus an independent integer $Z$ with $\mathbb E Z^2\le R$. For fixed integer $z$ the increase in mean absolute value from adding $z$ is $\mathbb E(|z|-|S_{m_0}|)_+$ by symmetry. Every atom of the walk has probability at most $c/\sqrt{m_0}$ by the central binomial estimate (the odd peak equals the next even peak). On one parity lattice the sum of $(|z|-|x|)_+$ is at most $(z^2+1)/2$. Consequently
$$
 W_0\le\mu(m_0)+\frac{c(R+1)}{2\sqrt{m_0}}
 \le c\sqrt V+\frac{c}{2\sqrt V}\big[1-S+\sqrt5(R+1)\big].
$$
Here $\mu(m_0)\le c\sqrt{m_0+1}$, $m_0\le V-S$, and the last line uses the tangent to the square root at $V$. Therefore
$$
 S-2H_*\le R'+1+\sqrt5(R+1).
$$
For $R=0$ this is less than $81/12$. For $R\ge2$ it is at most $\tfrac32(1+\sqrt5)R<81R/16$.

If $m_0<V/5$, set $x=S/V$ and $r=R/V$. We have $x\ge4/5-r$ and $W_0\le\sqrt{V-S}$. Hence
$$
 S-2H_*\le R'+V\left[x-2+\frac{2\sqrt{1-x}}c\right]\le R'+2R .
$$
The bracket decreases on $[0,1]$. At $x=4/5-r$ it is at most $2r$ by the tangent in $r$ at zero, whose intercept is negative and slope less than two. This proves (11) also in the last case. The interpolation and the theorem follow.

## Optional checks

[The companion script](dotneet-1/check.py) uses Python 3.12 and the standard library. Run `python3 -I check.py 10`. It checks the constants with rational arithmetic and tests (2) and (6) for splits of size at most ten. It combines all binary group trees by child totals, the three sums of squares and the multiset of absolute determinants. For (6) it tests the extreme means at $\theta=1/9$, with every choice of affected coordinates, optimizing the shift by a weighted median when permitted. Identical coefficients can be permuted. At fixed determinants it is enough to test the largest upper bound on $P$ separately in each shift regime. The proof for arbitrary sizes and biases is analytic.

## Attribution and scope

This is a mathematical note for independent review. It adapts the cut method, notation and local estimates of I, III and IV linked above. The new ingredients here are (2)–(3), the direct interpolation (6) with numerical constants, and the weighted use of (7). The signed formulation comes from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309), the gcd estimate from t-choudhury ([#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323)) and the integral method from [Haagerup](https://doi.org/10.4064/sm-70-3-231-283). See also woud420's [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) on the prefix construction and III for the other direction on powers of two.

By dotneet with Codex, model gpt-6. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

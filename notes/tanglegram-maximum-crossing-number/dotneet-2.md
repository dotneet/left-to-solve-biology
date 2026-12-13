# A quadratic cut bound for tanglegrams

This note concerns the [largest crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number). Use the notation
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\frac12\sum_{j=0}^\infty 2^{-j}\mu(2^j)\approx 1.41234
$$
where $\gamma$ is the maximum of the minimum crossing counts and $\mu(k)$ is the mean absolute sum of $k$ independent fair signs.

**Theorem.** For every positive integer $n$,
$$
 \boxed{ Cn-D_n < 3.8\,n^{3/4}. }
$$
There is a separate finite-size estimate giving $D_n>n$ for $n\ge3400$. It needs only fair signs. Neither inequality determines $\gamma(n)$ exactly.

The cut potential of [sturdy4days I, #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md) underlies the proof. The second-order scale comes from [III, #5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md) and the use of biased signs from [IV, #5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md). Below [A, #6680](https://github.com/dotneet/left-to-solve-biology/blob/d0712b90224963b217c859787e0db96c3083ef6e/notes/tanglegram-maximum-crossing-number/dotneet-1.md) denotes my earlier note giving 17.

The new point is to telescope **squared** Euclidean norms divided by mass. The entire loss at a cut is then bounded by a single integral of the expected top costs. The numerical constant depends on controlling a local quadratic form for which the sharp factor is two.

## 1. One split, with a sharp constant

A left split of size $s$ colors its labels in two colors of proportions $\alpha,\beta=1-\alpha$, both positive. Group them according to a frontier of the right tree. For group $i$ let $m_i$ count all labels at this split in that group, $a_i$ those of the first color, $b_i=m_i-a_i$. Ignore empty groups. Put $z_i=a_i-\alpha m_i$. The same letters denote sums over subtrees in the resulting group tree. At an internal vertex with child totals $x,y$ put $d=y z_l-x z_r$, where $l,r$ refer to the two children. This is the determinant of the color counts. Put $V=\sum d^2$ and $W=\mathbb E|\sum d\epsilon_d|$ with a separate independent fair sign for each vertex.

**Lemma.**
$$
 \frac{\|a\|^2}{\alpha s}+\frac{\|b\|^2}{\beta s}
       -\frac{\|m\|^2}{s}
 =\frac{\|z\|^2}{\alpha\beta s}
 \le\sqrt{\frac{2V}s}\le \frac{2W}{\sqrt s}.                         \tag{1}
$$
All norms are Euclidean. The identity follows by expanding and the last bound is [Szarek's sharp first-moment Khintchine inequality](https://doi.org/10.4064/sm-58-2-197-208). Equality holds throughout for $s=4$, with four singleton groups in two sibling pairs each containing both colors. Indeed $V=2$, $W=1$ and all expressions in (1) equal one.

By exchanging colors assume $\alpha\le1/2$. If $\alpha\le2/11$, the estimate immediately after (3) of A gives, for every $\eta>0$,
$$
 \|z\|^2\le \eta V+\alpha^2 s/(3\eta).
$$
Minimizing gives the claim since $2/(\sqrt3\,\beta)\le22/(9\sqrt3)<\sqrt2$. If $V=0$ take a limit. This uses the estimate on the centered vector itself, before passing to the triangle defect in A.

For $2/11\le\alpha\le1/2$ use the potential
$$
 g(r)=1-r+r^2,\qquad P(m,a)=m g(a/m)(a-\alpha m)^2 .
$$
We will prove at every merge
$$
 P(x,a_l)+P(y,a_r)-P(x+y,a_l+a_r)\le 2\alpha\beta d^2.              \tag{2}
$$
Summing cancels the internal terms and the root value is zero. For $r\in[0,1]$ we have
$$
 \frac{(r-\alpha)^2}{g(r)}\le (1-r)\alpha^2+r\beta^2.
$$
Indeed the numerator equals the right side less $r(1-r)$, and the right side is at most one. Cauchy–Schwarz now gives
$$
 \left(\sum_i z_i^2\right)^2
 \le \sum_i P(m_i,a_i)\sum_i\frac{z_i^2}{m_i g(a_i/m_i)}
 \le 2\alpha\beta V\cdot \alpha\beta s.
$$

### Proof of the merge bound

Take $x\le y$, set $r=a_l/x$, $v=a_r/y$. When $r=v$ the potential is a nonnegative constant times the cube of mass throughout the merge, so (2) holds. Otherwise $d=xy(r-v)$. Write
$$
 w=x/y,\qquad h=(r-\alpha)/(r-v).
$$
By expansion the left side of (2) times $x/d^2$ is
$$
 \begin{split}
 B(w)={}&-g(r)(1-h)^2-wg(v)h^2
    +2(wg(r)+g(v))h(1-h)\\
 &+(r-v)^2\frac{(wh-(1-h))^2}{1+w}.
 \end{split}
$$
This is convex in $w$, since the last fraction is a square divided by a positive affine function.

Always $g(r),g(v)\in[\delta,1]$ where $\delta=(r-v)^2$, since $g(r)\ge\max(r^2,(1-r)^2)$. Thus $B(0)\le2g(v)h(1-h)\le1/2$. At $w=1$ the coefficients of $g(r),g(v)$ are $A=-1+4h-3h^2$ and $E=2h-3h^2$. Therefore
$$
 B(1)\le\delta(4h(1-h)-1/2)+(1-\delta)(A_++E_+)\le1/2.
$$
Each positive part is at most $1/3$, and when both are positive their sum is at most $1/2$. This proves (2) for $x\ge2$ since $1/(2x)\le1/4\le2\alpha\beta$.

It remains to handle a singleton $x=1$. We can complement both colors to put $r=0$, now allowing $2/11\le\alpha\le9/11$. Since $a_r$ is a positive integer, $0<w\le v$. Use convexity only on $[0,v]$. At the first endpoint, $h=\alpha/v$ and
$$
 2\alpha\beta-B(0)=(1-v)(1+v-4h+(3+v)h^2).
$$
For $v\ge1/4$ use $(1+v)(3+v)\ge4$. Otherwise $h\ge1/(6v)>2/3$ and the parentheses increase with $h$ there. Substituting $1/(6v)$ gives
$$
 1+v-\frac{23}{36v}+\frac1{12v^2}
 \ge \frac32-\left(\frac{23}{36}+\frac1{16}\right)\frac1v+\frac1{12v^2}>0,
$$
by $v\ge1/2-1/(16v)$ and the negative discriminant.

For the other endpoint put $Y=1/v\ge1$, a real number. Directly
$$
 2\alpha\beta-B(v)
 =1-\frac1{Y(Y+1)}-(4Y-2)\alpha+(3Y^2+Y-2)\alpha^2 .
$$
For $1\le Y\le3$, the minimum over all real $\alpha$ is nonnegative since after clearing its positive denominator the numerator is
$(Y-1)(Y^2(3-Y)+2(Y-1))$. For $Y\ge3$ the minimizing argument is at most $5/28<2/11$, so substitute $2/11$ to obtain the lower bound
$$
 \frac{12(Y-7/2)^2+10}{121}-\frac1{Y(Y+1)}.
$$
Up to $13/4$ use $(Y-7/2)^2\ge1/16$ and $Y(Y+1)\ge12$. Above $13/4$ the constant $10/121$ already suffices. This proves (2) and (1).

## 2. Integrating the quadratic bound

Use the signed matrix $H$ of the tanglegram. Its entries are the determinants at two splits using the counts of matches in their four intersections. Each pair of matched labels is counted at its two lowest common ancestors. Independent swaps are precisely independent signs on the rows and columns. Thus $G=\max_{x,y}x^{\mathsf T}Hy$ over sign words equals $\binom n2$ less twice the minimum crossing count. Minimizing $G$ over all tanglegrams gives $2D_n$.

A cut at $p\ge1$ stops at the maximal clades of size at most $p$. Vertices of size greater than $p$ are top, the others small. For the table of intersections at left and right cuts $(p,q)$, let $S_L(p,q)$ sum the Euclidean row norms and $Q_L(p,q)$ sum their squares divided individually by row mass. Use $S_R,Q_R$ for columns. Write $W_u(q)$ for the quantity $W$ of a left split $u$ grouped by the right cut at $q$. Only the top columns are used. For fixed $u$ this decreases weakly as $q$ increases, by conditioning. Use transposed notation for the other tree.

Let $N=n^{3/4}$, $c=\sqrt2$, $t=\lambda\sqrt n\ge1$. Define
$$
 X_L(y)=\frac1{cN\sqrt\lambda}\sum_{t<|u|\le ty^2}W_u(t),\qquad
 b_L=\int_1^\infty X_L(y)\frac{dy}{y^2},\qquad
 e_L=\sqrt{1+2c b_L/\lambda}
$$
and similarly on the right. Write $H_R(q)=n^{-1}\sum m_i^2$ for the right cut sizes $m_i$, so $H_R(q)\le q$. Starting with just one row, successively splitting rows until the left cut and using (1) for each increase gives for any $q\ge t$
$$
 \begin{aligned}
 Q_L(t,q)&\le H_R(q)+2\sum_{|u|>t}W_u(t)/\sqrt{|u|}
           = H_R(q)+2c\sqrt n\, b_L,\\
 \frac{S_L(t,ty^2)}{N\sqrt\lambda}
 &\le\sqrt{\frac{H_R(ty^2)}t+e_L^2-1}
 \le \sqrt{y^2+e_L^2-1}.                                            \tag{3}
 \end{aligned}
$$
The equality interchanges a finite sum with the integral. A row of size $s>t$ contributes its normalized $W_u(t)$ to $b_L$ with weight $\int_{\sqrt{s/t}}^\infty dy/y^2=\sqrt{t/s}$. The second line uses $S_L^2\le nQ_L$.

Set
$$
 L=\frac{2Cn-G}{cN\sqrt\lambda},\quad U=e_L+e_R-L,\quad
 d(y,e)=\sqrt{y^2+e^2-1}-e .
$$
The fair and biased arguments of A, Section 3, give for $y\ge1$
$$
 X_L(y)\le U+d(y,e_R),\qquad
 X_L(y)\le U/\theta+2\theta d(y,e_R)\quad(0<\theta\le1/9).              \tag{4}
$$
Both hold also with the sharper $d_R(y)=\sqrt{H_L(ty^2)/t+e_R^2-1}-e_R$.

For the first use the two mixed rectangles at $(ty^2,t)$. They have disjoint sign sets. Maximize each and negate the two sign sets of one together if necessary to leave the remaining terms nonnegative. The left rows through size $t$ and the small right columns have expected contributions at least $Cn-c S_L(t,t)$ and $Cn-c S_R(ty^2,t)$ by the cut potential of I. The remaining left rows through $ty^2$ give $cN\sqrt\lambda\, X_L(y)$. Substitution gives the claim.

For the second inequality choose independent fair top right signs at cuts $(t,t)$ and optimize all small left signs against them. Conditionally choose independent left top signs with means of magnitude $\theta$ on the rows counted in $X_L(y)$, pointing in the direction of the sum on the right top. Use zero means elsewhere. The expected top score is $\theta c N\sqrt\lambda X_L(y)$. Optimize the small right signs last. Apply A (6) at each such split. The fixed shifts vanish on splits with distinct groups as required. The fair term omitting biased coordinates uses exactly the left cut $ty^2$. Telescoping bounds the total of the small right columns from below by
$$
 Cn-c\big[(1-2\theta^2)S_R(t,t)+2\theta^2 S_R(ty^2,t)\big].
$$
The small left rows contribute at least $Cn-c S_L(t,t)$. Substituting (3) gives the second claim.

## 3. A bound on the mass at a moving cut

For either tree put $H(q)=\sum m_i^2/n$ for the sizes at the cut, using this notation only with a real argument. We need a more precise version of $H(q)\le q$. Write
$$
 v=17/20,\qquad \rho=v^2=0.7225,\qquad A=1-\rho+\rho\ln\rho < 0.043.
$$
For all $1\le T\le Q$,
$$
 \int_T^Q\left(\frac{H(q)}q-\rho\right)\frac{dq}{q}\le 2A .             \tag{5}
$$
If $Q=n$ we can replace $2A$ by $A$.

To see this, use the binary entropy $h(p)=-p\ln p-(1-p)\ln(1-p)$. Then
$\rho h(p)\ge 2p(1-p)$. In fact $h((1+u)/2)$ is $\ln2$ minus the sum of $u^{2j}/(2j(2j-1))$ for $j\ge1$ and the coefficients sum to $\ln2$. Also $2\rho\ln2>1$.

Work in a subtree of mass $s$ and put $z=s/T$. Add $m_i^2/T$ for each tip of its cut at $T$ and $2ab/(a+b)$ for each split $(a,b)$ above those tips. The result divided by $s$ is at most
$$
 f(z)=\begin{cases}
 z& z\le1,\\
 2-1/z & 1\le z\le 1/\rho,\\
 1+A+\rho\ln z & z\ge 1/\rho.
 \end{cases}
$$
The last expression dominates $2-1/z$ since it is its tangent as a function of $\ln z$. Here is an induction.

* Below or at the cut this is equality. Above the cut let $p=a/s\le1/2$ for the smaller child. The recurrence for the normalized sum adds $2p(1-p)$ to the two child bounds averaged with weights $p,1-p$.
* If both children are at most $T$ then $z\le2$. The bound $2-1/z$ follows from $2ab/s\ge s-T$, since $ab\ge T(s-T)$. If exactly one child is at most $T$ and $z\le1/\rho$, the larger child has bound $2-T/b$ and we need $a^2/T+2ab/s\le 2a$, true for $s\le2T$.
* With both children above $T$ use the last expression for both, and apply the entropy bound. Here $z>2$.
* Finally suppose only the smaller child is at most $T$ and $z\ge1/\rho$. Using the last expression on the larger child, the required inequality becomes
$$
 2(1-p)+p z-\rho\ln z+\rho(1-p)\ln(1-p)/p\le1+A .
$$
The left side is convex in $z$ on $[\max(1/\rho,1/(1-p)),1/p]$. At $1/p$ it is $3-2p-\rho h(p)/p\le1$. At $1/\rho$ with $p\le1-\rho$ it suffices that
$$
 p(2-1/\rho)\ge\rho[1+(1-p)\ln(1-p)/p].
$$
The bracket is $\sum_{j\ge1}p^j/(j(j+1))\le p/(2(1-p))$, so the right side is at most $p/2$ and $2-1/\rho>1/2$. At $1/(1-p)$ with $p\in[1-\rho,1/2]$ the original left side is $2(1-p)+p/(1-p)+\rho\ln(1-p)/p$. This is convex in $p$ since $-\ln(1-p)/p=\int_0^1(1-pu)^{-1}du$ has second derivative at most $2/(3(1-p)^3)$. Both endpoints have already been checked.

Now take the subtrees of the cut at $Q$. At a split of mass $a+b$ the increase of $nH$ as the threshold passes the split is $2ab$. Hence integration by parts bounds $\int_T^Q H(q)dq/q^2$ by the mass-weighted average over these subtrees of $f(s/T)-s/Q$. If $s\le T$ this is bounded by $1-T/Q\le \rho\ln(Q/T)+A$, by maximizing $1-u+\rho\ln u$ at $u=\rho$. If $s>T$ it is at most
$$
 1+A+\rho\ln(Q/T)+\rho\ln(s/Q)-s/Q\le 2A+\rho\ln(Q/T).
$$
At $Q=n$ the only subtree has $s=Q$ and the sharper bound holds. This proves (5).

For $R(y)=H(ty^2)/(ty^2)$, change variables in (5). Over any subinterval of $[1,\infty)$ we have
$$
 \int (R(y)-\rho)\frac{dy}y\le A,
$$
and the right side can be replaced by $A/2$ for intervals ending at $\sqrt{n/t}$. The same statements hold after multiplying the integrand by a nonnegative weight of maximum one whose positive superlevel sets are such intervals. Integrate their indicators over levels.

## 4. The uniform estimate

Take $\lambda=2$. Integrate (4) against $dy/y^2$ using the sharper right sides from (3). Use fair signs up to 13, then $\theta=1/9$ through 44 and $\theta=\sqrt{44/y}/9$ thereafter. Define
$$
 h_0(y)=\begin{cases}
 1&1\le y\le13,\\
 2/9&13< y\le44,\\
 (2/9)\sqrt{44/y}&y>44 .
 \end{cases}
$$
Write $F=1+8/13+9/44$ and
$$
 I(e)=\int_1^\infty h_0(y)\left(\sqrt{\rho y^2+e^2-1}-e\right)\frac{dy}{y^2}.
$$
The result is
$$
 b_L\le F U+I(e_R)+\frac{11A}{18v}.
$$
Indeed by concavity the error from replacing $R(y)$ in $\sqrt{R(y)y^2+e^2-1}$ by $\rho$ is bounded above after integration by
$$
 \int_1^\infty (R(y)-\rho)\frac{h_0(y)}{2\sqrt{\rho+(e^2-1)/y^2}}\frac{dy}y .
$$
The weight is increasing weakly up to 13 with supremum at most $1/(2v)$. On $(13,\infty)$ it has interval superlevel sets and supremum at most $1/(9v)$, as follows either by differentiation or by squaring. Apply (5) to the two parts. Since $b_i=(e_i^2-1)/\sqrt2$, adding the transpose gives
$$
 L\le\frac1{2F}\sum_{i=L,R}
 \left(2F e_i+I(e_i)+\frac{11A}{18v}-\frac{e_i^2-1}{\sqrt2}\right).        \tag{6}
$$

Here are the scalar estimates. In this and the next section put
$$
 r=5/2,\quad z=r^2-1,\quad s(y)=\sqrt{\rho+z/y^2},\quad
 P(y)=v\ln(y(v+s(y)))-s(y).
$$
In particular $P'(y)=s(y)/y$ and $s'(y)=-z/(y^3s(y))$. Up to 44 take the tangent in $e^2$ at $r^2$ for the square root in $I$. On the infinite tail use the tangent at 1. This gives
$$
 I(e)\le J-M(e-r)+B(e^2-r^2)
$$
with
$$
 \begin{aligned}
 M&=1-7/(9\cdot13)-2/(27\cdot44),\\
 J&=P(13)-P(1)+\tfrac29[P(44)-P(13)]
        +\tfrac29[2v+z/(5v\cdot44^2)]-rM ,\\
 B&=\frac{s(1)-s(13)+(2/9)(s(13)-s(44))}{2z}
                 +\frac2{45v\cdot44^2}.
 \end{aligned}
$$
Here $1.466<J<1.467$ and $0.1504<B<0.1505$. Each summand in parentheses in (6), less $3.8 F$, is bounded above by a quadratic in $e_i-r$. Its constant is below $-0.029$, the linear coefficient has magnitude below $0.083$, and the quadratic coefficient is below $-0.556$. Completing the square gives $L<3.8$ as claimed, since $c\sqrt\lambda=2$.

## 5. A finite bound with fair signs alone

Now take $\lambda=1$, $Y=n^{1/4}$ and $n\ge3400$, so $Y\ge Y_0=61/8$. Use only the first inequality of (4). The cumulative cost $X_L$ is constant after $Y$. Integrating up to $Y$ and adding $X_L(Y)/Y$ gives
$$
 b_L\le U+I_Y(e_R)+A/(4v),
$$
where
$$
 I_Y(e)=\int_1^Y\sqrt{\rho+(e^2-1)/y^2}\,\frac{dy}y
       +\sqrt{1+(e^2-1)/Y^2}-e.
$$
Indeed in the endpoint term use $H(n)=n$. In the integral the tangent error weight is $1/(2\sqrt{\rho+(e^2-1)/y^2})$, an increasing function bounded by $1/(2v)$. Its superlevel intervals end at $Y$. This gives the stated sharper error by (5).

The derivative of $I_Y(e)$ in $\ln Y$ is at most one. Writing $u=(e^2-1)/Y^2$, this follows from $\sqrt{\rho+u}-u/\sqrt{1+u}\le1$. At $Y_0$, put $w=\sqrt{1+z/Y_0^2}$. The tangent in $e^2$ at $r^2$ gives
$$
 \begin{aligned}
 I_{Y_0}(e)&\le J_0-(e-r)+B_0(e^2-r^2),\\
 J_0&=P(Y_0)-P(1)+w-r,\qquad
 B_0=\frac{s(1)-s(Y_0)}{2z}+\frac1{2Y_0^2 w}.
 \end{aligned}
$$
Here $1.276<J_0<1.277$ and $0.1551<B_0<0.1552$. In this case $b_i=(e_i^2-1)/(2\sqrt2)$. Adding both bounds as before, then completing the square, gives
$$
 \frac{2Cn-G}{2N}
 \le \frac1{\sqrt2}\left(\ln(Y/Y_0)+
  \max_{e\ge1}\left[2e+I_{Y_0}(e)+\frac{A}{4v}
                           -\frac{e^2-1}{2\sqrt2}\right]\right)
 < 3.136+\frac1{\sqrt2}\ln(Y/Y_0).
$$
This is below $0.412 Y$ at $Y_0$ and has smaller derivative afterwards. Since $C>1.412$ by A, this proves $D_n>n$. In particular this step uses no biased-sign lemma.

## Reproduction and credits

[quadratic.py](dotneet-2/quadratic.py) checks the scalar inequalities with rational endpoints in Python 3.12. For square roots it uses integer square roots after scaling. For logarithms it reduces to $1\le x\le2$ and sums $2\operatorname{arctanh}((x-1)/(x+1))$ through degree 55, enclosing the remaining terms by a geometric series. In particular the two upper estimates before rounding are less than $3.784562$ and $3.134499$, respectively.

Running `python3 -I quadratic.py 96` adds two optional controls. First, it verifies (2) at every integer merge through total size 96, including both endpoints and the possible interior minimum of the quadratic in $\alpha$ on $[2/11,9/11]$ (1,976,072 cases with the smaller mass first). Second, it maximizes the sum in Section 3 by dynamic programming over all binary shapes for all 4,560 pairs of integers $1\le T<s\le96$. These controls are separate from the proofs for arbitrary sizes.

This is a supplementary mathematical note for independent review. It uses the signed formulation of [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309), the prefix constant of [woud420, #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), and the estimates of sturdy4days I, [II, #5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md), III and IV via A as specified above. The additions here are the sharp local estimate (1), quadratic telescoping, the moving-cut integral (5), and their combination in the two scalar estimates. The constant in the theorem is an upper bound. Its optimal value remains open.

By dotneet with Codex, model gpt-6. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

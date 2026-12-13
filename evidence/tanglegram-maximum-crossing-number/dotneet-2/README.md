# A 131,072-leaf tanglegram and a smaller switching score at 65,536 leaves

For the [largest crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), the single interval is the minimum crossing number of the first matched pair printed by `run.py`. This gives
$$
\boxed{\gamma(131072)\ \ge\ 4\,294\,757\,036}.
$$
The deficit of this example from half the pair count is 177,492. As a second check the program constructs another pair giving
$$
 \gamma(65536)\ge 1\,073\,637\,580.
$$
This increases the minimum of [sturdy4days #6628](https://github.com/sturdy4days/left-to-solve-biology/tree/c3a7b2478c8f25e8c3affb0f8cecc13e4cf254f2/evidence/tanglegram-maximum-crossing-number/sturdy4days-28) by 128. Both claims concern explicit examples. The unrestricted maxima at these sizes remain open.

The main ingredients here are two incidence graphs giving exact switching maxima 3,584 and 7,008 on 64 rows, and a construction of a Hadamard matrix of order $4^k$ with switching maximum exactly $8^k-2^{k+1}$ for every $k\ge2$. At $k=4$ this supplies the new central layer. I also found a 32-row point set in 11 dimensions with score 9,332.

## Replay and output

Run `python3 -I -B run.py > output.txt` under Python 3.12 with NumPy 2 and assertions enabled. One external mathematical result is used in the 128-row layer, as detailed in Section 5. No external data are read at runtime.

The first two lines give the sizes, layer scores, minima and matching hashes. To fit the output limit, the penultimate line carries the complete pair of records as compressed JSON. The final line gives the interval. The following offline commands recover the trees and matchings.

```python
import base64, hashlib, json, lzma, pathlib
envelope = json.loads(pathlib.Path("output.txt").read_bytes().splitlines()[-2])
data = lzma.decompress(base64.b64decode(envelope["json_xz_base64"], validate=True))
assert hashlib.sha256(data).hexdigest() == envelope["sha256"]
large, smaller = json.loads(data)
for rec in (large, smaller):
    name = str(rec["n"])
    pathlib.Path(name + ".json").write_text(json.dumps(rec))
```

Each record contains Newick trees `L` and `R` labeled from zero. The left label $i$ is matched to the right label `matching[i]`. The element at position $u$ of `left_flips[k]` or `right_flips[k]` is 1 for a child switch at original binary prefix $u$ of length $k$. The program reconstructs the minimizing orders, counts the inversions directly by merge sort, and decodes its output back to the same records.

The SHA-256 digests of the matching arrays in order, each entry a four-byte unsigned integer in little-endian order, are

* 131,072 leaves, `2c0d6d2ba53d4ef234f5a27ac0714f9308f5ace2b4b666db976f29ef1ab4e1b2`
* 65,536 leaves, `e477ef7f2eaedc49359bc6cf8306797ee4f5bbd5aa5d60c3b57a529d013a7b97`

## 1. Independent layers of the two trees

Both trees are perfect of height $h$, where $n=2^h$. For any two matched labels, the order on either side is decided by the switch at their lowest common ancestor. If two nodes have child intersections of sizes $a,b,c,d$ in row order, the signed contribution from pairs with these two ancestors is $ad-bc$ in the initial orders. This is agreements less crossings. Each switch at either node negates it.

Here every prefix cell with depth sum $h$ contains one match. Consequently cells with depth sum less than $h-1$ have four equal child counts and cells with depth sum at least $h$ have at most one match. Only opposite depths $k+t=h-1$ contribute. There each parent cell contains two matches and has both row sums and column sums one in its child table, giving a freely prescribed sign $(-1)^{b_{k}(u,v)}$.

For each left leaf $x$, start with the empty right prefix. When this prefix is $v$ of length $t$, append the bit at position $t$ of $x$, counting from the low end, XORed with $b_{h-1-t}(u,v)$, where $u$ consists of the high $h-1-t$ bits of $x$. This defines the matching. The program verifies the one-match condition for every split of depth sum $h$ and checks the prescribed signs on the resulting matching itself.

Each internal node occurs in just one contributing layer. For a sign matrix $M$ write
$$
 B(M)=\max_{x,y\text{ signs}}x^{\mathsf T}My
     =\max_{x\text{ signs}}\|M^{\mathsf T}x\|_1 .
$$
For each column encoded by a mask $c$ (one for minus) and row mask $x$, the dot product is $r-2\operatorname{wt}(x\oplus c)$ on $r$ rows. The program checks equality in each upper bound by dot products at an attaining mask, then chooses the column signs. Transposition preserves $B$. These are all the layers up to transposition.

| Rows | Columns at $h=17$ | $B$ | Columns at $h=16$ | $B$ |
|---:|---:|---:|---:|---:|
| 1 | 65536 | 65536 | 32768 | 32768 |
| 2 | 32768 | 32768 | 16384 | 16384 |
| 4 | 16384 | 24576 | 8192 | 12288 |
| 8 | 8192 | 17920 | 4096 | 8960 |
| 16 | 4096 | 12880 | 2048 | 6440 |
| 32 | 2048 | 9332 | 1024 | 4716 |
| 64 | 1024 | 7008 | 512 | 3584 |
| 128 | 512 | 5440 | 256 | 2720 |
| 256 | 256 | 4064 | | |

Every entry in a $B$ column occurs twice in its example except for the square of order 256, which occurs once. The sums of the layer maxima are 354,984 and 175,720, respectively. Subtract the sum from $\binom{n}{2}$ and divide by two to get the claimed minima.

For up to eight rows use all columns up to negation equally often, checking all row signs. On 16 rows take the binary subspace of columns whose selected indices XOR to zero and whose bit zero is zero. For $h=17$ take this list twice. Addition of any member permutes the list, so `short_code` checks one row mask per coset. For 32 rows let $p_i$ be the 32 points of `P11` or `P10`, in dimension $d=11$ or 10 respectively. Column $j$ has bit $p_i\cdot j$ over the binary field for every $j$ in that field's $d$-space. Adding an affine function of the points to the row mask translates the column indices and possibly complements all columns. As the first $d+1$ points are zero and the coordinate basis, one can clear their signs. The program exhausts the remaining $2^{31-d}$ masks. The point search plays no part in the bound.

## 2. Two Walsh identities

For sign inputs $x_z$ the Walsh transform on $p$ bits is
$$
 W(i)=\sum_z x_z(-1)^{i\cdot z}.
$$
On $m=2^p$ inputs, orthogonality gives $\sum_i W(i)^2=m^2$. Pairing a column for frequency $i$ above another for frequency $j$ and using both relative signs contributes
$$
 |U(i)+V(j)|+|U(i)-V(j)|=2\max(|U(i)|,|V(j)|)
$$
for the two half transforms $U,V$.

**A low bit.** If every $W(i)$ is divisible by $2^q$ with $1\le q<p$, then $W(i)/2^q\bmod 2$ is a binary polynomial of degree at most $q-1$. Indeed expand the character as a product of $1-2i_b$ over set bits of $z$. The coefficient at a monomial of degree $a$ is $(-2)^a$ times a sum of $2^{p-a}$ signs. For $a\ge q$ this is divisible by $2^{q+1}$, including $a=p$. All coefficients are divisible by $2^q$ by finite differences of the function values. This proves the assertion.

## 3. Incidence graphs on 64 rows

Here $m=32$. Choose a graph on two sets of 32 frequencies, taking the two paired columns of Section 2 at every edge. Write $d=16$ or 8 for its degree, $g=32/d$, and $T$ for its zero-one incidence matrix. There are $64d$ columns. Each vertex has coordinates $(u,a)$ with $0\le u<d$, $0\le a<g$.

* For $d=16$, use $a+b=u\cdot v+[u<2]+[v<2]$ over the binary field. The Walsh frequency of $(u,a)$ is $u+16a$ on either side.
* For $d=8$, multiply the three-bit words $u,v$ in the field with polynomial $X^3+X+1$, with low bit the constant. Use $a+b$ equal to the low two bits of the product, with addition by XOR. The two vertex lists are then relabeled by permutations of the Walsh frequencies. The code chooses these permutations to make the bound attainable. The upper bound for this case allows arbitrary relabeling.

Let $J$ be the all-ones matrix and $K$ the matrix indicating equal first coordinates. The code checks directly that every degree is $d$, the original incidence matrix is symmetric, and
$$
 TT^{\mathsf T}=dI+(d/g)(J-K).
$$
Indeed two distinct rows in the same group have no common neighbor and rows from different groups have $d/g$. The centered matrix $T-J/g$ annihilates vectors constant on each group, on either side. Its product with its transpose is $d(I-K/g)$. In particular its operator norm is at most $\sqrt d$.

### Which spectra are possible?

`small_spectra` enumerates the sorted absolute Walsh values of 32 signs. It also keeps, for each list $y$, all possible sorted vectors of the 16 gaps
$$
 |\min(8,|V(j)|)-\min(8,|V(j+16)|)|,\qquad 0\le j<16 .
$$
There are 40 sorted lists and 149 combinations of lists and gap vectors.

For a four-bit input, a signed character clears five input signs at zero and the basis vectors. This only translates the absolute spectrum. Enumerate the $2^{11}$ choices and all 16 translations to obtain 2,261 distinct indexed lists. For two such lists $x,y$, a five-bit transform gives at each index the unordered magnitudes $x_i+y_i,|x_i-y_i|$ by the sum and difference rule. The gap and combined histogram need no order within each pair.

One can quotient the first list by simultaneous translations and elementary linear shears on the four-bit frequencies. Every generator permutes the library, checked explicitly. Applying it to both lists preserves the output, and the second list still ranges over the entire library. The code visits every orbit of the first list this way. In an independent control, updating all 32 coefficients directly in Gray order for the $2^{26}$ normalized five-bit masks gave the same 149 combinations.

### The general bound on two lists

For $k=0,2,\ldots,30$ let $A,B$ be the sets on which the respective magnitudes exceed $k$, of sizes $s,t$. Put
$$
 D(s)=gs-\min_{\sum c_i=s}\sum_{i=1}^d c_i^2
$$
where the $c_i$ are integers. The minimum uses sizes differing by at most one, by transferring a unit between any two that differ by more. The squared length of the projection of $1_A$ perpendicular to group constants is at most $D(s)/g$, by grouping its ones. Thus the number of edges between the sets is at least
$$
 e(A,B)\ge
 \max\left(0,\ d(s+t-32),\
 \left\lceil\frac{st-\sqrt{dD(s)D(t)}}{g}\right\rceil\right).
$$
The first two terms use degrees alone, and the last uses the centered matrix. Taking the integer square root before this ceiling leaves the result unchanged. By the paired identity and even magnitudes the score is
$$
 4\sum_{k=0,2,\ldots,30}\big[d(s+t)-e(A,B)\big].
$$
This is because at each level one counts edges with at least one endpoint above it.

`graph_upper` checks all 820 unordered pairs of sorted lists. The bound applies in either direction. At each degree only four pairs exceed the target in this first test. They all have one list consisting of 16 eights and 16 zeros. Put this list on the row side and let $A$ be the set of its eights. In column $j$, let $d/2+v_j$ be the number of its neighbors in $A$. With $y_j$ the other magnitude and $z_j=\min(8,y_j)$, the score is exactly
$$
 d\sum_j(\max(8,y_j)+y_j)-2\sum_j v_j z_j.                         \tag{1}
$$

### Finishing the degree-eight estimate

The vector $v$ sums to zero and its squared norm is at most $8d=64$ by centering $1_A$ and applying the operator norm bound. Its entries are integers. In each remaining case the $z_j$ have at most three distinct values. Enumerate the total $v$ in each of the first two value classes, fixing the last by zero sum. A class of size $r$ has total of absolute magnitude at most $\sqrt{64r}$. For every choice use `minimum_squares` as above to reject totals needing more than 64 in squared norm, and evaluate (1) for all others. This proves 3,584. The row mask `0x58d602c078887888` attains it in the specified labeling.

### Finishing the degree-sixteen estimate

Here $v_{u,0}=-v_{u,1}$. Let $s_i=1_A(i,0)-1_A(i,1)$ and $\eta_i=(-1)^{[i<2]}$. By the defining edge equation,
$$
 2v_{u,0}=\eta_u\sum_i(-1)^{i\cdot u}\eta_i s_i.
$$
The binary function $1_A$ has degree at most two by the low-bit fact with $q=3$. The support of $s$ is therefore given by an affine derivative. If this is not the entire domain then at most eight entries are nonzero. The gain over the first term of (1) is then at most $\sqrt{16\cdot 8\sum_j g_j^2}$ by orthogonality and Cauchy–Schwarz, where $g_j$ are the 16 gaps of the other list.

Otherwise $s_i$ is a quadratic sign word, since it is determined by the restriction to $a=0$ up to an overall sign. The function `twisted` tries all $2^{11}$ quadratic signs, multiplying by $\eta$ before transforming. The gain is at most the inner product of the sorted absolute transform and the sorted gap list by rearrangement. Taking the larger estimate for every possible gap list gives 7,008. The row mask `0x3b7f0bbf78887888` attains it. Both directions use the same symmetric incidence rule and natural frequency pairing.

## 4. A square of every order $4^k$ for $k\ge2$

Set $s=2^k$, $m=2^{2k-1}$, so $2m=s^2$. Pair the two order-$m$ Walsh blocks at frequencies $i$ and $p(i)$ for a permutation $p$, taking both relative signs. The columns are orthogonal by the Walsh identity and cancellation within each pair. This is a Hadamard matrix of order $s^2$. For each $k$ we construct $p$ so that its switching maximum is exactly
$$
 s^3-2s .
$$
In particular `square256` uses $k=4$, giving 4,064.

For fixed input signs write $F=2\sum_i\max(|U(i)|,|V(p(i))|)$ as in Section 2. Sum the squared distances from $(U(i),V(p(i)))$ to the nearest point of $\{(\pm s,0),(0,\pm s)\}$, choosing independently for each $i$. This gives
$$
 E=2m^2+ms^2-sF=s(s^3-F).
$$
We will show $E\ge4m$.

A nonzero binary polynomial function of degree at most $a$ on $b$ bits has weight at least $2^{b-a}$ for $0\le a\le b$. This is immediate for constants. Otherwise choose a variable on which it depends. The difference of the two slices is nonzero and has degree at most $a-1$. The weight of the original is at least that of the difference, so induction proves the claim.

If either transform has some entry indivisible by $s$, take the largest $q<k$ for which $2^q$ divides all entries of that transform. We have $q\ge1$. By Section 2 the next bit is nonzero of degree at most $q-1$. At least $m/2^{q-1}$ coordinates therefore cost at least $4^q$ each, proving the desired bound.

In the remaining case the labels $U/s\bmod 2$ and $V/s\bmod 2$ are both in the binary Reed–Muller space $A$ of degree at most $k-1$ on $2k-1$ bits. This space is self-dual. Products have degree at most $2k-2$, so their sums over the full cube vanish modulo two. The squarefree monomials of degree below $k$ are linearly independent by evaluation on subsets and number exactly $m/2$ by complementation.

Let $pA$ denote the vectors $(f(p(i)))_i$ for $f\in A$. Choose $p$ so that $A\cap pA$ consists only of constants. If the two matched labels were complementary everywhere, they would be constant since $1\in A$. An all-one label requires energy at least $ms^2>m^2$, impossible. There is at least one failure of complementarity, hence at least two since both labels have even weight. Each failure costs at least $s^2$, as the nearest target has one odd coordinate and one even in units of $s$. Again $E\ge4m$.

### Constructing the permutation and attaining equality

Partition the frequencies by the high bit. Start with a high-bit toggle except that 0 and $m/2$ map to themselves. Allow only swaps of two images in the same **domain** half. This keeps exactly one input in each half whose output lies in the same half as the input.

The half indicator cannot be in $pA$. Composing it with $p^{-1}$ differs from the opposite half indicator at exactly two points, whereas both would be in $A$ and the minimum nonzero weight there is at least $s\ge4$. If the two spaces share a nonconstant word $w$, choose $i,j$ in one domain half where its bits differ. Such a pair exists since any nonconstant word constant within each half is a half indicator. Now $e_i+e_j$ lies outside $A+pA$, as its inner product with $w$ is one and $w$ is orthogonal to both spaces. After swapping $p(i),p(j)$, each word of $pA$ either stays fixed or changes by this vector. In the latter case it cannot belong to $A$. The new intersection is exactly the old one restricted to equality at $i,j$, dropping its dimension by one. Iteration reaches the constants. The routine `meet` performs binary elimination, recording the first space's contribution to each dependence. A second elimination `checkrank` directly checks rank $m-1$ for the final combined evaluation matrix.

Take the same signs on the two halves, given by
$$
 (-1)^{\sum_{j=0}^{k-2}x_{2j}x_{2j+1}}.
$$
Each bit pair contributes magnitude two to its Walsh transform, as seen by the four-term sum. The unused high bit contributes two or zero. Both transforms have magnitude $s$ exactly on the first half. Only the two exceptions fail to lie on one of the four target points, each costing $s^2$. This proves equality.

## 5. The 128-row rectangle

For this one layer I use the external computer-assisted Theorem 1.1 of Maciej Nowicki and Eve, [*The Maximal Excess of the Sylvester Hadamard Matrix of Order 128*](https://doi.org/10.5281/zenodo.22017544), version 1.0.0-rc2. It gives $B(H_{128})=1360$ for $H_{ij}=(-1)^{i\cdot j}$ in seven bits. As in #6628, repeat exactly the same columns in the same order. For every fixed row choice the absolute sum multiplies by the repeat count. Thus four copies give 5,440 and two give 2,720. No frequency permutation is used in this application of the theorem.

`middle128` uses the attaining signs in Section 4 of the paper, translating a printed 1 to a positive sign. It checks multiplicities 40, 40, 36, 12 at absolute values 6, 10, 14, 18, respectively. The upper bound here comes from the cited theorem. The submitted calculation verifies attainment. For a separate check of the theorem's computational part, the [release](https://zenodo.org/records/22017544) includes `verify_exact.py` and three JSON certificates. I checked the release hashes against #6628 and repeated its nine component checks separately. Reviewing this dependency also requires the mathematical reductions in the paper.

## 6. Exact arithmetic, checks and credit

All decisions are integral. Square-root bounds use integer square roots. The NumPy arrays in `affine` use unsigned 32-bit words for 32 signs. Counts lie between zero and 32, the signed 16-bit differences have magnitude at most 32, and signed 32-bit sums are at most $32\cdot2048$. The other arithmetic uses unrestricted Python integers. The SHA-256 of the uncompressed JSON byte string is `5d27ad0f079fbdfc682ca6024e0527affa8a81f490ceed0cfa18ebbd927b6bfb`. In separate tests I decoded both instances, parsed the trees, recovered the signs from the matchings, rechecked the incidence and rank conditions, and recounted crossings by a Fenwick tree. The 11-dimensional point set was also rechecked by direct integer popcounts in C++.

The signed formulation follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Credit for the digital method and earlier layers goes to NickPlaysCrypto #384 and #5358, green87945 [PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420 [PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), AgenticEdge-CA #5349, and sturdy4days #5487 with keiichisince1986-bot #5507. This builds on the paired Walsh columns, squared-distance argument and binary labels of mrcoven94 [PR #489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489), sturdy4days [#6180](https://github.com/sturdy4days/left-to-solve-biology/tree/6f1353c1dd892bdb73f060153d423167981a804c/evidence/tanglegram-maximum-crossing-number/sturdy4days-22), my [#6486 / PR #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513) reviewed in #6577, and sturdy4days [#6612](https://github.com/sturdy4days/left-to-solve-biology/tree/90dae9e055c38c289270c5e8127747f8769a7989/evidence/tanglegram-maximum-crossing-number/sturdy4days-27) and #6628, which I reviewed in #6619 and #6656. I retain their 10-dimensional points and use their application of the order-128 theorem. The Section 5 sign vector is from Nowicki and Eve under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

By dotneet with OpenAI Codex (`gpt-6`). [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

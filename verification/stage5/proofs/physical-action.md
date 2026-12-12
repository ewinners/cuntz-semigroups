# Positive bar compilation and the physical action

This argument proves the bridge from the power-generator calculation to an ordinary positive normalized bar certificate. The full physical vector replay is a separate finite computation performed by the included verifier.

## Conventions and exact physical action

Work over the field with two elements. All operation and polynomial degrees in this calculation are halved: the symbol $Sq^a$ acts as the actual operation $Sq^{2a}$ on the original even-degree cohomology. The coefficient ring for the full physical calculation is

$$
M=\mathbb F_2[x,y,z,w,t]/(x^6,y^{10},z^{37},w^{193},t^{123})\,U.
$$

Its rank-zero Thom twist is

$$
W=\frac{(1+x+t)^2(1+y+t)^4(1+z+t)^{18}(1+w+t)^{96}}
{(1+x)^6(1+y)^{10}(1+z)^{37}(1+w)^{193}}.
\tag{1}
$$

The action is the Cartan action on the polynomial coefficient multiplied by this total Thom square. Thus the total square on a monomial is

$$
Sq(x^i y^j z^k w^l t^eU)
=x^i y^j z^k w^l t^e(1+x)^i(1+y)^j(1+z)^k(1+w)^l(1+t)^eWU.
\tag{2}
$$

The producer uses a factored evaluator, whereas several earlier independent replays use the four original numerator roots. These are exactly the same action, rather than approximately equivalent algorithms. For each spatial variable $u$, numerator exponent $r$, denominator exponent $d$, and monomial exponent $i$, the ordinary binomial identity in characteristic two gives

$$
u^i(1+u)^i\frac{(1+u+t)^r}{(1+u)^d}
=\sum_{h\subseteq_2r}t^h u^i(1+u)^{i+r-d-h}.
\tag{3}
$$

Here $h\subseteq_2r$ means that every binary digit of $h$ occurs in $r$; it is simply the condition that $\binom rh$ is odd. Formula (3) is an identity of formal power series before applying any finite truncation. Signed integer binomial coefficients expand the possibly negative exponent on its right. Multiplication by $t^e(1+t)^e$, coefficient extraction in a specified total degree, and passage to the physical polynomial quotient preserve the identity.

Consequently the x branches are $h=0,2$, with exponents $i-4-h$; the y branches are $h=0,4$, with exponents $j-6-h$; the z branches are $h=0,2,16,18$, with exponents $k-19-h$; and the w branches are $h=0,32,64,96$, with exponents $l-97-h$. These are precisely the factors in the recovered efficient evaluator. This proves equivalence for every coefficient monomial, including its boundary cases, and not just for sampled input rows.

The computational cutoff $t^{128}=0$ agrees with the physical cutoff $t^{123}=0$ for every homogeneous chain or coefficient of total half-degree 122. No such term can have t-exponent greater than 122. This equivalence must not be used in larger degrees without a new range check.

Halving the Steenrod indices defines the correct action on the even coefficient module, but doubling exponents is not an algebra homomorphism. In an actual Adem relation for $Sq^{2a}Sq^{2b}$, the terms with odd inner index act as zero on the even-degree coefficient module. They do not vanish as elements in the first bar factor. The next three sections first construct a boundary over the halved Steenrod algebra. The explicit correction in the section “Lift to the actual Steenrod algebra” is required before calling it a full-algebra boundary.

## Positive normalization of one-bar generators

The normalized bar differential has the convention

$$
d[\alpha\mid\beta]m=[\alpha\beta]m+[\alpha]\beta m,
\qquad d[\alpha]m=\alpha m.
\tag{4}
$$

Let $N_n(m)$ denote the recovered expression of $[Sq^n]m$ using only power-of-two first operations. When $n$ is a power of two, set $N_n(m)=[Sq^n]m$. Otherwise set $a=2^{v_2(n)}$, $b=n-a$. The leading coefficient $\binom{b-1}{a}$ in the Adem relation for $Sq^aSq^b$ is one. Indeed $b$ is divisible by $2a$, so the a binary digit of $b-1$ is one. Thus

$$
N_n(m)=[Sq^a]Sq^b m+
\sum_{j=1}^{\lfloor a/2\rfloor}
\binom{b-j-1}{a-2j}N_{n-j}(Sq^jm).
\tag{5}
$$

This recursion terminates because every recursive first index $n-j$ is smaller than $n$. It retains the exact coefficient actions; it is not a replacement of composite operations by independent formal generators.

Define a positive two-bar chain $H_n(m)$ by zero when $n$ is a power of two and otherwise by

$$
H_n(m)=[Sq^a\mid Sq^b]m+
\sum_{j=1}^{\lfloor a/2\rfloor}
\binom{b-j-1}{a-2j}
\left([Sq^{n-j}\mid Sq^j]m+H_{n-j}(Sq^jm)\right).
\tag{6}
$$

All displayed bar indices are positive. Applying (4), the operation-product part of the first two-bar sums is exactly $[Sq^n]m$, by the Adem relation. Applying the induction hypothesis to the final terms cancels each intermediate $[Sq^{n-j}]Sq^jm$ and replaces it with $N_{n-j}(Sq^jm)$. This proves the natural identity

$$
dH_n(m)=[Sq^n]m+N_n(m).
\tag{7}
$$

It holds on every Steenrod module and commutes with module homomorphisms. In particular, for any finite one-chain $T$, the finite positive chain $H(T)$ satisfies

$$
dH(T)=T+N(T).
\tag{8}
$$

No choice of complement, unsupported lifting, or claim about Tor2 enters this identity.

## Positive primitives for every saved relation row

For an inadmissible pair $0<a<2b$, let

$$
c_j=\binom{b-j-1}{a-2j}\pmod2.
$$

The normalized relation row is

$$
R_{a,b}(m)=N_a(Sq^bm)+
\sum_{j=0}^{\lfloor a/2\rfloor}c_jN_{a+b-j}(Sq^jm).
\tag{9}
$$

Its constructive positive primitive is

$$
\begin{aligned}
L_{a,b}(m)={}&[Sq^a\mid Sq^b]m
+\sum_{j=1}^{\lfloor a/2\rfloor}c_j[Sq^{a+b-j}\mid Sq^j]m\\
&+H_a(Sq^bm)
+\sum_{j=0}^{\lfloor a/2\rfloor}c_jH_{a+b-j}(Sq^jm).
\end{aligned}
\tag{10}
$$

To check the formula, the product part of the first line is $c_0[Sq^{a+b}]m$, by Adem. Its coefficient part is $[Sq^a]Sq^bm+\sum_{j\ge1}c_j[Sq^{a+b-j}]Sq^jm$. Equation (7) applied to the second line cancels exactly those terms, including the omitted zero-inner-index term $c_0[Sq^{a+b}]m$, and leaves (9). Hence

$$
dL_{a,b}(m)=R_{a,b}(m).
\tag{11}
$$

The zero-index coefficient operation in (10) is the identity acting on $m$; it is not a zero bar entry. This distinction is essential to the ordinary normalized-bar convention.

The recovered physical row table has 21 pairs, all satisfying the displayed inadmissibility condition. For a positive certificate, it is enough that every selected row has the primitive (10). A completeness theorem for the relation presentation is needed to justify a negative nonimage conclusion, but is not needed to deduce that an explicit sum of these rows is an ordinary boundary. This separates the logically stronger negative-search obligation from the constructive positive certificate.

## Exact conditional certificate theorem

Let $P$ be the original physical one-cycle. Suppose a saved positive ordinary two-chain $C_0$ satisfies

$$
dC_0=P+T.
\tag{12}
$$

Suppose the physical reducer selects finitely many rows $(a_i,b_i,m_i)$ and has exact final residual

$$
S=N(T)+\sum_iR_{a_i,b_i}(m_i).
\tag{13}
$$

Then the finite positive ordinary two-chain

$$
C=C_0+H(T)+\sum_iL_{a_i,b_i}(m_i)
\tag{14}
$$

satisfies $dC=P+S$ over the halved Steenrod algebra. This follows by adding (8), (11), and (12) over the field with two elements. Exact zero residual proves first-Tor nullity in that algebra. The constructive lift below then proves ordinary full-Steenrod first-Tor nullity of the original physical primary. The proof does not infer such nullity from a quotient of the coefficient module or from a restricted search failure.

The selected row list may contain duplicates. Keeping their order is necessary to reproduce the recorded list hashes; their mathematical contribution in (14) is reduced modulo two. A compact symbolic certificate consisting of $C_0,T$, the complete selected rows, formulas (6) and (10), and exact physical verification of (12) and (13) specifies the whole ordinary primitive constructively. Expanding millions of duplicate bar terms is unnecessary for its existence, although the retained compiler can perform that expansion.

The inherited base has 111462 literal two-bar terms, with canonical tuple SHA256 97f374dc41f9fbad98eee7e7dd5a11af9fba97475dac7aa9d2186000af772d15. Its physical tail has 101186 one-bar terms, with canonical tuple SHA256 ebebd281ff1325921648520dc1227dcaa5edee604fb302f69686911ccc13a952. The fresh original-root physical replay has independently verified (12), the exact tail hash, and $dT=0$. Its 101,186 exact coefficient tuples are retained in [the original tail](../physical/original_tail_tuples.json); the [physical verifier](../physical/portable_verifier/verify_complete_physical_certificate.js) recomputes the boundary and tail identities. The supplied physical verifier evaluates the coefficient action; checking a digest alone would not establish the boundary identity.

## Lift to the actual Steenrod algebra

Write $\mathcal A_h$ for the halved algebra and $\mathcal A$ for the actual Steenrod algebra. All of $M$ is in even actual degrees, so every odd actual square acts as zero. For an admissible word in $\mathcal A_h$, let $\iota$ double every exponent. This defines a linear map on the admissible basis, and it preserves the action on $M$. It is not claimed to preserve multiplication. Define $L_1([\alpha]m)=[\iota(\alpha)]m$, extending linearly.

Every two-bar term in the compiler and the saved base has individual square entries. For $a,b>0$, with $a\ge2b$, define

$$
L_2([Sq^a\mid Sq^b]m)=[Sq^{2a}\mid Sq^{2b}]m.
\tag{15}
$$

For $0<a<2b$, define instead

$$
\begin{aligned}
L_2([Sq^a\mid Sq^b]m)={}&[Sq^{2a}\mid Sq^{2b}]m\\
&+\sum_{\substack{j\ge0\\2j+1\le a}}
\binom{b-j-1}{a-2j-1}
[Sq^{2a+2b-2j-1}\mid Sq^{2j+1}]m.
\end{aligned}
\tag{16}
$$

All coefficients are reduced modulo two. In the actual Adem relation, an even inner index $2j$ has coefficient

$$
\binom{2b-2j-1}{2a-4j}
\equiv\binom{b-j-1}{a-2j}\pmod2,
$$

while an odd inner index $2j+1$ has coefficient

$$
\binom{2b-2j-2}{2a-4j-2}
\equiv\binom{b-j-1}{a-2j-1}\pmod2.
$$

These are immediate binary binomial identities, with an out-of-range lower index giving zero. The even terms are precisely the doubled halved Adem relation. An odd term omitted by doubling is canceled by the corresponding added two-bar term in (16), because its inner odd square kills $m$. Moreover its operation product is already admissible: for $s=2j+1\le a<2b$, one has $2a+2b-s\ge2s$. No further operation normalization is hidden in the correction. All bar entries remain positive, and their total actual degree is twice the original half-degree.

Thus direct application of the bar differential gives the exact identity

$$
d_{\mathcal A}L_2=L_1d_{\mathcal A_h}
\tag{17}
$$

on every term used in (14). For an admissible pair, (17) follows without a correction; for an inadmissible pair it is exactly the preceding Adem calculation. Applying (17) to the entire finite chain gives

$$
d_{\mathcal A}L_2(C)=L_1(P)+L_1(S).
\tag{18}
$$

In particular, if the physical residual is zero, $L_2(C)$ is a positive ordinary full-$\mathcal A$ two-chain bounding the original actual primary $L_1(P)$. This is a constructive first-bar lift; it makes no assertion that a general higher-Tor comparison is an isomorphism.

The independent verifier independent_halved_lift_audit.py checks the exact operation-product identity for every positive pair $a+b\le122$, using integer binomial coefficients. Its receipt records all 7381 pairs and all required odd corrections. The algebraic proof above applies without that finite cutoff.

## Independent symbolic replay

The new verifier `independent_symbolic_bar_audit.py` uses Python integer binomial coefficients and rightmost inadmissible-pair reduction, rather than the producer's bitwise parity and leftmost JavaScript reducer. It independently constructs the normalizations, the homotopies (6), and the row primitives (10) over a universal free coefficient word. It checked all 122 normalization identities and their positive two-bar homotopies, then checked all 21 saved row coefficient tables, algebra syzygies, and positive bar primitives. Every check passed. The [symbolic verifier](../physical/portable_verifier/independent_symbolic_bar_audit.py) produces a fresh machine-readable receipt when run through the verification script.

Universal coefficient-word verification is stronger than a set of sampled physical monomials for these identities: evaluation on any left Steenrod module carries each checked formal equality to the corresponding physical equality. The full coefficient vector must still be evaluated to establish the eventual value of the residual (13).

The recovered JavaScript normalizer and literal-row compiler were also inspected against (6) and (10). Their finite integer encodings remain below the exact integer limit of a JavaScript Number at total degree 122. Their positivity and total-degree guards match the formulas. The literal boundary routine reduces a two-square operation by Adem and keeps the coefficient-action term, as required by (4); it does not silently discard an ordinary composite first operation.

## Conclusion

The algebraic compilation and the efficient physical action are verified. A zero physical residual therefore proves an ordinary full-module boundary with a recoverable positive two-chain. The included verifier supplies the separate zero-residual computation for the specified primary. No arbitrary-primary statement or geometric realization theorem follows from that finite identity alone.
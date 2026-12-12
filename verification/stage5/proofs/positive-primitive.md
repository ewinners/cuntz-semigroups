# Positive primitive for the specified full physical primary

This document constructs a positive ordinary two-bar primitive for the specified 1,144-term chain in [physical_primary_tuples.json](../physical/physical_primary_tuples.json). It is a statement about this finite primary and its specified coefficient action. The included [physical verifier](../physical/portable_verifier/verify_complete_physical_certificate.js) starts from the complete original 101,186-term tail, freshly normalizes it to 93,433 terms, evaluates the 377,722 rows remaining after cancellation over the field with two elements, and obtains zero residual. The algebraic construction below explains why that finite equality gives the required ordinary primitive.

## The physical coefficient module

Suppress the fixed even degree of the Thom generator u and use half-degrees for polynomial coefficients. The module is

$$
M=\mathbb F_2[x,y,z,w,t]/(x^6,y^{10},z^{37},w^{193},t^{123})\,u.
$$

Its specified physical total even-square action has Thom factor

$$
W(s)=\frac{(1+s(x+t))^2(1+s(y+t))^4
(1+s(z+t))^{18}(1+s(w+t))^{96}}
{(1+sx)^6(1+sy)^{10}(1+sz)^{37}(1+sw)^{193}}.
$$

Thus the half-index operation Q^n is the actual operation Sq^(2n) on M. The square of a polynomial coefficient is evaluated by substituting v+sv² for every v in {x,y,z,w,t}, multiplying by W(s), and extracting s^n. All odd actual Steenrod squares act by zero because M is concentrated in even cohomological degrees. Computation takes place in relative half-degree 122; using an auxiliary evaluation cap 128 gives the same result as cap 123 in this degree, since no retained term can have t-exponent above 122.

The factorized evaluator used for the large replay is identical to this uncombined action before truncation; [the physical-action proof](physical-action.md) gives the algebraic identity. The evaluator retains every coefficient term in the specified degree, and the final replay uses the complete module action.

## Positive normalization homotopies

For the half-index Steenrod algebra, write a one-bar term as [Q^n]m. In characteristic two,

$$
d_2([Q^a\mid Q^b]m)=[Q^aQ^b]m+[Q^a]Q^b m.
$$

Define Φ_n(m) recursively as a linear combination of one-bars whose left operations are powers of two. If n is a positive power of two, Φ_n(m)=[Q^n]m and H_n(m)=0. Otherwise let a be the lowest nonzero binary digit of n, let b=n−a, and put

$$
c_j=\binom{b-j-1}{a-2j}\pmod2.
$$

Here a<2b, the leading Adem coefficient is one, and

$$
Q^n=Q^aQ^b+\sum_{j=1}^{\lfloor a/2\rfloor}c_jQ^{n-j}Q^j.
$$

Define

$$
\Phi_n(m)=[Q^a]Q^b m+
\sum_{j=1}^{\lfloor a/2\rfloor}c_j\Phi_{n-j}(Q^j m)
$$

and

$$
H_n(m)=[Q^a\mid Q^b]m+
\sum_{j=1}^{\lfloor a/2\rfloor}c_j
\bigl([Q^{n-j}\mid Q^j]m+H_{n-j}(Q^j m)\bigr).
$$

The recursion decreases n and all displayed bar entries are positive. Applying d₂, the product terms cancel by the displayed Adem identity, and the remaining terms give

$$
d_2H_n(m)=[Q^n]m+\Phi_n(m).
$$

Extend Φ and H linearly to finite one-bar chains. Consequently

$$
d_2H(S)=S+\Phi(S).
$$

The independent verifier checks all 122 required normalization identities and their positive two-bar homotopies. The replay uses the explicit `normal` function from the saved power-normalizer source, rather than an existential choice of representative.

## Positive primitives for every selected row

Every selected tuple is [a,b,i,j,k,ℓ,r] with a,b>0 and a+b+i+j+k+ℓ+r=122. It denotes one of the 21 retained Adem-pair row operators applied to the coefficient monomial $m=x^i y^j z^k w^\ell t^r u$. More formally, for an arbitrary coefficient m and a<2b define

$$
r_{a,b}(m)=\Phi_a(Q^b m)+
\sum_{j=0}^{\lfloor a/2\rfloor}
\binom{b-j-1}{a-2j}\Phi_{a+b-j}(Q^j m).
$$

The polynomial coefficients of these 21 operators are precisely the saved `rowTable`; their canonical JSON SHA256 is `56c3a6b008f3daa91acc319af78cef8d4eaa3bcbd4b92a773c294b743a3b53fe`. The independent verifier checked all 21 tables using a separate rightmost-Adem implementation.

Let

$$
T_{a,b}(m)=[Q^a\mid Q^b]m+
\sum_{j=1}^{\lfloor a/2\rfloor}
\binom{b-j-1}{a-2j}[Q^{a+b-j}\mid Q^j]m.
$$

Its boundary is the corresponding unnormalized one-bar Adem relation. Therefore the explicit chain

$$
J_{a,b}(m)=T_{a,b}(m)+H_a(Q^b m)+
\sum_{j=0}^{\lfloor a/2\rfloor}
\binom{b-j-1}{a-2j}H_{a+b-j}(Q^j m)
$$

satisfies d₂J_(a,b)(m)=r_(a,b)(m). The j=0 summand is H_(a+b)(m); it introduces no zero bar entry. The [positive bar construction](physical-action.md) specifies these chains explicitly and proves their identities. Thus each saved selected row already comes with a specified ordinary positive primitive. No completeness assertion about the row presentation is needed to accept a positive equality of their sum with a given normalized tail.

## The retained finite equality and its consequence

The original-root replay constructs a positive base chain C₀ with 111,462 terms and verifies

$$
d_2C_0=P+S,
$$

where P is the 1,144-term physical primary and S is the 101,186-term original physical tail. It checks both the base-chain hash and the tail hash before performing this test, and separately verifies d₁S=0. The concrete C₀ and P tuples are now retained in `base_ordinary_chain_F2.json` and `physical_primary_tuples.json`. The included [physical verifier](../physical/portable_verifier/verify_complete_physical_certificate.js) evaluates their boundary from these complete tuple inputs; the original producer is not needed for this check.

The canonical tuple hash of C₀ is `97f374dc41f9fbad98eee7e7dd5a11af9fba97475dac7aa9d2186000af772d15`. The canonical tuple hash of S is `ebebd281ff1325921648520dc1227dcaa5edee604fb302f69686911ccc13a952`.

The supplied row list selected 518,076 rows in their recorded order. Their ordered tuple hash is `fc4297ee7cc3150d127b7025b442087e4c8074ee991a40607ba1a96db603d62b`. Cancellation over F₂ leaves 377,722 tuples in `final_selected_rows_F2.json`, whose canonical tuple hash is `44f9baa37bbeaaf09f8a2811503b6fb8e5c725146ab6b34b8470131e2c87fa5c`.

Let R denote that F₂-reduced tuple set. The complete physical replay starts from S itself, constructs Φ(S), and evaluates every r_(a,b)(m) for R using the complete physical action. It does not load a recovered or incrementally updated active state. Its required equality is

$$
\Phi(S)=\sum_{(a,b,m)\in R}r_{a,b}(m).
$$

Given this exact equality, define the finite positive chain

$$
C=C_0+H(S)+\sum_{(a,b,m)\in R}J_{a,b}(m).
$$

Then

$$
\begin{aligned}
d_2C
&=(P+S)+(S+\Phi(S))+
\sum_{(a,b,m)\in R}r_{a,b}(m)\\
&=P.
\end{aligned}
$$

This formula, the finite tuple inputs, and the terminating H/J recursion specify the entire positive primitive. They avoid any need to print millions of expanded ordinary two-bar terms while retaining an unambiguous constructive chain.

## Lift to the actual full Steenrod algebra

The half-index algebra is not inserted into the actual Steenrod algebra by treating Q^n↦Sq^(2n) as a multiplicative embedding. The ordinary two-bar primitive is instead lifted by the explicit [chain correction](halved-lift.md), also proved below.

On one-bars put L₁([Q^a]m)=[Sq^(2a)]m. For a,b>0 put

$$
\begin{aligned}
L_2([Q^a\mid Q^b]m)
={}&[Sq^{2a}\mid Sq^{2b}]m\\
&+\mathbf1_{a<2b}
\sum_{\substack{j\ge0\\2j+1\le a}}
\binom{b-j-1}{a-2j-1}
[Sq^{2a+2b-2j-1}\mid Sq^{2j+1}]m.
\end{aligned}
$$

The coefficients are reduced modulo two. In the actual Adem identity, the even inner indices give the doubled half-index terms by Lucas’s identity. The odd inner index $2j+1$ gives exactly the displayed correction coefficient, since

$$
\binom{2b-2j-2}{2a-4j-2}
=\binom{b-j-1}{a-2j-1}\pmod2.
$$

The right coefficient-action term of each added bar is zero because Sq^(2j+1) acts trivially on M. Its product term cancels the corresponding odd-odd product in the actual Adem relation. Hence d₂L₂=L₁d₂ on every compiled bar occurring here. Every added bar still has two positive entries. For example, the lift of [Q¹|Q¹]m is [Sq²|Sq²]m+[Sq³|Sq¹]m.

The included [actual-Adem verifier](../physical/portable_verifier/independent_halved_lift_audit.py) checks every positive pair $a+b\leq122$: 7,381 pairs in total, 4,695 with nonzero corrections and 16,865 correction terms. The general identity follows from the algebraic proof and is not inferred from this finite range. Applying L₂ to C therefore gives an explicit positive ordinary full-$\mathcal A$ chain with boundary L₁P.

## Precise scope

The specific full physical primary P is zero in ordinary first Tor over the actual full Steenrod algebra. The direct coefficient failures at old110,112,113,116,117,119 remain valid failures of their stated restricted direct spans; the coupled row choices overcome those particular restrictions without changing their negative certificates. The all-classes stable functional problem, arbitrary later stages, and geometric implications requiring additional hypotheses are separate statements. Their status must be taken from the corresponding complete mathematical arguments rather than inferred from this one positive primary certificate.

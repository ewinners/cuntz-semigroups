# Constructive lift from halved bar certificates to the ordinary Steenrod algebra

The polynomial calculations use halved cohomological degrees. A symbol Sq^a in that computation acts on the actual even-degree module M as Sq^{2a}. Simply doubling Steenrod exponents is not an algebra homomorphism, so a literal ordinary-bar certificate requires the correction below.

Let the halved positive two-bar basis term be [Sq^a|Sq^b]m, with a,b>0 and m in the even-degree module. If a>=2b, lift it to [Sq^{2a}|Sq^{2b}]m. If a<2b, define its lift as

$$
L_2([\operatorname{Sq}^a|\operatorname{Sq}^b]m)
= [\operatorname{Sq}^{2a}|\operatorname{Sq}^{2b}]m
+\sum_{0\le j,\ 2j+1\le a}
 \binom{b-j-1}{a-2j-1}
 [\operatorname{Sq}^{2a+2b-2j-1}|\operatorname{Sq}^{2j+1}]m.
$$

Coefficients are in F2. The actual Adem relation for Sq^{2a}Sq^{2b} contains even-inner terms, whose coefficients reduce by Lucas to binom(b-j-1,a-2j), and odd-inner terms, whose coefficients reduce to binom(b-j-1,a-2j-1). The first family is exactly the doubled halved Adem relation. Every odd-inner operation annihilates M because its cohomology is concentrated in even degrees. Consequently the differential of an added correction term is just its odd-odd product in the first-bar factor. This cancels the corresponding omitted actual Adem term.

Each odd-odd product is admissible: i=2j+1<=a and a<2b imply 2a+2b-i>=2i. Therefore no additional hidden normalization is needed. The lift L1 on first-bar singles and admissible products doubles their exponents. The identity dL2=L1d follows on every displayed generator and hence on every finite F2 sum used by the compiler. All operations in L2 are positive; total actual degree is twice the halved degree.

Thus an exact zero ordinary first-bar residual in the halved calculation, with its finite positive two-chain, gives an explicit full ordinary Steenrod-algebra two-chain after these corrections. This argument addresses the bar-algebra quotient issue. It does not turn an arbitrary quotient of the coefficient module into the full physical module, and it does not establish a geometric realization theorem.

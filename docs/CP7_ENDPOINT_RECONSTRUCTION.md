# The multiplicity-three endpoint: reconstructed finite input and proof

**Status.** The missing finite premises of the December 13 conditional endpoint have been independently reconstructed from the stated Thom module, using the retained exact resolution engine. The resulting calculations reproduce the archived mathematical data, not the original bytes of the two missing files. This note supersedes the *missing-numerical-input* notices in the frozen projective manuscripts and the DYN-C1 audit disposition. The original geometric arguments and their stated review qualifications are retained; this is not a new independent verification of every topological comparison or a machine-checked proof of Adams permanence.

The endpoint is the [absolute repeated-line threshold theorem](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-the-exact-repeated-line-threshold-d-3-is-seven). Its conclusion, at the geometric comparisons used there, is
$$
y_*+3[H_d]\in K^0(\mathbb{CP}^5\times\mathbb{CP}^d)^+
\quad\Longleftrightarrow\quad d\le 6,
\qquad D(3)=7.
$$
Here $y_*=2-3z^2+3z^3-2z^4+z^5$, $z=[H_x]-1$, and positivity means representation by an actual complex bundle. In particular, at $d=7$ the desired class has rank five. The assertion is about **all** its potential representatives.

## 1. The finite input is determined by the geometry

Put $Y=\mathbb{CP}^5_x\times\mathbb{CP}^7_y$ and let $\eta=E\boxplus3H_y$, where the inherited actual rank-three bundle $E$ represents $y_*+1$ and has $c(E)=1+3x^2$. The [actual pair construction](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-cp7-actual-representatives-the-first-miller-stage-and-the-primary-character) and its [Euler/cofiber transport](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-the-cp7-stable-euler-transfer-its-thom-cofiber-and-primary-class-transport) use the rank-zero Thom spectrum
$$
 B=(Y\times\mathbb{CP}^7_t)^\zeta,qquad
 \zeta_{\mathbb C}=((\eta-1)\otimes H_t+1)-TY+\mathbb C^6.
$$
The tangent bundle in this expression is that of $Y$, not of the product with the auxiliary projective space. By the complex Thom isomorphism,
$$
H^*(B;\mathbb F_2)=\mathbb F_2[x,y,t]/(x^6,y^8,t^8)\,U,qquad
 |x|=|y|=|t|=2,quad |U|=0.
$$
For the virtual rank-two class $E-1$, tensoring by $H_t$ gives total Chern class mod two $1+x^2+t^2$. The three remaining lines contribute $(1+y+t)^3$. The inverse tangent factor mod two is $(1+x)^{-6}(1+y)^{-8}=1+x^2$ in the truncated polynomial ring. Thus the twist has total Stiefel--Whitney class
$$
w(\zeta)=(1+t^2+x^2t^2+x^4)(1+y+t)^3.
$$
Write $w(\zeta)=\sum w_{abc}x^ay^bt^c$. Cartan and the Thom identity give the exact rule
$$
Sq^{2n}(x^iy^jt^k U)
 =\sum_{a+b+c+p+q+r=n}
 w_{abc}\binom{i}{p}\binom{j}{q}\binom{k}{r}
 x^{i+p+a}y^{j+q+b}t^{k+r+c}U.
$$
All coefficients are mod two, out-of-range monomials vanish, and odd squares are zero. This formula supplies every operation required for the finite full-Steenrod calculation. It does not require guessing any entries in a missing table.

The [replacement module producer](../verification/additional-inputs/exploratory_cp7_transfer_model_first_invariants.py) implements this rule. Using the minimal-resolution engine, with monomials ordered by total degree and then exponent tuple, it constructs a degree-at-most-14 module of dimension 116. The degree-14 minimal relation generators of the first free kernel are numbered 50, 51, 52, 53. The [new relation table](../verification/additional-inputs/CP7_FIRST_RELATION_GENERATORS_EXTRACTED.json) contains their full differentials, generator polynomials, and Milnor operations, computed from the module. Each differential agrees term-for-term with the independently retained stem-thirteen report. Coordinates below are the dual first-invariant evaluations in this order; their masks are $1,2,4,8$.

The [twistor and primary comparison](../verification/additional-inputs/cp7_twistor_descent_first_invariant.json) verifies all relation lifts and yields
$$
\Lambda_x(r)=r_4,qquad\Lambda_y(r)=r_2,
\qquad\Lambda_{\rm twistor}(r)=r_2.
$$
The last equality additionally repairs the numerical input of the separate twistor result; the endpoint itself needs the first two equalities.

## 2. The whole first-invariant quotient, not just product classes

Use the [local actual nu-repair construction](../supplements/additional-results/cp4-clutching-and-index/main.pdf#nameddest=result-the-actual-repaired-cp4-implant-realizes-the-missing-fourth-first-invariant) and the [global naturality argument](../supplements/additional-results/cp4-clutching-and-index/main.pdf#nameddest=result-the-actual-repair-forces-the-global-d-two-and-the-first-index-character). The actual maps from the repaired local spectrum $\widetilde P$ to the suspended local representative spectrum and to $B$ have the following cohomological descriptions:
$$
q^*(x^it^ku)=x^it^{k+1}U,qquad
j^*(x^iy^jt^kU_B)=\delta_{j0}x^it^kU
 +\delta_{(i,j,k),(3,2,0)}e_{10}.
$$
The new source operation is $Sq^4(x^3U)=x^4tU+e_{10}$; all positive squares on $e_{10}$ vanish. The extra term in $j^*$ is essential: ordinary restriction to $y=0$ is not this map.

The replay of the actual-module comparison verifies these cohomological maps commute with Steenrod operations, lifts the maps to free resolutions, and checks the decomposable witness relating $R_{52}$ to the local point detector. In covariant first-row coordinates it gives
$$
 q_*(u_K,u_D,u_8)=(e_K,e_D,0),\qquad
 j_*(u_K,u_D,u_8)=(e_1,e_3,e_4).
$$
This notation lists the images of the three respective basis vectors. In bidegree $(3,15)$ the repair, suspended local, and global target dimensions are $3,4,22$. The repair's unique torsion mask 2 maps to the suspended local mask 2 and global mask 64. The full global and repair $h_0$ comparison matrices, including their composite kernels through filtration nine, reproduce the archived data. The even-cell vanishing-line argument in the global naturality proof identifies this isolated torsion globally and locally; higher free towers do not add a hidden torsion target.

The [local differential theorem](../supplements/additional-results/geometric-comparison-methods/main.pdf#nameddest=result-one-nonzero-local-d-two-and-one-actual-first-invariant-line) supplies $d_2(e_K)=T$ and $d_2(e_D)=aT$, where $a=K(r_g)$ for the actual point-nonzero CP4 clutch. The repaired source first row is $h_0$-torsion, so naturality and the nonzero target maps just verified imply $d_2(e_1)=T_B$, $d_2(e_3)=aT_B$. The actual sigma and fixed-path sigma classes have masks 2 and 8 and are permanent. Thus
$$
d_2(r)=(r_1+a r_3)T_B.
$$
The actual repaired implantation, after its fixed-path primary correction, has mask $4+a$. These three actual classes span the kernel, and there is no incoming differential into filtration one. Consequently the actual quotient is
$$
G_{(2)}/\mathcal F^2G_{(2)}=\{r:r_1=a r_3\},
\qquad G=\pi_{13}B.
$$
The use of actual classes and the local differential theorem here is indispensable. A minimal resolution alone does not decide Adams differentials or the existence of maps realizing arbitrary Ext vectors.

The [whole-group filtration theorem](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-the-ordinary-index-factors-through-the-first-adams-invariant) gives $\mathcal I(\mathcal F^2G_{(2)})=0$ for the ordinary index character. Its finite input, that multiplication by $h_0$ from $(1,14)$ to $(2,15)$ is the identity in the specified bases, is reproduced. The remaining argument uses the positive connective-ko transfer lift and strict parity lifting through the integral-unit fibre. On masks 2, 8 and $4+a$, the ordinary index is respectively $1,0,a+1$: these are the geometric sigma calibration, the fixed-path vanishing and the corrected local cone-square comparison. Since they span the actual quotient,
$$
\mathcal I(g)=r_1(g)+r_2(g)+r_3(g).
$$
This character is asserted only on actual classes, not on the unrealized pure mask-one vector.

## 3. Evaluation of the last local coefficient

The [actual diagonal circle-transfer construction](../supplements/additional-results/cp4-clutching-and-index/main.pdf#nameddest=result-an-actual-diagonal-circle-transfer-family-has-zero-cp4-index) supplies an actual point-nonzero clutch, not merely an Ext functional. In that construction the real rank-twelve bundle $H\otimes(V+4)$ is Spin-trivial on CP3: $c_1=6x$, $c_2=18x^2$, and $p_1=c_1^2-2c_2=0$. The reduced circle transfer on $\Sigma\mathbb{CP}^5$ has odd bottom $\nu$; the last change of real clutch contributes a J-image in the $\sigma$ stem, whose composite with $\nu$ vanishes. The construction therefore survives the top attaching change. Its actual cone has corrected Hopf detector zero.

The separate [diagonal Thom inclusion comparison](../supplements/additional-results/geometric-comparison-methods/main.pdf#nameddest=result-the-actual-diagonal-thom-inclusion-identifies-k-and-d) gives $K=D$ by the Adem identities. As the actual point class has $D=1$, it follows that $a=K(r_g)=1$ and the local ordinary index $\iota=K+D=0$. The finite diagonal and representative comparisons have also been replayed; the transfer existence and point calibration remain geometric inputs. No identification with the Atiyah--Rees genus is required.

It follows that
$$
 G_{(2)}/\mathcal F^2G_{(2)}=\{r:r_1=r_3\},\qquad
 \mathcal I(g)=r_2(g)=\Lambda_y(g).
$$
Odd-primary classes contribute nothing to these characters into $\mathbb F_2$.

## 4. The endpoint obstruction

The inherited actual pair torsor has group $G$ and origin the external-sum pair $p_0$. This model must cover all actual rank-six representatives with stable Euler paths: a rank-five representative $A$ would give $A\oplus\mathbb C$ and its section-induced stable Euler path. Thus one cannot avoid the obstruction by changing the representative or by choosing a different Euler path. The origin has primary coordinates $(0,1)$ and ordinary index zero. The [actual affine obstruction and ordinary transfer](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-the-actual-quadratic-band-pin-plus-bordism-and-the-complete-affine-cp7-obstruction) give the variation law. Therefore every actual pair satisfies
$$
(o_x,o_y,I)(p_0+g)=(r_4(g),1+r_2(g),r_2(g)),\qquad
o_y+I=1.
$$
An actual section induces zero primary obstruction and zero ordinary transfer (the section splits the sphere coalgebra); in particular its index is zero. This contradicts the displayed equality. For this nonexistence implication it is unnecessary to assume the converse detection theorem for the full Pin-plus obstruction.

The original [CP6 section construction](../supplements/additional-results/absolute-projective-obstructions/main.pdf#nameddest=result-a-section-in-the-canonical-m-3-absolute-problem) gives a rank-five representative at $d=6$, hence at all smaller $d$ by restriction. Any representative at a larger $d\ge 7$ would restrict to one at $d=7$, which has just been obstructed. This completes the endpoint argument at the stated geometric inputs.

## 5. Reproduction and provenance

Run from the repository root:

```sh
python3 scripts/check_cp7_endpoint.py
```

The [replay driver](../scripts/check_cp7_endpoint.py) constructs the module and relations, recomputes the entire bounded global stem-thirteen report and all its $h_0$ rows, then extracts the torsion from the freshly computed report. It replays the primary/twistor comparison, local nu-repair first row and decomposable witness, the target naturality rows, the representative quotient, the diagonal and U5 restriction maps, the fixed-representative first two rows, and every primitive sigma/nu/eta first-product image. The fixed-path rows are respectively $(8,0)$ and $(12,8,0)$; the four sigma masks are $(0,0,2,8)$. Every mathematical field in the archived reports used for full comparison must agree; only explicitly identified timing and provenance fields are excluded. The driver runs in a temporary directory and writes a fresh input-bound receipt under the ignored build directory. It does not overwrite archived data. It is also invoked by the existing full-certificate suite, not an automated proof of topology.

The [dependency inventory](../verification/dependencies.json) preserves the historical missing digests and binds the new module, new relation table, and newly regenerated twistor output to their own digests. The two reconstructed inputs are not represented as byte-identical recoveries. Seven indexed entries and thirteen missing-reference records no longer have the specified missing-numerical-input dependency. No unrelated deferred calculation is promoted.

The frozen TeX/PDF pairs have not been altered by this erratum: their original conditional notices describe the previous edition, and should be read together with this note. Retaining their byte bindings avoids claiming that a PDF was rebuilt when it was not. The geometric results described as proposed in those manuscripts still require the appropriate mathematical review; the new finite replay closes the numerical gap, not all possible geometric gaps.

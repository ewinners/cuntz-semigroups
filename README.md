# Cuntz semigroups: comparison, classification and geometry

Research manuscripts motivated by Section 16 of Gardella and Perera's survey, together with independent developments in nonregular comparison, dynamics, bivariant theory and geometric realization. December 2026.

The [overview](manuscripts/overview/main.pdf) explains all eleven motivating questions and the precise scope of the answers. The [publication guide](PUBLICATIONS.md) organizes the papers by mathematics; the [result index](RESULT_INDEX.md) locates the complete arguments, including smaller constructions, counterexamples and conditional calculations.

## Principal contributions

The statements below describe the results proved in the linked manuscripts at their stated hypotheses. The collection includes new constructions and extensions, deductions from established theory, and expositions of published results. The [literature and review report](docs/LITERATURE_AND_REVIEW.md) distinguishes these roles.

| Result | Precise scope and manuscript |
|---|---|
| Nuclearity from abstract tensor-product invariants | For any $C^*$-algebra $A$, nuclearity is equivalent to $\mathrm{Cu}(A\otimes_{\max}B)\cong\mathrm{Cu}(A\otimes_{\min}B)$ for every coefficient algebra $B$, even when the isomorphism is not the canonical map. Simple coefficients suffice. The proof permits nonseparable coefficients; a general separable-coefficients-only criterion is not asserted. [Paper](manuscripts/weak-cu-nuclearity/main.pdf) · [LaTeX](manuscripts/weak-cu-nuclearity/main.tex). |
| Sharp projection fibers and corner ranks | For every $\alpha>0$, a constructed simple unital nuclear stably finite monotracial AH algebra has a singleton fiber of $V(A_\alpha)\to K_0(A_\alpha)^+$ above zero and above each represented class of trace $>\alpha$, and a countably infinite fiber above every represented class of trace $0<t\le\alpha$. For a nonzero projection $p\in M_m(A_\alpha)$ with $\lambda=(\mathrm{Tr}_m\otimes\tau)(p)$, the corner $pM_m(A_\alpha)p$, with its normalized trace, has $\mathrm{rc}=\alpha/\lambda$, stable rank $\lceil\alpha/\lambda\rceil+1$, and real rank $\lceil\alpha/\lambda\rceil$. This does not decide membership in the whole low-trace positive cone. [Paper](manuscripts/projection-fibers/main.pdf) · [LaTeX](manuscripts/projection-fibers/main.tex). |
| A simple stably finite failure of weak cancellation | There are projections $p,q,s$ in a simple unital nuclear stably finite AH algebra with $[p]+[s]=[q]+[s]=[1]$ and $[p]\not\le[q]$. The manuscript credits the predecessor's finite-bundle obstruction and proves its persistence in the required inductive system. [Paper](manuscripts/noncancellative-projections/main.pdf) · [LaTeX](manuscripts/noncancellative-projections/main.tex). |
| Finite algebraic comparison | For compact semialgebraic $X$ over the real algebraic numbers and continuous positive matrix fields given by finite algebraic graph descriptions, terminating theoretical procedures decide ordinary Cuntz order and ambient way-below. Dimension and matrix sizes are arbitrary finite inputs; no rank-gap promise is imposed. Closed-flag families satisfy the stated global nesting conditions. This is a proved algorithm, not a claimed general-purpose implementation. [Paper](manuscripts/finite-algebraic-comparison/main.pdf) · [LaTeX](manuscripts/finite-algebraic-comparison/main.tex). |
| Scalar and compact-operator realization | For separable $A$ and a separable $c_0$-sum $B$ of compact-operator algebras, every Cu morphism $\mathrm{Cu}(A)\to\mathrm{Cu}(B)$ is induced by a $*$-homomorphism $A\to B\otimes\mathcal K$, and every element of the abstract Antoine–Perera–Thiel internal hom $[[\mathrm{Cu}(A),\mathrm{Cu}(B)]]$ is induced by a c.p.c. order-zero map $A\to B\otimes\mathcal K$. Realization in $B$ itself is characterized by the endpoint scale bound. No exactness or stable-rank hypothesis on $A$ is needed. [Paper](manuscripts/scalar-targets/main.pdf) · [LaTeX](manuscripts/scalar-targets/main.tex). |
| Prescribed AF data in nonregular Villadsen range | A non-elementary countable simple scaled dimension group and a strictly positive continuous affine comparison profile on its state simplex are realized in the specified cube Villadsen class while retaining the ordered $K_0$ group and $K_1=0$. The construction preserves the given scale. Comparison and uniqueness inputs are credited to Elliott–Niu; the state space of $K_0$ is not identified with the entire trace simplex. [Paper](manuscripts/af-villadsen-range/main.pdf) · [LaTeX](manuscripts/af-villadsen-range/main.tex). |
| The exact group boundary for crossed-product reconstruction | For countable discrete $G$, completed coinvariants recover crossed-product Cu for every separable unital action with strict Rokhlin restrictions to finite subgroups precisely when $G$ is locally finite. Outside this class, one separable unital nuclear coefficient admits continuum many actions with the same marked coefficient Cu action and pairwise nonisomorphic unmarked crossed-product Cu semigroups. Full and reduced completions are treated separately. [Paper](manuscripts/crossed-product-reconstruction/main.pdf) · [LaTeX](manuscripts/crossed-product-reconstruction/main.tex). |
| A fixed AF receiver for analytic $K$-homology | One fixed simple unital AF algebra with a marked Kasparov class receives every even analytic $K$-homology class of every compact metrizable space through embeddings into finite matrix corners; the circle version handles odd classes. The fixed summable spectral-triple construction does not imply that all incoming embeddings are smooth. [Paper](manuscripts/af-fredholm-receiver/main.pdf) · [LaTeX](manuscripts/af-fredholm-receiver/main.tex). |

Other substantial papers treat the full Cuntz semigroup and its dimension for nonregular diagonal limits, weighted embeddings, nonunique Jiang–Su morphisms, factorial positive cones, algebraic $K_1$, classification with the necessary markings, relative Kasparov measurements, magnetic traces, Rokhlin range and marked Hilbert modules. Their statements, proofs and explicitly qualified dependencies are in the [subject guide](PUBLICATIONS.md).

## The eleven motivating questions

Question **16.4 is a published result of Amrutam, Gao, Kunnawalkam Elayavalli and Patchell**, *Inventiones Mathematicae* **242** (2025), 639–657. Its inclusion is explanatory and carries no priority claim. The overview distinguishes a specified-algebra computation, a literal counterexample, a classification extension and a contribution toward a broader theory; it does not call all eleven outcomes eleven new general solution theorems.

| Questions | Route through the mathematics |
|---|---|
| 16.1–16.2 | [Diagonal comparison](manuscripts/diagonal-comparison/main.pdf), [Cu dimension](manuscripts/cu-dimension/main.pdf), [weighted embeddings](manuscripts/weighted-embeddings/main.pdf), and [finite algebraic comparison](manuscripts/finite-algebraic-comparison/main.pdf). |
| 16.3 | [Nonunique Jiang–Su Cuntz morphisms](manuscripts/jiang-su-morphisms/main.pdf), including the coherent exact-root construction. |
| 16.4 | [Overview, published reduced-free-group computation](manuscripts/overview/main.pdf). |
| 16.5–16.6 | [Noncancellation](manuscripts/noncancellative-projections/main.pdf) and [compact cancellation](manuscripts/compact-cancellation/main.pdf), with nonsimple extensions and counterexamples in the notes. |
| 16.7 | [Classification consequences](notes/classification-consequences/main.pdf) and [continuous-trace classification](manuscripts/continuous-trace-classification/main.pdf). |
| 16.8 | [Algebraic $K_1$](manuscripts/algebraic-k1/main.pdf) and [ordinary-map realization](manuscripts/ordinary-map-realization/main.pdf). |
| 16.9 | Literal obstruction for the whole stated class; positive finite-class extensions in [simple classification](manuscripts/simple-classification/main.pdf) and its range and realization companions. |
| 16.10 | [Crossed-product reconstruction](manuscripts/crossed-product-reconstruction/main.pdf) and the dynamics papers in the subject guide. |
| 16.11 | [Scalar targets](manuscripts/scalar-targets/main.pdf), [relative spectral indices](manuscripts/relative-spectral-indices/main.pdf), [finite Kasparov models](manuscripts/finite-kasparov-models/main.pdf), and [marked range modules](manuscripts/marked-range-modules/main.pdf). |

## Proofs, calculations and reproducibility

The [publication preparation report](docs/RELEASE_REVIEW.md) records the implemented corrections, audit coverage, retained and deferred mathematics, and final verification results.

Every publication has editable LaTeX and a compiled PDF. Mathematical references point to complete arguments in this edition or to identified literature. The [dependency and limitation report](docs/MATHEMATICAL_STATUS.md) separates established statements, conditional calculations and unresolved extensions. The [deferred-calculation table](docs/DEFERRED_CALCULATIONS.md) identifies unavailable numerical inputs; a prior computation summary does not replace missing coefficients.

The [build instructions](BUILD.md) cover the complete collection. `python3 scripts/check_publication.py` verifies the catalog, local references, input digests and source/PDF bindings. `python3 scripts/check_certificates.py --full` replays the full physical boundary, symbolic bar identity, actual Adem lift and degree-33 $C_5$ calculation. These finite checks support their documented finite assertions; the geometric and operator-algebraic theorems require the written proofs. [Verification guide](verification/README.md).

## Attribution and AI assistance

Gardella and Perera authored the motivating survey. Their names in the repository title do not imply their authorship, collaboration or endorsement of this collection. Research, adversarial checking, source verification and exposition used AI assistance. The [AI disclosure](AI_ASSISTANCE.md) explains the process and its limits. The manuscripts do not claim external peer review.

Authorship, contributions, affiliations, citation-author metadata and licensing remain subject to explicit approval. No affiliation or open license has been inferred. See [Authorship and rights](AUTHORSHIP_AND_RIGHTS.md).

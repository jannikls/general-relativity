# Sources and priority

The calculation is dated 31 December 2026. No first-discovery or historical priority claim is certified.

## External literature

* J. Leroy, [On the Robinson, Schild, and Strauss solution of the Einstein-Maxwell equations](https://doi.org/10.1007/BF00762134), Gen. Relativ. Gravit. 11 (1979), 245–251, treats subclasses of the Robinson–Schild–Strauss family. The explicit line element used here was read from the printed page of [Stephani et al., equation 30.37, pp. 462–463](https://strangebeautiful.com/other-texts/stephani-et-exact-solns-efe.pdf#page=493). The authors already give the type II classification, double alignment and flat neutral counterpart of (30.37). Equation (30.36) is a distinct D example. This package supplies a direct tensor calculation and a flat chart. The original paper's full text was not used. There is also a distinct [1978 paper](https://www.persee.fr/doc/barb_0001-4141_1978_num_64_1_58358).
* [Edgar, García-Parrado and Martín-García](https://arxiv.org/abs/0812.1232) give vacuum D GHP tables. The brackets and background Bianchi equations used here follow their conventions. The algebra of these tables predates this work.
* The literature also uses different double-copy definitions. For example [Easson, Manton and Svesko](https://arxiv.org/abs/2210.16339) discuss Einstein–Maxwell sources and flat-background gauge fields. Neither a charged metric nor a decomposition allowing multiple terms tests the exact vacuum statement here.
* The search was targeted. It does not establish novelty over the older literature on aligned fields, Maxwellian structures or curvature classification. No journal review or independent proof verification is implied.

## Nearby double-copy results

* [Luna et al.](https://arxiv.org/abs/1810.08183) treat vacuum D. [Godazgar et al.](https://arxiv.org/abs/2010.02925) give the curved null square for vacuum N. [Zhao, Mao and Wu](https://arxiv.org/abs/2411.04774) address curved D explicitly. The [asymptotic construction](https://arxiv.org/abs/2109.07866) has a different domain of validity.
* [White](https://arxiv.org/abs/2012.02479) and [Chacón, Nagy and White](https://arxiv.org/abs/2103.16441) develop twistor constructions, including linearized I and II examples in the latter. [Kent and Zimmerman](https://arxiv.org/pdf/2505.03887#page=5) give a three-term type I Kasner formula. A single product is essential here.
* [Chawla, Fransen and Keeler](https://arxiv.org/abs/2406.14601) study Kerr Penrose limits. Their [null Fermi expansion](https://arxiv.org/abs/2504.07224) discusses generic obstructions in a different expansion. [Keeler and Monga](https://arxiv.org/abs/2404.03195) and [Wang, Zhang and Zhang](https://arxiv.org/abs/2611.30242) treat perturbative type II fluid geometries. The latter uses a fixed flat Rindler background.
* [Easson, Manton and Svesko](https://arxiv.org/abs/2110.02293) allow sources. [Armstrong-Williams and White](https://arxiv.org/abs/2303.04631) study a supergravity extension. These theories have additional fields or source terms.

## Technical antecedents

Earlier work by the author on algebraically special vacua and obstruction tests supplied the mean-form method, the organization of the Schwarzschild rank calculation and numerical utilities. The scripts lin.py, lin3.py and fr.py retain the original background tables, candidate generator and rational arithmetic routines. The present Kerr calculation checks the candidate in the full system and also solves that system independently. The analysis of the opposite-null pair and separate results for orthogonally transitive metrics are outside the scope of this distribution.

The manuscript gives full references, including the Rainich, Papapetrou and congruence applications of Ferrando and Sáez. The source manifest receipts are in results/provenance.txt.

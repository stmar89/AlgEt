# AlgEt

Description
--

A package for Magma to make computation with étale algebras.
An étale algebra is described by a direct product of number fields.
This guarantees that every operation on elements is very fast.

For the theory on which this code is based, see the `References` section at the bottom.

Please send comments and bug reports to `stefano.marseglia89@gmail.com`.

Details
--

We introduce new types `AlgEtQ`, `AlgEtQElt`, `AlgEtQOrd` and `AlgEtQIdl` which correspond to étale algebras over the rationals, their elements, orders and ideals, respectively.
We also introduce the types `AlgEtQWECM` and `AlgEtQWECMElt` for the abstract representation of the weak equivalence class monoid of an order and its classes, `AlgEtQICM` and `AlgEtQICMElt` for the abstract representation of the ideal class monoid of an order and its classes, and `AlgEtQCMType` for the CM-types of CM-étale algebras.
We have functionalities to compute isomorphism classes of invertible and non-invertible ideals for orders.
For an introduction to the underlying theory, complete descriptions of the intrinsics and examples, we refer to the [`User Manual for AlgEtQ`](https://github.com/stmar89/AlgEt/blob/main/doc/UserManualAlgEtQ.md).
To use them, use the magma command `AttachSpec("spec")`, after opening magma in the folder where you have downloaded the repo.

We also introduce the type `AlgEtQMod`, for modules over `AlgEtQ`.
For complete descriptions and more details we refer to the [`List of commands for AlgEtQMod`](https://github.com/stmar89/AlgEt/blob/main/doc/ListOfCommandsAlgEtQMod.md)
To use them, use the magma command `AttachSpec("specMod")`, after opening magma in the folder where you have downloaded the repo. AlgEtQMod uses AlgEtQ and AlgEtQMtrx, so attach `spec` and `specMtrx` as well: `AttachSpec("spec"); AttachSpec("specMtrx"); AttachSpec("specMod");`.

We also introduce the type `AlgEtQMtrx`, for matrices over `AlgEtQ`.
For complete descriptions and more details we refer to the [`List of commands for AlgEtQMtrx`](https://github.com/stmar89/AlgEt/blob/main/doc/ListOfCommandsAlgEtQMtrx.md)
To use them, use the magma commands `AttachSpec("spec"); AttachSpec("specMtrx");` (AlgEtQMtrx uses AlgEtQ, so `spec` is attached first), after opening magma in the folder where you have downloaded the repo.

Magma (since version 2.30) includes an earlier version of AlgEtQ, based on v1.0.2. To use the version of this repository, attach the spec files as described above: the attached intrinsics take the place of the ones with the same signature which come with Magma.

Functionalities for p-adic étale algebras, including how to build completion at rational primes, are developed by Casper Putz. Available [`here`](https://github.com/CPutz/etale-algebra-family).

In the folder [`examples`](https://github.com/stmar89/AlgEt/blob/main/examples), you will find files containing the code to reproduce the examples from the papers in the references below, which should be of help to get a quick start on the functionalities.

<!---
In the file [`examples.txt`](https://github.com/stmar89/PolsAbVarFpCanLift/blob/main/doc/examples.txt) there is the code to see how to use the main functions of the package.
-->

Changelog
--
- v1.1.0 : TODO. Only the highlights are listed here: the complete list of changes is in [`CHANGELOG_v1.1.0.md`](https://github.com/stmar89/AlgEt/blob/main/CHANGELOG_v1.1.0.md).
  - New functionalities:
    - New `Hash` intrinsics for elements, orders, ideals, classes of the abstract monoids, modules and matrices. Sets, indexed sets and associative arrays of these objects are now much faster.
    - Orders and ideals can be created from integer matrices (`Order(A,M,d)`, `Ideal(S,M,d)`), and they return their $\mathbb{Z}$-bases as integer matrices (`ZBasisMatrix`, `InclusionMatrix`, `RepresentationMatrix`).
    - Primes of non-maximal orders without the maximal order: `PrimesAboveRationalPrime(S,p)`, `PrimeBelow(S,P)`. `Valuation` and `RamificationIndex` accept the invertible primes of any order, and `InertiaDegree` any prime.
    - `IsWeakEquivalent` and `IsWeaklyEquivalent` now also return the colon ideals $(I:J)$ and $(J:I)$, when $I$ and $J$ are weakly equivalent.
    - Totally real and totally positive elements and units are defined in every étale algebra over $\mathbb{Q}$, with exact tests. New `IsTotallyReal(A)` and `IsCMEtaleAlgebra(A)`.
    - `ResidueRingUnits(S,I)` accepts every integral ideal $I$ with $I = S\cap I\mathcal{O}$, where $\mathcal{O}$ is the maximal order (for example, a prime of $S$), and not only the ideals of $\mathcal{O}$ contained in $S$.
    - In total, 38 new intrinsic signatures and 6 new optional parameters. No public intrinsic was removed or renamed.
  - Changed behaviour:
    - The output of `OverOrders`, `FindOverOrders` and `OverOrdersAtPrime` is now sorted by increasing index $[S:R]$, with ties broken using `myHash`: $R$ is the first entry and the maximal order is the last one. The numbering of the vertices of `GraphOverOrders` changes accordingly.
    - Outputs which involve a choice (representatives of classes, generators, short elements, the order of some lists) can be different from the ones of v1.0.2, and equally valid. Several of them no longer depend on Magma's random state.
    - New checks of the input raise an error where v1.0.2 returned a wrong output without an error: for example `ModuleFromDirectSum` with maps which are not linear, the discrete logarithm of `PicardGroup(S)` applied to an ideal of another order, `Ideal(S,gens)` with generators which do not span a lattice of full rank.
    - The error messages are reworded in one style. `IsProductOfIdeals` no longer requires the order of the ideal to be its multiplicator ring.
    - Results which depend on GRH: one computed under GRH is no longer returned to a call without GRH.
    - `ChangePrecision(PHI,prec)` of a CM-type returns a new CM-type and no longer modifies `PHI`.
  - Timing improvements:
    - Each of the 75 timing tests (`dev/timing_tests`) which finish with both versions is faster with v1.1.0: the median speed-up per test is 25, and the total time is 320 times smaller (918174 s against 2872 s; 41 times without the two longest tests). 11 more tests finish with v1.1.0 in less than 4 minutes, but not with v1.0.2 (stopped after more than 9 days, out of memory, a crash of Magma, or the bug of `GraphOverOrders`).
    - Large speed-ups for `PicardGroup`, the arithmetic of ideals, `OverOrders` and `GraphOverOrders`, `WKICM`, `ICM`, `IsPrincipal` and `UnitGroup` of non-maximal orders, `IntermediateIdeals`, `IdealsOfIndex`, primes and factorizations. Orders, ideals and modules now work with integer matrices, and the primes, the singular primes and the overorders of an order are computed without the maximal order.
  - Bug fixes:
    - About 40 bugs fixed. Among the ones which gave a wrong output: `IdealsOfIndex` could miss ideals, `Quotient` of ideals could return a wrong map after `ZBasisLLL`, `GraphOverOrders` could miss edges, `PlacesAboveRationalPrime` could return the primes above another prime, `subset` of modules over different orders could be wrong.
  - Reorganization:
    - Licence: the package is now distributed under the MIT licence (file `LICENSE` and headers of all the source files). Before, the file `LICENSE` named the CC BY 4.0 licence.
    - The folder `AlgEtNF`, an old implementation of étale algebras over number fields, is removed. An étale algebra over a number field can be converted into one over $\mathbb{Q}$ by using absolute number fields, and then AlgEtQ applies.
  - Documentation:
    - The manual is reordered and regenerated from the current code, with precise citations of the papers in the texts of the chapters.
  - Tests:
    - The fast tests are split by source file and run in parallel with `make all`, also for AlgEtQMod and AlgEtQMtrx. New timing tests in `dev/timing_tests`.
  - Many of the changes in this version were developed with the assistance of Claude (Anthropic).
- v1.0.0 : October 14, 2025 - version submitted for inclusion in Magma.
- v1.0.1 : June 5, 2026.
  - Bugfixes:
    - Added missing declaration of the attribute `PlacesAboveRationalPrime` for `AlgEtQ`.
    - Implemented workaround in `AbsoluteCoordinates` by using `Eltseq` instead of `Flat` to avoid memory leak (which will probably be fixed in the near future).
  - Breaking changes and additional functionalities:
    - The intrinsic `EtaleAlgebra` now can take as input polynomials with rational or integral coefficients.
    - The precision parameter for various intrinsics is now consistently called `Precision`.
    - Privatized internal intrinsics to compute intermediate ideals with underscore prefix (`_MinimalIntermediateIdeals`, etc.).
    - New public `IntermediateIdeals` intrinsic with boolean parameters `Maximal`, `Minimal`, `PrescribedMultiplicatorRing` returning only maximal, minimal and filtered by multiplicator ring intermediate ideals.
    - The intrinsic `Map` to access the representatives of the abstract representations of the ICM and the weak equivalence class monoid is now called `RepresentativeMap`.
- v1.0.2 : October 22, 2026.
  - Bugfix:
    - A bug occurring while multiplying or taking powers of elements of `AlgEtQICM` has been fixed.

References
--

The keys in bold are the ones used in the comments of the code.

**[HPP]** Florian Hess, Sebastian Pauli, Michael E. Pohst,<br>
*Computing the multiplicative group of residue class rings*,<br>
Math. Comp. 72 (2003), no. 243, 1531-1548. [`DOI`](https://doi.org/10.1090/S0025-5718-03-01474-1)

**[KP]** Jürgen Klüners, Sebastian Pauli,<br>
*Computing residue class rings and Picard groups of orders*,<br>
J. Algebra 292 (2005), 47-64. [`DOI`](https://doi.org/10.1016/j.jalgebra.2005.04.013)

**[HS]** Tommy Hofmann, Carlo Sircana,<br>
*On the computation of overorders*,<br>
Int. J. Number Theory 16 (2020), no. 4, 857-879. [`DOI`](https://doi.org/10.1142/S179304212050044X) [`arXiv`](https://arxiv.org/abs/1909.10860)

**[ICM]** Stefano Marseglia,<br>
*Computing the ideal class monoid of an order*,<br>
J. Lond. Math. Soc. (2) 101 (2020), no. 3, 984-1007. [`DOI`](https://doi.org/10.1112/jlms.12294) [`arXiv`](https://arxiv.org/abs/1805.09671)

**[CM]** Stefano Marseglia,<br>
*Cohen-Macaulay type of orders, generators and ideal classes*,<br>
J. Algebra 658 (2024), 247-276. [`DOI`](https://doi.org/10.1016/j.jalgebra.2024.05.051) [`arXiv`](https://arxiv.org/abs/2206.03758)

**[Mod]** Stefano Marseglia,<br>
*Modules over orders, conjugacy classes of integral matrices, and abelian varieties over finite fields*,<br>
Res. Number Theory 11 (2025), no. 1, paper no. 27. Part of the proceedings of the Sixteenth Algorithmic Number Theory Symposium (ANTS XVI). [`DOI`](https://doi.org/10.1007/s40993-024-00584-9) [`arXiv`](https://arxiv.org/abs/2208.05409)

**[Loc]** Stefano Marseglia,<br>
*Local isomorphism classes of fractional ideals of orders in étale algebras*,<br>
J. Algebra 673 (2025), 77-102. [`DOI`](https://doi.org/10.1016/j.jalgebra.2025.02.030) [`arXiv`](https://arxiv.org/abs/2311.18571)

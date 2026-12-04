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

Functionalities for p-adic étale algebras, including how to build completion at rational primes, are developed by Casper Putz. Available [`here`](https://github.com/CPutz/etale-algebra-family).

In the folder [`examples`](https://github.com/stmar89/AlgEt/blob/main/examples), you will find files containing the code to reproduce the examples from the papers in the references below, which should be of help to get a quick start on the functionalities.

<!---
In the file [`examples.txt`](https://github.com/stmar89/PolsAbVarFpCanLift/blob/main/doc/examples.txt) there is the code to see how to use the main functions of the package.
-->

Changelog
--
- v1.0.0 : October 14, 2025 - version submitted for inclusion in Magma.
- v1.0.1 : June 5, 2026.
  - Bugfixes:
    - Added missing declaration of the attribute `PlacesAboveRationalPrime` for `AlgEtQ`.
    - Implemented workaround in `AbsoluteCoordinates` by using `Eltseq` instead of `Flat` to avoid memory leak (which will probably be fixed in the near future).
  - Breaking changes and additional functionalities:
    - The intrinsic `EtaleAlgebra` now can take as input polynomials with rational or integral coefficients.
    - The precision parameter for various intrinsics is now consistently called `Precision`.
    - Privatized internal intrinsics to compute intermediate ideal with underscore prefix (`_MinimalIntermediateIdeals`, etc.).
    - New public `IntermediateIdeals` intrinsic with boolean parameters `Maximal`, `Minimal`, `PrescribedMultiplicatorRing` returning only maximal, minimal and filtered by multiplicator ring intermediate ideals.
    - The intrinsic `Map` to acess the representatives of the abstract representations of the ICM and the weak equivalence class monoid is now called `RepresentativeMap`.
- v1.0.2 : October 22, 2026.
  - Bugfix:
    - A bug occurring while multiplying or taking powers of elements of `AlgEtQICM` has been fixed.  
- v1.0.3 : November 6, 2026.
  - New functionalities:
    - New `Hash` intrinsics for `AlgEtQElt`, `AlgEtQOrd` and `AlgEtQIdl`. Sets, indexed sets and associative arrays of elements, orders and fractional ideals are now much faster, since Magma only compares with `eq` the objects with the same hash value. For orders and ideals the hash value is computed from the sequence returned by `myHash`.
    - `IsWeakEquivalent` and `IsWeaklyEquivalent` now also return the colon ideals $(I:J)$ and $(J:I)$, over the common multiplicator ring, when $I$ and $J$ are weakly equivalent. `IsIsomorphic` uses them instead of recomputing them.
    - `MinimalOverOrdersAtPrime` has a new vararg `CheckIsKnownOrder` (default `true`). If set to `false`, the output is not checked against the known orders of the algebra and it is not stored in the attribute `MinimalOverOrders`.
  - Breaking changes:
    - The output of `OverOrders`, `FindOverOrders` and `OverOrdersAtPrime` is now sorted by increasing index $[S:R]$, with ties broken using `myHash`. In particular, $R$ is the first entry and the maximal order is the last one, and the output no longer depends on the order in which the overorders are found. The numbering of the vertices of `GraphOverOrders` follows the new order.
  - Faster algorithms:
    - `WKICM_bar`, and hence `WKICM`, `WeakEquivalenceClassMonoidAbstract`, `ICM` and `IdealClassMonoidAbstract`: new search for the weak equivalence classes at a singular prime $P$. Generators of the unit group of $(P:P)/P$ are computed directly, the conditions on the multiplicator ring and on the extension to $(P:P)$ are tested with linear algebra over the residue field, and only one subspace per orbit under the units is explored.
    - `MinimalOverOrdersAtPrime`, and hence `MinimalOverOrders`, `OverOrders` and `GraphOverOrders`: whether a subspace of $(P:P)/R$ comes from an order is tested with linear algebra over the residue field, before creating any order. Non-minimal candidates are discarded without comparing orders.
    - `PicardGroup`: the representatives of the classes and the discrete logarithm map now use `SmallRepresentative` on the intermediate ideals, which keeps the $\mathbb{Z}$-bases small.
    - `ZBasisLLL`: if the Hermite normal form of the basis has smaller entries than the basis itself, the LLL algorithm is applied to the Hermite normal form. This makes `SmallRepresentative` much faster on ideals with large $\mathbb{Z}$-bases.
    - `SmallRepresentative` reuses the inverse of the ideal, if already known.
    - `ColonIdeal` only uses the generators of the second ideal instead of a full $\mathbb{Z}$-basis.
    - Faster creation of elements from absolute coordinates, and faster removal of repeated generators when creating ideals.
  - Bugfix:
    - `ShortElement` now picks the element whose norm has the smallest absolute value. Before, it picked the one with the smallest norm, which could be negative and large in absolute value.
  - Documentation and tests:
    - User manual updated accordingly, and a few typos fixed.
    - New fast tests (hashing, `ZBasisLLL`, `IsWeakEquivalent`) and new timing tests (`SmallRepresentative`, `ZBasisLLL`). The tests in the source files now attach `../spec` and consistently use `SetAssertions(2)`; the generated fast tests reset the assertion level in each block. Fixed the example command in `generate_tests.m`.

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

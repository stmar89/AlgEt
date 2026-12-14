/////////////////////////////////////////////////////
// MIT License
//
// Copyright (c) 2022–2026 Stefano Marseglia
// stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
// Original code available at https://github.com/stmar89/AlgEt
//
// Permission is hereby granted, free of charge, to any person obtaining a copy
// of this software and associated documentation files (the "Software"), to deal
// in the Software without restriction, including without limitation the rights
// to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
// copies of the Software, and to permit persons to whom the Software is
// furnished to do so, subject to the following conditions:
//
// The above copyright notice and this permission notice shall be included in all
// copies or substantial portions of the Software.
//
// THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
// OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
// SOFTWARE.
/////////////////////////////////////////////////////



freeze;

declare verbose AlgEtQIdl, 3;

declare type AlgEtQIdl;

declare attributes AlgEtQIdl : Index, //stores the index
                              Order, // order of definition. it might be smaller than the
                                     // multiplicator ring
                              Algebra,
                              MultiplicatorRing,
                              Generators,
                              ZBasis, // the working Z-basis, a record of format zbasis_fmt
                                      // (Lattices.m)
                              CanonicalZBasis, // the LLL reduction of the HNF, a record of format
                                               // zbasis_fmt: see ZBasisLLLFromHNF
                              KnownPowers, // an associative array storing the known powers of an
                                           // ideal
                              IsPrime,
                              IsInvertible,
                              Inverse,
                              InverseData, // a pair <a,C> such that the inverse of the ideal is
                                           // a^-1*C, written by SmallRepresentative, which knows a
                                           // and C = (R:I) for free: Inverse forms a^-1*C only
                                           // when it is asked for (a^-1 can be costly)
                              IsIntegral,
                              MinimalInteger,
                              PrimesAbove,
                              Factorization,
                              IsProductOfIdeals,
                              TraceDualIdeal,
                              ColonIdealOfOrder, // the ideal (O:I), where O = Order(I): see
                                                 // ColonIdeal(O,I)
                              Hash, // the sequence returned by myHash
                              HashValue, // the integer returned by Hash
                              ExtensionToMaximalOrder, // the ideal O!!I, where O is the maximal
                                                       // order: see ExtendToMaximalOrder
                              ExtensionToMultiplicatorRing; // the ideal S!!I, where S is
                                                            // MultiplicatorRing(I): see
                                                            // ExtendToMultiplicatorRing

import "Lattices.m" : crZQ, hnf, MatrixAtoQ, MatrixQtoA, meet_hnf, inclusion_matrix,
                      lattice_hnf, hash_from_hnf, all_in, zb_from_seq, zb_from_dM,
                      zb_from_hnf, zb_seq, zb_dM, replace_zbasis_if_smaller, sum_of_lattices_hnf,
                      representation_matrix, products_hnf, int_matrix, hnf_of, copy_attributes,
                      lattice_invariants, ideal_lattice_invariants, inclusion_matrix_int,
                      int_rep_matrices, colon_dM, min_multiple_in;
import "ShortEltSmallRep.m" : next_short_non_zero_divisor;
import "Ord.m" : create_order;
import "ComplexConj.m" : conjugates;

///# Ideals of orders in étale algebras over $\mathbb{Q}$
/// Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$.
/// A `fractional ideal` over $R$, or fractional $R$-ideal, is a sub-$R$-module of $A$ whose underlying additive group is free of rank equal to the absolute dimension of $A$.
/// A fractional $R$-ideal is said to be `integral` if $I\subseteq R$.
/// Note that every overorder of $R$ is a fractional $R$-ideal.
///
/// In MAGMA, fractional ideals have type `AlgEtQIdl`. Elements will always be considered as elements of the algebra.

///## Creation
/// Whenever we create a fractional ideal, we populate the attribute `Generators` or the attribute `ZBasis`, or both.
/// The stored $\mathbb{Z}$-basis of a new fractional ideal (the working one, see `ZBasis`) is not LLL-reduced at its creation, unlike the one of an order. It is the given $\mathbb{Z}$-basis, for `Ideal` of a square matrix with `ZSpan:=true`; or the Hermite normal form of the lattice, for `Ideal` of a matrix in the other cases and for `Ideal` of more generators than the dimension of the algebra; otherwise it is computed from the generators when it is first needed (the products of the generators with the $\mathbb{Z}$-basis of the order, in Hermite normal form if there are at least two generators). The ideals computed by the other intrinsics (sums, products, colon ideals, ...) store the $\mathbb{Z}$-basis which they compute. The intrinsic `ZBasisLLL` replaces the stored $\mathbb{Z}$-basis by an LLL-reduced one, and it is also replaced when a smaller $\mathbb{Z}$-basis of the same lattice becomes known, for example the Hermite normal form computed for the hash: see `ReplaceZBasis`.

///hide-all
intrinsic Print(I::AlgEtQIdl)
{Prints the ideal.}
  printf"Ideal of %o", Order(I);
end intrinsic;

num_gens:=function(I)
// The number of generators of the ideal I, without creating them: an ideal created from an HNF has
// no generators stored, they are its working Z-basis, whose elements are created only when they are
// asked for (see ideal_from_hnf and Generators).
    return assigned I`Generators select #I`Generators else AbsoluteDimension(Algebra(I));
end function;

is_ideal_of:=function(I, S)
// Whether the fractional ideal I is an ideal of the order S, that is, Order(I) eq S: the
// intrinsics check their ideal arguments with it. Order(I) is usually S itself: then only
// IsIdentical. The algebras are compared before eq, since eq of orders of different algebras
// raises its own error, which would hide the message of the caller.
    T:=Order(I);
    return IsIdentical(T,S) or (IsIdentical(Algebra(T),Algebra(S)) and T eq S);
end function;

//----------
// The creation of ideals
//----------
// Every fractional ideal is created by create_ideal, which has the only New(AlgEtQIdl) of the
// packages. The other functions of this section are its named forms: they prepare the generators or
// the lattice, and say which attributes pass from another ideal. The intrinsics call these
// functions; the other files create ideals with the intrinsics (e.g. Ideal(S,M,d) from an integer
// matrix), except for the complex conjugate of an ideal (conjugate_ideal, see ComplexConj.m).

distinct:=function(gens)
// The elements of gens without the repeated ones, in the same order. It uses the Hash intrinsic of
// AlgEtQElt, which is not cheap for each new element. An indexed set keeps the order of
// the generators: changing it can make the HNFs computed later slower.
    return IndexedSetToSequence({@ g : g in gens @});
end function;

create_ideal:=function(S : gens:=[], Z:=false, hash:=[])
// The new fractional S-ideal with the given data, which are not checked. At least one of gens and
// Z must be given:
// - gens: generators of the ideal over S, distinct and at most dim of them. If it is empty, no
//   generators are stored: they are the working Z-basis, whose elements are created only when they
//   are asked for (see num_gens and Generators);
// - Z: a record of format zbasis_fmt (see Lattices.m) with a Z-basis of the ideal, which becomes
//   its working Z-basis;
// - hash: the hash of the lattice of the ideal (see hash_from_hnf); it is used only together with
//   Z, since an ideal with a hash has a Z-basis (see ZBasis).
// These are all the attributes that a new ideal has:
// - Algebra, Order, and KnownPowers (empty);
// - Generators, ZBasis and Hash, if given;
// - IsInvertible (true) and MultiplicatorRing (S), if S is known to be maximal or the ideal has one
//   generator (see num_gens).
// The attributes that depend only on the lattice are copied from an object with the same lattice
// by copy_attributes (see lattice_invariants in Lattices.m). Every other attribute is set by the
// caller, which knows why it holds.
// This function runs for every new ideal, and New itself is cheap: the tests are the cheapest ones
// (IsEmpty, Type) and attributes are read directly, where an intrinsic would cost more than New
// (an intrinsic call such as AbsoluteDimension(A) or IsMaximal(S) costs more than writing an
// attribute).
    A:=S`Algebra;
    has_Z:=Type(Z) eq Rec;
    I:=New(AlgEtQIdl);
    I`Algebra:=A;
    I`Order:=S;
    I`KnownPowers:=AssociativeArray();
    if IsEmpty(gens) then
        assert has_Z;
        n:=0;
    else
        n:=#gens;
        I`Generators:=gens;
    end if;
    if has_Z then
        I`ZBasis:=Z;
        if not IsEmpty(hash) then
            I`Hash:=hash;
        end if;
    end if;
    // One generator: a stored one or, in dimension 1, the Z-basis (as num_gens(I) eq 1). The
    // dimension is read from its attribute, which is assigned since the first order of A was
    // created (see create_order in Ord.m).
    if (assigned S`IsMaximal and S`IsMaximal) or n eq 1 or (n eq 0 and A`AbsoluteDimension eq 1) then
        I`IsInvertible:=true;
        I`MultiplicatorRing:=S;
    end if;
    return I;
end function;

ideal_from_hnf:=function(S,H,d)
// The fractional S-ideal whose lattice has HNF H (with d as in lattice_hnf), with its hash and its
// working Z-basis, the HNF basis, as generators.
// The generators are not stored: Generators returns the working Z-basis, whose elements are created
// only then, as for the orders (see Generators in Ord.m). Creating them from (1/d)*H (MatrixQtoA)
// can cost more than the HNF, and the callers often need only the integer matrix of the Z-basis
// (sums, products, intersections, inclusions, hashes) or replace the generators
// (SmallRepresentative, TwoGeneratingSet): this makes several computations noticeably faster
// (e.g. of the ideal class monoid). The working Z-basis is replaced only by
// replace_zbasis_if_smaller, which replaced also the stored generators (at least dim of them):
// so Generators returns the same elements as when they were stored here. See num_gens for the
// number of generators.
    Z,hash:=zb_from_hnf(Algebra(S),H,d);
    return create_ideal(S : Z:=Z, hash:=hash);
end function;

zspan_is_ideal:=function(S,M,d)
// Whether the lattice spanned by the rows of (1/d)*M, for an integer matrix M whose rows span a
// lattice of full rank and an integer d>0, is an S-module: whether the products of the rows with
// ZBasis(S) span it again (they span a lattice which contains it, since 1 is in S). For the checks
// at assertion level 2 of Ideal(S,M,d : ZSpan).
    H,e:=products_hnf(M,S : A:=S`Algebra, dg:=d);
    return hash_from_hnf(H,e) eq hash_from_hnf(hnf(M),d);
end function;

CreateAlgEtQIdl:=function(S,gens : ZSpan:=false)
// The fractional S-ideal generated by gens, elements of the algebra of S, which are not checked
// (see Ideal).
// The ZBasis is computed only if there are more generators than the dimension of the algebra, or if
// ZSpan is true. If ZSpan is true then the elements of gens are assumed to generate the ideal also
// as a Z-module: the ZBasis is computed from them, without multiplying them by ZBasis(S).
// When the ZBasis is computed here, the generators are the HNF basis, created only when they are
// asked for: see ideal_from_hnf.
    if ZSpan then
        // The repeated generators are not removed: the generators are replaced by the HNF basis,
        // which repeated elements do not change (the same H and d), and hashing them costs more
        // than the repeated rows cost in the HNF.
        H,d:=lattice_hnf(gens);
        return ideal_from_hnf(S,H,d);
    end if;
    gens:=distinct(gens);
    if #gens gt S`Algebra`AbsoluteDimension then // read from the attributes, as in create_ideal
        vprint AlgEtQIdl,3: "CreateAlgEtQIdl: too many gens";
        // the HNF of the products of gens with ZBasis(S), from integer matrices (see
        // products_hnf)
        H,d:=products_hnf(gens,S : Exact:=true);
        return ideal_from_hnf(S,H,d);
    end if;
    return create_ideal(S : gens:=gens);
end function;

ideal_multiple:=function(I,gens : Z:=false)
// The fractional ideal a*I, for a non-zero-divisor a, from its generators gens (a times the
// generators of I; or none, see create_ideal) and, if it is known, the record Z of a Z-basis of
// a*I (e.g. a*ZBasis(I)). The multiplication by a is an isomorphism of Order(I)-modules: a*I has
// the multiplicator ring of I, and is invertible if and only if I is, when they are known.
    aI:=create_ideal(Order(I) : gens:=gens, Z:=Z);
    copy_attributes(aI,I,[ "MultiplicatorRing", "IsInvertible" ]);
    return aI;
end function;

conjugate_ideal:=function(I,Ob)
// The complex conjugate of the fractional ideal I, in an étale algebra with complex conjugation
// (see HasComplexConjugate), as a fractional ideal over Ob, the complex conjugate of the order of
// I (see conjugate_order in Ord.m). See the intrinsics IsConjugateStable and ComplexConjugate in
// ComplexConj.m, which call this function.
// Complex conjugation is a ring automorphism of the algebra: the conjugates of generators of I
// generate the conjugate ideal over Ob, and the conjugates of a Z-basis of I are a Z-basis of it.
// So the conjugate ideal gets the conjugates of what I has: of its stored generators, if any, and
// of its working Z-basis, if it is known. With the Z-basis, its HNF is computed, for the hash:
// the ideal is compared with I when the order is conjugate stable, and with the hash known the
// working Z-basis stays the conjugate one (myHash would replace it by the HNF, if this is
// smaller). The Z-basis is not marked as LLL-reduced when the one of I is: complex conjugation is
// not an isometry of the absolute coordinates.
    gens:=assigned I`Generators select conjugates(I`Generators) else [];
    if not assigned I`ZBasis then
        return create_ideal(Ob : gens:=gens);
    end if;
    zb:=conjugates(ZBasis(I));
    H,d:=lattice_hnf(zb);
    return create_ideal(Ob : gens:=gens, Z:=zb_from_seq(Algebra(I),zb), hash:=hash_from_hnf(H,d));
end function;
///hide-none

/// Given an order $S$ in an étale algebra and a sequence `gens` of elements coercible in the algebra, returns the fractional $S$-ideal generated by `gens`.
intrinsic Ideal(S::AlgEtQOrd, gens::SeqEnum) -> AlgEtQIdl
{Given an order S in an étale algebra and a sequence gens of elements coercible in the algebra, returns the fractional S-ideal generated by gens.}
    require #gens gt 0 : "The sequence gens must not be empty.";
    A:=Algebra(S);
    gensA:=[];
    for g in gens do
        bool,gA:=IsCoercible(A,g);
        require bool : "The generators must lie in the algebra of S.";
        Append(~gensA,gA);
    end for;
    // S*gens has full rank if and only if in every component some generator is not zero
    require forall{ i : i in [1..#Components(A)] | exists{ g : g in gensA | not IsZero(Components(g)[i]) } } : "The generators must span a lattice of full rank.";
    id:=CreateAlgEtQIdl(S,gensA); // it removes the repeated generators
    if num_gens(id) eq 1 then
        // The single generator is not a zero-divisor: by the check above it is not zero in any
        // component. So the ideal is S*g, whose multiplicator ring is S.
        id`MultiplicatorRing:=S;
    end if;
    return id;
end intrinsic;

/// Given an order $S$ in an étale algebra $A$, an integer matrix $M$ with as many columns as the absolute dimension of $A$, and a positive integer $d$, returns the fractional $S$-ideal generated by the elements whose absolute coordinates are the rows of $\frac{1}{d}M$, which must span a lattice of full rank over $S$. With `ZSpan:=true` (default false) the rows are assumed to span the ideal already over $\mathbb{Z}$, that is, their $\mathbb{Z}$-span is assumed to be an $S$-module (and, for a square $M$, to have full rank), which is not verified (except at assertion level 2). Then, if $M$ is square, the rows of $\frac{1}{d}M$ are kept as the stored $\mathbb{Z}$-basis (so `ZBasisMatrix` gives back $M$, divided by the greatest common divisor of $d$ and of the entries of $M$); otherwise (for a longer $M$, or without `ZSpan`) the stored $\mathbb{Z}$-basis is the Hermite normal form of the lattice of the ideal. The parameters `HNF`, `LLL` and `Canonical` (default false) describe a square $M$ with `ZSpan:=true`, and are not verified: with `HNF:=true`, $M$ is in Hermite normal form (as returned by `HermiteForm`), and the hash of the ideal is read from it; with `LLL:=true`, its rows are LLL-reduced, and `ZBasisLLL` does not reduce them again; with `Canonical:=true`, the rows of $\frac{1}{d}M$ are the $\mathbb{Z}$-basis returned by `ZBasisLLLFromHNF`, the LLL reduction of the Hermite normal form (this implies `LLL:=true`). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of ideals is silently wrong. The generators of the ideal are its $\mathbb{Z}$-basis.
intrinsic Ideal(S::AlgEtQOrd, M::Mtrx, d::RngIntElt : ZSpan:=false, HNF:=false, LLL:=false, Canonical:=false) -> AlgEtQIdl
{Given an order S in an étale algebra A, an integer matrix M with as many columns as the absolute dimension of A, and a positive integer d, returns the fractional S-ideal generated by the elements whose absolute coordinates are the rows of (1/d)*M, which must span a lattice of full rank over S. With ZSpan:=true (default false) the rows are assumed to span the ideal already over ZZ, that is, their ZZ-span is assumed to be an S-module (and, for a square M, to have full rank), which is not verified (except at assertion level 2). Then, if M is square, the rows of (1/d)*M are kept as the stored ZBasis (so ZBasisMatrix gives back M, divided by the greatest common divisor of d and of the entries of M); otherwise (for a longer M, or without ZSpan) the stored ZBasis is the Hermite normal form of the lattice of the ideal. The parameters HNF, LLL and Canonical (default false) describe a square M with ZSpan:=true, and are not verified: with HNF:=true, M is in Hermite normal form (as returned by HermiteForm, with integer entries), and the hash of the ideal is read from it; with LLL:=true, its rows are LLL-reduced, and ZBasisLLL does not reduce them again; with Canonical:=true, the rows of (1/d)*M are the ZBasis returned by ZBasisLLLFromHNF, the LLL reduction of the Hermite normal form (this implies LLL:=true). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of ideals is silently wrong. The generators of the ideal are its ZBasis.}
    A:=S`Algebra;
    dim:=A`AbsoluteDimension; // assigned since the first order of A was created, see create_ideal
    if ZSpan and HNF and not (LLL or Canonical) then
        // An ideal created from its HNF: what the package does most often, in the fewest steps
        // (each step of an intrinsic costs little, but together they cost a good part of the
        // creation of an ideal in small dimension). A square HNF without zero rows has full rank.
        // That M is in HNF is not verified: a second HNF would cost as much as the creation. Its
        // entries are integers: like the rest of the claim, this is verified only at assertion
        // level 2 (BaseRing is not cheap).
        require Nrows(M) eq dim and Ncols(M) eq dim and d gt 0 : "With ZSpan and HNF, the matrix M must be square with as many columns as the absolute dimension of the algebra, and d must be positive.";
        assert2 BaseRing(M) cmpeq Integers();
        assert2 zspan_is_ideal(S,M,d);
        return ideal_from_hnf(S,M,d);
    end if;
    require Ncols(M) eq dim and BaseRing(M) cmpeq Integers() and d gt 0 : "The matrix M must have integer entries and as many columns as the absolute dimension of the algebra, and d must be positive.";
    square:=Nrows(M) eq dim;
    LLL:=LLL or Canonical;
    require (ZSpan and square) or not (HNF or LLL) : "The parameters HNF, LLL and Canonical can be used only with a square matrix M whose rows span the ideal over ZZ (ZSpan).";
    if not ZSpan then
        // the products of the rows with ZBasis(S), from integer matrices (see products_hnf)
        H,e:=products_hnf(M,S : A:=A, dg:=d);
        require Nrows(H) eq dim : "The rows of M must span a lattice of full rank over the order.";
        return ideal_from_hnf(S,H,e);
    end if;
    if not square then
        H:=hnf(M);
        require Nrows(H) eq dim : "The rows of M must span a lattice of full rank.";
        I:=ideal_from_hnf(S,H,d);
    else
        // the Z-basis is kept: the hash is computed only when it is needed (see myHash), unless M
        // is in HNF. That it has full rank is assumed with ZSpan, as the rest: Rank costs little,
        // but it draws random numbers, which would change the random choices made later by the
        // callers (TraceDualIdeal, TwoGeneratingSet), and a determinant costs more.
        assert2 Rank(M) eq dim;
        Z:=zb_from_dM(A,d,M : lll:=LLL, hnf:=HNF);
        I:=create_ideal(S : Z:=Z, hash:=HNF select hash_from_hnf(M,d) else []);
        if Canonical then
            I`CanonicalZBasis:=Z;
        end if;
    end if;
    assert2 zspan_is_ideal(S,M,d);
    return I;
end intrinsic;

/// Given an order $S$ which is a product of orders $S_i$ in the number fields generating the parent étale algebra, and a tuple of fractional $S_i$-ideals $I_i$, returns the $S$-ideal corresponding to the direct sum of the $I_i$.
intrinsic Ideal(S::AlgEtQOrd, idls::Tup) -> AlgEtQIdl
{Given an order S which is a product of orders S_i in the number fields generating the parent étale algebra, and a tuple of fractional S_i-ideals I_i, returns the S-ideal corresponding to the direct sum of the I_i.}
    A:=Algebra(S);
    test,SasProd:=IsProductOfOrders(S);
    require test : "The order S must be a product of orders.";
    require #SasProd eq #idls : "The tuple idls must contain one ideal for each component of S.";
    require forall{ i : i in [1..#idls] | Order(idls[i]) eq SasProd[i]} : "The ideals must be defined over the components of S.";
    A:=Algebra(S);
    _,embs:=Components(A);
    gens:=&cat[ [embs[i](g) : g in Generators(idls[i])] : i in [1..#idls] ];
    I:=Ideal(S,gens);
    I`IsProductOfIdeals:=<true,idls>;
    return I;
end intrinsic;

/// Returns the fractional $S$-ideal generated by `gen`.
intrinsic Ideal(S::AlgEtQOrd, gen::Any) -> AlgEtQIdl
{Returns the fractional S-ideal generated by gen.}
    return Ideal(S,[gen]);
end intrinsic;

///ditto
intrinsic '*'(S::AlgEtQOrd, gen::AlgEtQElt) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///ditto
intrinsic '*'(gen::AlgEtQElt, S::AlgEtQOrd) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///ditto
intrinsic '*'(S::AlgEtQOrd, gen::RngIntElt) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///ditto
intrinsic '*'(gen::RngIntElt, S::AlgEtQOrd) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///ditto
intrinsic '*'(S::AlgEtQOrd, gen::FldRatElt) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///ditto
intrinsic '*'(gen::FldRatElt, S::AlgEtQOrd) -> AlgEtQIdl
{ " } // "
    return Ideal(S,gen);
end intrinsic;

///## Coercion of fractional ideals
/// Let $S$ and $T$ be orders in an étale algebra and let $I$ be a fractional $S$-ideal.
/// If $T \subseteq S$ then $I$ is naturally also a fractional $T$-ideal.
/// Otherwise, one can consider the fractional $T$-ideal $IT$ generated by $I$.
/// This is done using the operator `!!`, which first finds out which of these cases applies, by comparing $S$ and $T$.
/// When the case is known, the intrinsics `RestrictToSuborder` (for $T \subseteq S$), `ExtendToMaximalOrder`, `ExtendToMultiplicatorRing` and `ExtendToOverorder` (for $S \subseteq T$) return the same ideal as `!!`, without these comparisons.

restriction:=function(I,T)
// I as a fractional T-ideal, for an order T contained in Order(I), which is not checked: the same
// lattice. The generators of I might not generate it over T, but its Z-basis does. The new ideal
// is created directly with the Z-basis record of I: its generators are its working Z-basis,
// created only when they are asked for, as for the ideals created from an HNF (see ideal_from_hnf
// and Generators). Ideal(T,ZBasis(I)) would coerce, check and hash the elements of the Z-basis,
// and then its Z-basis would be replaced by the one of I: most of the time of '!!' in a large
// WKICM computation.
// The Z-basis of I, and the elements of its record, are computed now if they are not known. When
// they are known the call of ZBasis is skipped: it would cost a little for nothing, in a function
// which runs very many times in some WKICM computations.
    if not (assigned I`ZBasis and assigned I`ZBasis`seq) then
        _:=ZBasis(I);
    end if;
    // the ZBasis stays the same (its record, with the inclusion matrix)..
    id:=create_ideal(T : Z:=I`ZBasis);
    // ..as well as the data which depend only on the lattice: the hash, the index, the canonical
    // Z-basis and the multiplicator ring. Not MinimalInteger: it requires the ideal to be integral
    // over its order, which I might be over Order(I) and not over T.
    copy_attributes(id,I,ideal_lattice_invariants);
    return id;
end function;

extension:=function(I,T : mr:=false, overorder:=true)
// The fractional T-ideal I*T, for an order T which is not Order(I) (the callers return I then) and
// does not lie inside it (see restriction). With overorder:=true (default) T contains Order(I),
// which is not checked; otherwise this is tested, and if T does not contain Order(I), the output is
// I*T computed from a Z-basis of I (as '!!' does). With mr:=true, T is the multiplicator ring of I,
// which is not checked; otherwise this is tested.
// The extensions of I to the maximal order and to the multiplicator ring of I are computed often:
// they are stored in I, and looked up first. The extensions to other orders are not stored, to
// keep the memory bounded. The order of a stored extension is compared with T by IsIdentical, a
// pointer check: they can be equal and not identical only for orders created with
// CheckIsKnownOrder:=false, and then the extension is computed again.
    to_max:=assigned T`IsMaximal and T`IsMaximal;
    if to_max and assigned I`ExtensionToMaximalOrder and IsIdentical(Order(I`ExtensionToMaximalOrder),T) then
        return I`ExtensionToMaximalOrder;
    end if;
    // after the lookup for the maximal order: there, the comparison of the orders is not needed
    to_mr:=mr or (assigned I`MultiplicatorRing and T eq I`MultiplicatorRing);
    if to_mr and assigned I`ExtensionToMultiplicatorRing and IsIdentical(Order(I`ExtensionToMultiplicatorRing),T) then
        return I`ExtensionToMultiplicatorRing;
    end if;
    if to_mr then
        // T is the multiplicator ring of I (e.g. the maximal order, for the conductor), so I*T = I:
        // out has the lattice of I, and it gets what describes I, without any computation: the
        // generators of I, if they are stored (they generate I over Order(I), hence over T, since
        // I*T = I), and the Z-basis record of I (with its integer and inclusion matrices, when they
        // are known), if it is known. At least one of the two is, and an ideal with a hash has a
        // Z-basis, so the hash of I can be copied with the other data which depend only on the
        // lattice. Ideal(T,Generators(I)) would create the elements of the Z-basis of I, for an
        // ideal created from an HNF, and then coerce and check them.
        gens:=assigned I`Generators select I`Generators else [];
        if assigned I`ZBasis then
            out:=create_ideal(T : gens:=gens, Z:=I`ZBasis);
        else
            out:=create_ideal(T : gens:=gens);
        end if;
        copy_attributes(out,I,lattice_invariants);
        out`MultiplicatorRing:=T;
    elif overorder or to_max or Order(I) subset T then
        // T contains Order(I) (the maximal order does): the generators of I generate I*T over T
        out:=Ideal(T,Generators(I));
    else
        // Order(I) and T are not contained in each other: the generators of I over Order(I) do not
        // generate I*T over T, while a Z-basis of I does. I*T is an Order(I)*T-module, so it is not
        // invertible over T: no attributes are set.
        return Ideal(T,ZBasis(I));
    end if;
    if to_max or (assigned I`IsInvertible and IsInvertible(I)) then
        out`IsInvertible:=true;
        out`MultiplicatorRing:=T;
    end if;
    if to_max then
        I`ExtensionToMaximalOrder:=out;
    elif to_mr then
        I`ExtensionToMultiplicatorRing:=out;
    end if;
    return out;
end function;

/// Given an order $T$ and a fractional $S$-ideal $I$ for some order $S$ in the same étale algebra of $T$, returns the fractional $T$-ideal $IT$. If $T$ is a subset of $S$, then $IT$ and $I$ coincide as sets.
intrinsic '!!'(T::AlgEtQOrd,I::AlgEtQIdl) -> AlgEtQIdl
{Given an order T and a fractional S-ideal I for some order S in the same étale algebra of T, returns the fractional T-ideal IT. If T is a subset of S, then IT and I coincide as sets.}
    if Order(I) eq T then
        return I;
    elif T subset Order(I) then
        return restriction(I,T);
    else
        // T is not contained in Order(I): extension tests whether it contains it
        return extension(I,T : overorder:=false);
    end if;
end intrinsic;

/// Given a fractional $S$-ideal $I$ and an order $T \subseteq S$, returns $I$ as a fractional $T$-ideal, as `T!!I` does: the same lattice, with the data of $I$ which depend only on the lattice (its stored $\mathbb{Z}$-basis, hash, index, canonical $\mathbb{Z}$-basis and multiplicator ring). If $T$ is $S$ itself (the same object), $I$ is returned. With `Check:=true` (default) the inclusion $T \subseteq S$ is verified. With `Check:=false` it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example an output which is not a $T$-module).
intrinsic RestrictToSuborder(I::AlgEtQIdl, T::AlgEtQOrd : Check:=true) -> AlgEtQIdl
{Given a fractional S-ideal I and an order T contained in S, returns I as a fractional T-ideal, as T!!I does: the same lattice, with the data of I which depend only on the lattice (its stored ZBasis, hash, index, canonical ZBasis and multiplicator ring). If T is S itself (the same object), I is returned. With Check:=true (default) the inclusion of T in S is verified. With Check:=false it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example an output which is not a T-module).}
    // An order equal to Order(I) and not identical to it gives a new ideal with the lattice of I,
    // which is valid: comparing the orders (their hashes) is one of the tests that this intrinsic
    // saves, and it costs a good part of the restriction itself.
    if IsIdentical(T,Order(I)) then
        return I;
    end if;
    require not Check or T subset Order(I) : "The order T must be contained in the order of I.";
    return restriction(I,T);
end intrinsic;

/// Given a fractional $S$-ideal $I$, returns the fractional $\mathcal{O}$-ideal $I\mathcal{O}$, where $\mathcal{O}$ is the maximal order of the algebra (computed, if it is not known), as `O!!I` does. The output is stored in $I$: the following calls return it.
intrinsic ExtendToMaximalOrder(I::AlgEtQIdl) -> AlgEtQIdl
{Given a fractional S-ideal I, returns the fractional O-ideal IO, where O is the maximal order of the algebra (computed, if it is not known), as O!!I does. The output is stored in I: the following calls return it.}
    // The maximal order is not an argument: it is stored in the algebra (all the callers in the
    // package have computed it before), and an argument would allow a non-maximal order.
    O:=MaximalOrder(Algebra(I));
    if Order(I) eq O then
        return I;
    end if;
    return extension(I,O);
end intrinsic;

/// Given a fractional $S$-ideal $I$ with multiplicator ring $T$, returns $IT$ as a fractional $T$-ideal, as `T!!I` does: it has the same lattice as $I$, and the data of $I$ which depend only on the lattice. The output is stored in $I$: the following calls return it. If $T = S$, $I$ is returned.
intrinsic ExtendToMultiplicatorRing(I::AlgEtQIdl) -> AlgEtQIdl
{Given a fractional S-ideal I with multiplicator ring T, returns IT as a fractional T-ideal, as T!!I does: it has the same lattice as I, and the data of I which depend only on the lattice. The output is stored in I: the following calls return it. If T = S, I is returned.}
    T:=MultiplicatorRing(I);
    if Order(I) eq T then
        return I;
    end if;
    return extension(I,T : mr:=true);
end intrinsic;

/// Given a fractional $S$-ideal $I$ and an order $T \supseteq S$, returns the fractional $T$-ideal $IT$, as `T!!I` does. If $T = S$, $I$ is returned. With `Check:=true` (default) the inclusion $S \subseteq T$ is verified. With `Check:=false` it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example a $T$-ideal which is not $IT$).
intrinsic ExtendToOverorder(I::AlgEtQIdl, T::AlgEtQOrd : Check:=true) -> AlgEtQIdl
{Given a fractional S-ideal I and an order T containing S, returns the fractional T-ideal IT, as T!!I does. If T = S, I is returned. With Check:=true (default) the inclusion of S in T is verified. With Check:=false it is assumed, which saves the inclusion test: a wrong claim gives wrong results silently (for example a T-ideal which is not IT).}
    if Order(I) eq T then
        return I;
    end if;
    // The maximal order and the multiplicator ring of I contain Order(I): they are recognized from
    // attributes, so that the stored extensions to them (see extension) are returned without the
    // inclusion test.
    require not Check or (assigned T`IsMaximal and T`IsMaximal) or (assigned I`MultiplicatorRing and T eq I`MultiplicatorRing) or Order(I) subset T : "The order T must contain the order of I.";
    return extension(I,T);
end intrinsic;

///## Attributes

intrinsic Algebra(I::AlgEtQIdl) -> AlgEtQ
{Returns the étale algebra of the fractional ideal.}
    return I`Algebra;
end intrinsic;

intrinsic Order(I::AlgEtQIdl) -> AlgEtQOrd
{Returns the order of definition of the fractional ideal.}
    return I`Order;
end intrinsic;

/// Returns a $\mathbb{Z}$-basis of the fractional ideal, the stored working one: it is replaced by `ZBasisLLL`, and also when a smaller $\mathbb{Z}$-basis of the same lattice becomes known (for example its Hermite normal form, computed by `myHash`), see `ReplaceZBasis`. So the coordinates returned by `AbsoluteCoordinates` refer to the $\mathbb{Z}$-basis stored at the time of the call.
intrinsic ZBasis(I::AlgEtQIdl)->SeqEnum[AlgEtQElt]
{Returns a Z-basis of the fractional ideal, the stored working one: it is replaced by ZBasisLLL, and also when a smaller Z-basis of the same lattice becomes known (for example its Hermite normal form, computed by myHash), see ReplaceZBasis. So the coordinates returned by AbsoluteCoordinates refer to the Z-basis stored at the time of the call.}
    if not assigned I`ZBasis then
        assert assigned I`Generators;
        assert not assigned I`Hash; //if Hash is assigned then a ZBasis has been computed
        A:=Algebra(I);
        S:=Order(I);
        if #Generators(I) eq 1 then
            g:=Generators(I)[1];
            I`ZBasis:=zb_from_seq(A,[ g*s : s in ZBasis(S) ]); // a ZBasis of I
        else
            // the HNF of the products of the generators with ZBasis(S), from integer matrices
            // (see products_hnf)
            H,d:=products_hnf(Generators(I),S : Exact:=true);
            Z,hash:=zb_from_hnf(A,H,d);
            I`Hash:=hash;
            I`ZBasis:=Z;
        end if;
    end if;
    return zb_seq(I);
end intrinsic;

intrinsic Generators(I::AlgEtQIdl) -> SeqEnum[AlgEtQElt]
{Returns a sequence of generators of the fractional ideal over its order of definition.}
    // not assigned for an ideal created from an HNF: its generators are its working Z-basis, whose
    // elements are created only now (see ideal_from_hnf)
    if not assigned I`Generators then
        I`Generators:=ZBasis(I);
    end if;
    assert2 #I`Generators le AbsoluteDimension(Algebra(I));
    return I`Generators;
end intrinsic;

///## Hashing and equality
/// Fractional ideals are hashed and compared in the same way as orders: if $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of a fractional ideal $I$, $d$ is the least common denominator of its entries, and $P$ is the upper triangular Hermite normal form of $d\cdot M$, then `myHash(I)` is the sequence of integers consisting of $d$ followed by the entries of the upper triangular part of $P$.
/// It does not depend on the choice of the $\mathbb{Z}$-basis, and two fractional ideals (over the same order) are equal if and only if they have the same sequence; equality is tested using the whole sequence.
/// The intrinsic `Hash` returns an integer computed from this sequence, which is used by Magma to build sets, indexed sets and associative arrays of fractional ideals: only ideals with the same hash value are compared with `eq`, so collisions only cost an extra comparison.

/// Returns the hash of the fractional ideal $I$: the sequence of integers consisting of the least common denominator $e$ of $\frac{1}{d}P$ followed by the entries of the upper triangular part of $e\cdot\frac{1}{d}P$, row by row, where $P$ is the upper triangular Hermite normal form of $d\cdot M$, $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of $I$ and $d$ is the least common denominator of its entries. It does not depend on the $\mathbb{Z}$-basis: two fractional ideals have the same lattice if and only if they have the same sequence. It is stored in the attribute `Hash`.
intrinsic myHash(I::AlgEtQIdl)->SeqEnum[RngIntElt]
{Returns the hash of the fractional ideal I: the sequence of integers consisting of the least common denominator e of (1/d)P followed by the entries of the upper triangular part of e*(1/d)P, row by row, where P is the upper triangular Hermite normal form of d*M, M is the matrix whose rows are the coefficients of a Z-basis of I and d is the least common denominator of its entries. It does not depend on the Z-basis: two fractional ideals have the same lattice if and only if they have the same sequence. It is stored in the attribute Hash.}
    if not assigned I`Hash then
        // zb_dM computes the Z-basis if it is not known: from two or more generators it is the HNF,
        // and the hash is stored with it (see ZBasis)
        d,M:=zb_dM(I);
        if not assigned I`Hash then
            H:=hnf(M);
            assert2 IsUpperTriangular(H);
            I`Hash:=hash_from_hnf(H,d);
            // the HNF is a Z-basis of I: it becomes the working one if it is smaller (e.g. for
            // x*I, whose Z-basis is the one of I times x, see '*')
            _:=replace_zbasis_if_smaller(I,zb_from_dM(Algebra(I),d,H : hnf:=true));
        end if;
    end if;
    return I`Hash;
end intrinsic;

intrinsic Hash(I::AlgEtQIdl) -> RngIntElt
{Returns a hash value of the fractional ideal, so that equal ideals have the same hash value. It is computed from the sequence returned by myHash and it is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of ideals: only ideals with the same hash value are compared with eq. Different ideals might have the same hash value: this only costs an extra comparison.}
    if not assigned I`HashValue then
        // The entries of myHash(I) are integers, and its universe is Integers() (see
        // hash_from_hnf). Since the universe matters, e.g. Hash([1,2]) ne Hash([1/1,2/1]), we make
        // sure that it is Integers(), as a safeguard.
        I`HashValue:=Hash(ChangeUniverse(myHash(I),Integers()));
    end if;
    return I`HashValue;
end intrinsic;

/// Equality testing: returns whether two fractional ideals over the same order are equal or, for a fractional ideal $I$ over an order $S$ and the order $S$, whether $I = S$.
intrinsic 'eq'(I::AlgEtQIdl , J::AlgEtQIdl ) -> BoolElt
{Equality testing: returns whether two fractional ideals over the same order are equal or, for a fractional ideal I over an order S and the order S, whether I = S.}
    if IsIdentical(I,J) then
        return true;
    end if;
    require Algebra(I) cmpeq Algebra(J) : "The ideals must be in the same algebra.";
    require Order(I) cmpeq Order(J) : "The ideals must be over the same order.";
    // The generators are compared only if their numbers agree (see num_gens): the generators of an
    // ideal created from an HNF are then created, as they were when it was created.
    if  (not (assigned I`Hash and assigned J`Hash)) and
        (num_gens(I) eq num_gens(J) and Generators(I) eq Generators(J)) then
        // to compute myHash we need to compute an HNF. In this way we might avoid it.
        out:=true;
        //note that the set of generators is not unique for an ideal.
    else
        out:=myHash(I) eq myHash(J);
    end if;
    if out then //we copy the attributes
        // Every attribute of an ideal must be an invariant of the pair (lattice, order), since it
        // is copied between equal ideals: so are the records of the Z-bases, which carry the data
        // that depend on the basis (the inclusion matrix, whether the basis is LLL-reduced). A
        // working Z-basis is copied only to an ideal which has none. The ideals stored in
        // attributes are over an order equal to Order(I), maybe another object (ColonIdeal checks
        // the one of ColonIdealOfOrder with IsIdentical).
        // The inverse is copied too: the inverse K of I, (O:I), is the inverse of every ideal
        // equal to I, and its back-link K`Inverse = I points to an ideal equal to them; changes
        // made to K in place by the callers (SmallRepresentative LLL-reduces it) keep it (O:I).
        // So is InverseData = <a,C>, which describes the same inverse a^-1*C.
        // Not copied: Generators. They are a choice, not an invariant of the lattice. An ideal
        // created from an HNF has none stored until they are asked for (see ideal_from_hnf): it
        // would otherwise take those of the other ideal, instead of its Z-basis.
        not_copied:={ "Generators" };
        for att in GetAttributes(AlgEtQIdl) do
            if att in not_copied then
                continue;
            end if;
            if assigned I``att and not assigned J``att then
                J``att:=I``att;
            elif assigned J``att and not assigned I``att then
                I``att:=J``att;
            end if;
        end for;
    end if;
    return out;
end intrinsic;

///ditto
intrinsic 'eq'(I::AlgEtQIdl, S::AlgEtQOrd) -> BoolElt
{ " } // "
  require Algebra(I) cmpeq Algebra(S) : "The order S and the ideal I must be in the same algebra.";
  if Index(S, I) eq 1 then
      return I eq OneIdeal(S);
  else
      return false;
  end if;
end intrinsic;

///ditto
intrinsic 'eq'(S::AlgEtQOrd,I::AlgEtQIdl) -> BoolElt
{ " } // "
    return I eq S;
end intrinsic;

///## Coordinates with respect to the $\mathbb{Z}$-basis and inclusion
/// Inclusion testing of elements, orders and ideals in a given fractional ideal is performed by multiplying by the `inclusion matrix`, returned by `InclusionMatrix`. This matrix, which is stored in an attribute, is the inverse of the matrix with coefficients the $\mathbb{Z}$-basis of the ideal. If the output of the multiplication has integer coefficients then we have an inclusion.
/// The same matrix can be used to obtain the coordinates of a sequence of elements with respect to the $\mathbb{Z}$-basis.

/// Returns an integer matrix $M$ and a positive integer $d$ such that the rows of $\frac{1}{d}M$ are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of the fractional ideal $I$ (see `ZBasis`), where $d$ is the smallest such integer. So `Ideal(Order(I),M,d : ZSpan)` returns an ideal equal to $I$, with the same stored $\mathbb{Z}$-basis.
intrinsic ZBasisMatrix(I::AlgEtQIdl) -> Mtrx, RngIntElt
{Returns an integer matrix M and a positive integer d such that the rows of (1/d)*M are the absolute coordinates of the elements of the stored ZBasis of the fractional ideal I, where d is the smallest such integer. So Ideal(Order(I),M,d : ZSpan) returns an ideal equal to I, with the same stored ZBasis.}
    d,M:=zb_dM(I); // it computes the Z-basis of I, if needed
    return M,d;
end intrinsic;

/// Returns the inclusion matrix of the fractional ideal $I$: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of $I$ (see `ZBasis`). The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored $\mathbb{Z}$-basis (see `AbsoluteCoordinates`): they are integers if and only if the element is in $I$. The matrix is stored, and it refers to the stored $\mathbb{Z}$-basis at the time of the call (see `ReplaceZBasis`).
intrinsic InclusionMatrix(I::AlgEtQIdl) -> Mtrx
{Returns the inclusion matrix of the fractional ideal I: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored ZBasis of I. The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored ZBasis (see AbsoluteCoordinates): they are integers if and only if the element is in I. The matrix is stored, and it refers to the stored ZBasis at the time of the call (see ReplaceZBasis).}
    return inclusion_matrix(I);
end intrinsic;

/// Given an element $x$ and a fractional ideal $I$, returns the coordinates of the element with respect to the stored $\mathbb{Z}$-basis of $I$.
intrinsic AbsoluteCoordinates(x::AlgEtQElt,I::AlgEtQIdl) -> SeqEnum
{Given an element x and a fractional ideal I, returns the coordinates of the element with respect to the stored Z-basis of I.}
    return AbsoluteCoordinates([x],I)[1];
end intrinsic;

/// Given a sequence of elements and a fractional ideal $I$, returns the sequence of coordinates of the elements with respect to the stored $\mathbb{Z}$-basis of $I$.
intrinsic AbsoluteCoordinates(seq::SeqEnum[AlgEtQElt],I::AlgEtQIdl) -> SeqEnum
{Given a sequence of elements and a fractional ideal I, returns the sequence of coordinates of the elements with respect to the stored Z-basis of I.}
    require forall{x : x in seq | Algebra(x) cmpeq Algebra(I)} : "The elements and the ideal I must be in the same algebra.";
    Minv:=inclusion_matrix(I);
    M:=MatrixAtoQ(seq)*Minv;
    return [Eltseq(r) : r in Rows(M)];
end intrinsic;

/// Given an element $x$ and a fractional ideal $I$ in the same algebra, returns the matrix of the multiplication by $x$ with respect to the stored $\mathbb{Z}$-basis of $I$: its $i$-th row contains the coordinates of $x$ times the $i$-th element of the $\mathbb{Z}$-basis. It has integer entries if and only if $x$ is in the multiplicator ring $(I:I)$. If the stored $\mathbb{Z}$-basis is replaced, for example by `ZBasisLLL`, then the matrix refers to the new one.
intrinsic RepresentationMatrix(x::AlgEtQElt,I::AlgEtQIdl) -> AlgMatElt
{Given an element x and a fractional ideal I in the same algebra, returns the matrix of the multiplication by x with respect to the stored Z-basis of I: its i-th row contains the coordinates of x times the i-th element of the Z-basis. It has integer entries if and only if x is in the multiplicator ring (I:I). If the stored Z-basis is replaced, for example by ZBasisLLL, then the matrix refers to the new one.}
    require Algebra(x) cmpeq Algebra(I) : "The element x and the ideal I must be in the same algebra.";
    return representation_matrix(x,I);
end intrinsic;

intrinsic 'in'(x::AlgEtQElt , I::AlgEtQIdl ) -> BoolElt
{Returns whether the element is in the given fractional ideal.}
    require Algebra(x) eq Algebra(I) : "The element x and the ideal I must be in the same algebra.";
    return all_in([x],I);
end intrinsic;


///ditto
intrinsic 'in'(x::RngIntElt , I::AlgEtQIdl ) -> BoolElt
{ " } // "
    return (Algebra(I)!x) in I;
end intrinsic;

///ditto
intrinsic 'in'(x::FldRatElt , I::AlgEtQIdl ) -> BoolElt
{ " } // "
    return (Algebra(I)!x) in I;
end intrinsic;

intrinsic 'subset'(S::AlgEtQOrd,I::AlgEtQIdl) -> BoolElt
{Inclusion testing: returns whether the first argument, an order or a fractional ideal, is contained in the second one, for orders and fractional ideals in the same algebra.}
    require Algebra(I) eq Algebra(S): "The order S and the ideal I must be in the same algebra.";
    return OneIdeal(S) subset I;
end intrinsic;

///ditto
intrinsic 'subset'(I::AlgEtQIdl,S::AlgEtQOrd) -> BoolElt
{ " } // "
    require Algebra(I) eq Algebra(S): "The order S and the ideal I must be in the same algebra.";
    return I subset OneIdeal(S);
end intrinsic;

///ditto
intrinsic 'subset'(I1 :: AlgEtQIdl, I2 :: AlgEtQIdl) -> BoolElt
{ " } // "
  // The inclusion of lattices does not depend on the orders: only the algebra must be the same.
  require Algebra(I1) eq Algebra(I2) : "The ideals must be in the same algebra.";
  if not Index(I2, I1) in Integers() then
    return false;
  end if;
  if not assigned I1`Generators then
    // the generators of I1 are its Z-basis, not created yet (see ideal_from_hnf): the inclusion is
    // tested on the integer matrix M1 of the Z-basis, without its elements. I1 c I2 if and only if
    // the coordinates (1/d1)*M1*Minv2 of the Z-basis of I1 in the one of I2 are integers, where
    // Minv2 is the inclusion matrix of I2 (as all_in does on the coordinates of elements).
    d1,M1:=zb_dM(I1);
    if assigned I2`ZBasis and assigned I2`ZBasis`Zinv then
      // Minv2 = (1/e2)*W2 with W2 integral (see inclusion_matrix_int): the coordinates are
      // integers if and only if d1*e2 divides every entry of M1*W2, an integer product (much
      // faster than the rational one). W2 is used only when it is known: computing it costs a
      // Denominator of the rational matrix Minv2, which made the test slower than the rational one.
      e2,W2:=inclusion_matrix_int(I2);
      X:=M1*W2;
      de:=d1*e2;
      return X eq de*(X div de);
    end if;
    is_in:=CanChangeRing((1/d1)*crZQ(M1)*inclusion_matrix(I2),Integers()); // first value
    return is_in;
  end if;
  // The generators of I1 generate it over S1 = Order(I1): they suffice if S1 is contained in the
  // multiplicator ring of I2, e.g. if the orders are equal or Order(I2) is maximal. Otherwise a
  // Z-basis of I1 is needed.
  S1:=Order(I1); S2:=Order(I2);
  if S1 eq S2 or (assigned S2`IsMaximal and S2`IsMaximal) then
    return all_in(Generators(I1),I2);
  end if;
  return all_in(ZBasis(I1),I2);
end intrinsic;

///## Index

/// Given a fractional ideal $I$ returns the absolute value of the determinant of the change of basis from a $\mathbb{Z}$-basis of $I$ to the basis of the parent algebra.
intrinsic Index(I::AlgEtQIdl) -> FldRatElt
{Given a fractional ideal I returns the absolute value of the determinant of the change of basis from a Z-basis of I to the basis of the parent algebra.}
  if not assigned I`Index then
    // the determinant of (1/d)*M, see zbasis_fmt in Lattices.m (zb_dM computes the Z-basis, if
    // needed)
    d,M:=zb_dM(I);
    I`Index := Abs(Determinant(M))/d^Nrows(M);
  end if;
  return I`Index;
end intrinsic;

/// Given fractional ideals $J$ and $I$ in the same algebra (possibly over different orders) returns $[J:I] = [J:J \cap I]/[I : J \cap I]$. The output is an integer if the index is integral, and a rational number otherwise.
intrinsic Index(J::AlgEtQIdl, I::AlgEtQIdl) -> Any
{Given fractional ideals J and I in the same algebra (possibly over different orders) returns [J:I] = [J:J meet I]/[I : J meet I]. The output is an integer if the index is integral, and a rational number otherwise.}
  // the index of lattices does not depend on the orders
  require Algebra(I) eq Algebra(J): "The ideals must be in the same algebra.";
  out:=Index(I)/Index(J);
  if IsCoercible(Integers(),out) then
    out:=Integers()!out;
  end if;
  return out;
end intrinsic;

/// Given an order $S$ and a fractional ideal $I$ in the same algebra (over any order) returns $[S:I] = [S:S \cap I]/[I : S \cap I]$. The output is an integer if the index is integral, and a rational number otherwise.
intrinsic Index(S::AlgEtQOrd, I::AlgEtQIdl) -> Any
{Given an order S and a fractional ideal I in the same algebra (over any order) returns [S:I] = [S:S meet I]/[I : S meet I]. The output is an integer if the index is integral, and a rational number otherwise.}
    require Algebra(I) eq Algebra(S): "The order S and the ideal I must be in the same algebra.";
    return Index(OneIdeal(S), I);
end intrinsic;


///## Special ideals

intrinsic OneIdeal(S::AlgEtQOrd) -> AlgEtQIdl
{Returns the ideal generated by the multiplicative unit of the given order.}
  if not assigned S`OneIdeal then
    S`OneIdeal := Ideal(S,One(S));
    S`OneIdeal`IsInvertible:=true;
    S`OneIdeal`MultiplicatorRing:=S;
    // the lattice of S`OneIdeal is S: it has the Z-basis of S (the one ZBasis would compute from
    // the generator 1), and what else of S depends only on the lattice
    S`OneIdeal`ZBasis:=S`ZBasis;
    copy_attributes(S`OneIdeal,S,lattice_invariants);
  end if;
  return S`OneIdeal;
end intrinsic;

/// Computes the conductor of an order $R$, defined as the colon ideal $(R:\mathcal{O})$, where $\mathcal{O}$ is the maximal order of the algebra.
intrinsic Conductor(O::AlgEtQOrd) ->AlgEtQIdl
{Computes the conductor of an order R, defined as the colon ideal (R:O), where O is the maximal order of the algebra.}
    if not assigned O`Conductor then
        A:=Algebra(O);
        OA:=MaximalOrder(A);
        cc:=ColonIdeal(O,RestrictToSuborder(OneIdeal(OA),O : Check:=false));
        // The conductor is also an ideal of the maximal order, so its multiplicator ring contains
        // OA, hence it is OA. In particular it is invertible if and only if O is maximal.
        cc`MultiplicatorRing:=OA;
        cc`IsInvertible:=IsMaximal(O);
        ZBasisLLL(cc);
        // the primes containing the conductor are the singular primes: if they are known, the
        // conductor gets them (and SingularPrimes gives them to the conductor when it is computed
        // first)
        if assigned O`SingularPrimes then
            cc`PrimesAbove:=O`SingularPrimes;
        end if;
        O`Conductor:=cc;
    end if;
    return O`Conductor;
end intrinsic;

///## Operations on ideals
/// The set of fractional $R$-ideals is closed under addition, multiplication, intersection and colon ideal.
/// More precisely, given two fractional $R$-ideals $I$ and $J$ in the étale algebra $A$, we define
/// - $I+J = \{ a + b : a \in I , b\in J \}$,
/// - $I*J = \{ a*b : a \in I, b \in J \}$,
/// - $I \cap J = \{ c \in A : c \in I \text{ and } c \in J \}$,
/// - $(I : J) = \{ c \in A : c\cdot J \subseteq I\}$.

pass_primes:=procedure(out,I,J,op)
// Given integral ideals I and J and out = I*J (op = "*"), I meet J ("meet") or I+J ("+"), sets the
// primes above out and its factorization from those of I and J, when they are known. For integral
// ideals, a prime contains I*J, or I meet J, if and only if it contains I or J, and it contains I+J
// if and only if it contains both. The factorizations (of ideals coprime to the conductor) are
// local at the regular primes, where the exponents add for the product, and are the maximum for the
// intersection and the minimum for the sum.
    if assigned I`PrimesAbove and assigned J`PrimesAbove and not assigned out`PrimesAbove then
        pI:=I`PrimesAbove; pJ:=J`PrimesAbove;
        if op eq "+" then
            out`PrimesAbove:=[ P : P in pI | exists{ Q : Q in pJ | Q eq P } ];
        else
            out`PrimesAbove:=pI cat [ Q : Q in pJ | not exists{ P : P in pI | P eq Q } ];
        end if;
    end if;
    if assigned I`Factorization and assigned J`Factorization and not assigned out`Factorization then
        fI:=I`Factorization; fJ:=J`Factorization;
        exp:=function(f,P) // the exponent of P in the factorization f, 0 if P is not in it
            ks:=[ k : k in [1..#f] | f[k][1] eq P ];
            return #ks eq 0 select 0 else f[ks[1]][2];
        end function;
        primes:=[ t[1] : t in fI ] cat [ t[1] : t in fJ | not exists{ s : s in fI | s[1] eq t[1] } ];
        comb:=op eq "*" select func< a,b | a+b > else (op eq "meet" select func< a,b | Max(a,b) > else func< a,b | Min(a,b) >);
        fac:=< <P,comb(exp(fI,P),exp(fJ,P))> : P in primes >;
        fac:=< t : t in fac | t[2] gt 0 >;
        if #fac gt 0 then // the factorization of a proper ideal
            out`Factorization:=fac;
        end if;
    end if;
end procedure;

intrinsic '+'(I::AlgEtQIdl , J::AlgEtQIdl ) -> AlgEtQIdl
{Returns the sum of the two fractional ideals, which must be over the same order.}
    require Algebra(I) cmpeq Algebra(J) : "The ideals must be in the same algebra.";
    require Order(I) cmpeq Order(J) : "The ideals must be over the same order.";
    if I eq J then
        return I;
    elif I subset J then
        return J;
    elif J subset I then
        return I;
    end if;
    S:=Order(I);
    if num_gens(I)+num_gens(J) le AbsoluteDimension(Algebra(S)) then
        // few generators: the ideal is created without computing its ZBasis
        out:=Ideal(S,Generators(I) cat Generators(J));
        pass_primes(out,I,J,"+");
        return out;
    end if;
    // The tests above computed the ZBasis of I and J (and their integer matrices, for the
    // inclusion matrices). As a Z-module, I+J is spanned by ZBasis(I) cat ZBasis(J): 2*dim
    // elements, while Ideal(S,gens) would compute the HNF of the #gens*dim products of the
    // generators with ZBasis(S). The HNF is the same, hence also ZBasis and Hash of the output. It
    // is computed from the integer matrices of the two Z-bases (see sum_of_lattices_hnf).
    H,d:=sum_of_lattices_hnf([I,J]);
    out:=ideal_from_hnf(S,H,d);
    pass_primes(out,I,J,"+");
    return out;
end intrinsic;

intrinsic '*'(I::AlgEtQIdl , J::AlgEtQIdl ) -> AlgEtQIdl
{Returns the product of the two fractional ideals, which must be over the same order.}
    require Algebra(I) cmpeq Algebra(J) : "The ideals must be in the same algebra.";
    require Order(I) cmpeq Order(J) : "The ideals must be over the same order.";
    S:=Order(I);
    if I eq OneIdeal(S) then
        return J;
    elif J eq OneIdeal(S) then
        return I;
    end if;
    // the numbers of generators: their elements are created only if they are used (see num_gens)
    nI:=num_gens(I);
    nJ:=num_gens(J);
    if nI eq 1 then //better for passing the attributes
        return J*Generators(I)[1];
    elif nJ eq 1 then
        return I*Generators(J)[1];
    else
        dim:=AbsoluteDimension(Algebra(I));
        if nI*nJ le dim then
            // few generators: the Z-basis of the product is computed only when it is needed
            out:=Ideal(S,[i*j : i in Generators(I), j in Generators(J) ]);
        else
            // I*J is the Z-span of the products x*z, for x in a set of generators of one of the two
            // ideals and z in a Z-basis of the other. These are much fewer than the products i*j*s,
            // for s in ZBasis(S), from which the ideal generated by the products i*j would compute
            // the Z-basis, and give the same one (it is an HNF). We make the cheaper of the two
            // choices, counting also the cost of a Z-basis which is not known yet. Only the
            // generators used are created (see num_gens).
            // generators of I, Z-basis of J
            costIJ:=nI*dim + (assigned J`ZBasis select 0 else nJ*dim);
            // generators of J, Z-basis of I
            costJI:=nJ*dim + (assigned I`ZBasis select 0 else nI*dim);
            if costIJ le costJI then
                gens:=Generators(I); X:=J;
            else
                gens:=Generators(J); X:=I;
            end if;
            // The HNF of the products is computed from the integer matrix of ZBasis(X) and the
            // representation matrices of the generators (see products_hnf), without creating the
            // products and their coordinates: the same matrix as the one of their coordinates,
            // hence the same HNF, hash and Z-basis, and the same generators (the HNF basis) as
            // CreateAlgEtQIdl(S,products : ZSpan:=true), which creates the ideal with
            // ideal_from_hnf too.
            H,d:=products_hnf(gens,X : Exact:=true);
            out:=ideal_from_hnf(S,H,d);
        end if;
        if assigned I`IsInvertible and assigned J`IsInvertible then
            out`IsInvertible:=IsInvertible(I) and IsInvertible(J);
        end if;
        pass_primes(out,I,J,"*");
        return out;
    end if;
end intrinsic;

/// Returns the fractional ideal $x\cdot I$.
intrinsic '*'(I::AlgEtQIdl , x::AlgEtQElt ) -> AlgEtQIdl
{Returns the fractional ideal x*I.}
    A:=Algebra(I);
    bool,x:=IsCoercible(A,x);
    require bool : "The element x must lie in the algebra of I.";
    require not IsZeroDivisor(x) : "The element x must not be a zero-divisor.";
    // The products of x with the generators of I are in the algebra and, since x is not a
    // zero-divisor, they span a lattice of full rank and they are distinct, as the generators of I
    // are: the ideal is created directly, without the checks of Ideal and without looking for
    // repeated generators (which would cost only time, not validity).
    if not assigned I`ZBasis then
        // I is given by its stored generators only, and so is x*I
        return ideal_multiple(I,[ g*x : g in I`Generators ]);
    end if;
    // x*ZBasis(I) is a Z-basis of x*I: without it, ZBasis(x*I) would compute the HNF of the
    // products of the generators with ZBasis(S) (ZBasisLLL(x*I) several times slower). Its integer
    // matrix is the one of ZBasis(I) times the representation matrix of x, computed from the
    // coordinates of x (see int_rep_matrices): no product of elements and no coordinates of
    // products are computed, and the elements of the Z-basis of x*I are created only when they are
    // asked for. The stored generators of I, if they are fewer than a Z-basis, are multiplied by x;
    // otherwise x*I has no stored generators: they are its working Z-basis (see create_ideal).
    N:=AbsoluteDimension(A);
    dI,MI:=zb_dM(I);
    cx:=AbsoluteCoordinates(x);
    dx:=LCM([ Denominator(q) : q in cx ]);
    l,Zx:=int_rep_matrices(Matrix(Integers(),1,N,[ Integers()!(dx*q) : q in cx ]) : A:=A, d:=dx);
    gens:=assigned I`Generators and #I`Generators lt N select [ g*x : g in I`Generators ] else [];
    // with the multiplicator ring and the invertibility of I
    return ideal_multiple(I,gens : Z:=zb_from_dM(A,dI*l,MI*Zx[1]));
end intrinsic;

///ditto
intrinsic '*'(x::AlgEtQElt, I::AlgEtQIdl) -> AlgEtQIdl
{Returns the fractional ideal x*I.}
    return I*x;
end intrinsic;

///ditto
intrinsic '*'(x::RngIntElt, I::AlgEtQIdl) -> AlgEtQIdl
{ " } // "
    A:=Algebra(I);
    return I*(A!x);
end intrinsic;

///ditto
intrinsic '*'(I::AlgEtQIdl, x::RngIntElt) -> AlgEtQIdl
{ " } // "
    A:=Algebra(I);
    return I*(A!x);
end intrinsic;

///ditto
intrinsic '*'(x::FldRatElt, I::AlgEtQIdl) -> AlgEtQIdl
{ " } // "
    A:=Algebra(I);
    return I*(A!x);
end intrinsic;

///ditto
intrinsic '*'(I::AlgEtQIdl, x::FldRatElt) -> AlgEtQIdl
{ " } // "
    A:=Algebra(I);
    return I*(A!x);
end intrinsic;

/// Returns the $n$-th power of the fractional ideal.
intrinsic '^'(I::AlgEtQIdl, n::RngIntElt) -> AlgEtQIdl
{Returns the n-th power of the fractional ideal.}
    S:=Order(I);
    power_invertible:=function(I,n)
    // given an invertible ideal I and positive integer n return I^n

    // Lemma:
    // Let I be an invertible fractional S-ideal generated globally by I=aS+bS.
    // For every integer N, we have I^N=a^NS+b^NS.
    // Proof: we will show it locally at every prime. Since I is invertible, then it is locally
    // principal. Pick a prime P. Then by Nakayama's Lemma I_P=(a/1)S_P or I_P=(b/1)S_P. wlog assume
    // the first. Then I_P^N=(a^N/1)S_P. QED.
    //
    // Remark: this trick does not work for product of invertible ideals I and J.
    // One can have I_P1=(a) J_P1=(c) but I_P2=(a), J_P2=(d) so one cannot avoid the mixed products.
        TwoGeneratingSet(I);
        gg:=Generators(I);
        assert #gg le 2;
        out:=Ideal(Order(I),[g^n : g in gg]);
        out`IsInvertible:=true;
        if assigned I`MultiplicatorRing then
            out`MultiplicatorRing:=MultiplicatorRing(I);
        end if;
        if assigned I`PrimesAbove then
            out`PrimesAbove:=PrimesAbove(I);
        end if;
        if assigned I`Factorization then
            out`Factorization:=< <fac[1],n*fac[2]> : fac in Factorization(I) >;
        end if;
        return out;
    end function;
    power_positive:=function(I, n)
        id := I;
        n0:=0;
        output := OneIdeal(S);
        bin_exp:=IntegerToSequence(n,2);
        for i in [1..#bin_exp] do
            if bin_exp[i] eq 1 then
                n0 +:=2^(i-1);
                is_def,In0:=IsDefined(I`KnownPowers,n0);
                if is_def then
                    output := In0;
                else
                    output *:= id;
                    I`KnownPowers[n0]:=output;
                end if;
            end if;
            if i lt #bin_exp then
                ni:=2^i;
                is_def,Ini:=IsDefined(I`KnownPowers,ni);
                if is_def then
                    id:=Ini;
                else
                    id := id*id; // I^(2^i)
                    I`KnownPowers[ni]:=id;
                end if;
            end if;
        end for;
        return output;
    end function;
    if not IsDefined(I`KnownPowers,n) then
        if n eq 0 then
            output:=OneIdeal(S);
        elif n eq 1 then
            output:=I;
        else
            if n gt 0 then
                if assigned I`IsInvertible and IsInvertible(I) then
                    output:=power_invertible(I,n);
                else
                    output:=power_positive(I,n);
                end if;
            end if;
            if n lt 0 then
                invI:=Inverse(I);
                if n eq -1 then
                    output:=invI;
                else
                    output:=power_invertible(invI,-n);
                end if;
            end if;
        end if;
        I`KnownPowers[n]:=output;
    end if;
    return I`KnownPowers[n];
end intrinsic;

/// Given a fractional ideal $I$ of the order $S$, returns $S \cap I$.
intrinsic 'meet'(I::AlgEtQIdl, S::AlgEtQOrd) -> AlgEtQIdl
{Given a fractional ideal I of the order S, returns S cap I.}
    return S meet I;
end intrinsic;

///ditto
intrinsic 'meet'(S::AlgEtQOrd,I::AlgEtQIdl) -> AlgEtQIdl
{ " } // "
    output := OneIdeal(S) meet I;
    return output;
end intrinsic;

all_but_one:=function(seq, op, one)
// Given a sequence seq of n elements, an associative and commutative operation op (a function of
// two arguments, e.g. func< I,J | I meet J >) and its neutral element one, returns rests and suf,
// where rests[i] is op of all the seq[j] with j ne i, and suf[i] is op of seq[i..n] for i >= 2
// (suf[1] is not computed and is one, as suf[n+1]). They come from the prefixes and the suffixes:
// 3n-6 operations for n >= 2, instead of n(n-2) when each rests[i] is computed from scratch, and
// never more.
    n:=#seq;
    suf:=[ one : i in [1..n+1] ];
    for i in [n..2 by -1] do
        suf[i]:=i eq n select seq[n] else op(seq[i],suf[i+1]);
    end for;
    if n eq 1 then
        return [ one ],suf;
    end if;
    pre:=[ seq[1] ]; // pre[i] is op of seq[1..i], needed up to n-1
    for i in [2..n-1] do
        Append(~pre,op(pre[i-1],seq[i]));
    end for;
    rests:=[ i eq 1 select suf[2] else i eq n select pre[n-1] else op(pre[i-1],suf[i+1]) : i in [1..n] ];
    return rests,suf;
end function;

intrinsic 'meet'(I::AlgEtQIdl, J::AlgEtQIdl) -> AlgEtQIdl
{Given two fractional ideals over the same order, returns their intersection.}
// this code is inspired by H.Cohen "Advanced Topics in ...", page 36.
// Note that the hnf in Magma is not the same as in the book. This is why the matrix M and P are
// taken in a slightly different way compared to the reference.
    require is_ideal_of(J,Order(I)): "The ideals must be over the same order.";
    if I subset J then
        return I;
    end if;
    if J subset I then
        return J;
    end if;
    // the ideal is created from the HNF of the intersection of the lattices (see meet_hnf)
    H,d:=meet_hnf(I,J);
    id:=ideal_from_hnf(Order(I),H,d);
    pass_primes(id,I,J,"meet");
    return id;
end intrinsic;

/// Given fractional ideals $I$ and $J$ over the same order returns their colon ideal $(I:J)$.
intrinsic ColonIdeal(I::AlgEtQIdl,J::AlgEtQIdl)->AlgEtQIdl
{Given fractional ideals I and J over the same order returns their colon ideal (I:J).}
    A:=Algebra(I);
    O := Order(I);
    require is_ideal_of(J,O) : "The ideals must be over the same order.";
    if num_gens(J) eq 1 then
        j:=Generators(J)[1];
        out:=(1/j)*I;
        return out;
    end if;
    // based on jv code
    // Since I is an O-module, x*J c I if and only if x*g is in I for every generator g of J over O.
    // The Z-basis of (I:J) is computed from integer matrices (see colon_dM in Lattices.m): the
    // inclusion matrix of I, and the multiplication matrices of generators of J (see
    // int_rep_matrices), which are taken in the form in which J has them:
    // - fewer than N stored generators (often only 2): their elements;
    // - otherwise J is generated by a Z-basis: the integer matrix of its working Z-basis (see
    //   zb_dM), or of the coordinates of its N stored generators if the Z-basis is not known. No
    //   element is created, e.g. for an ideal created from an HNF.
    // (I:J) is created from the integer matrix of its Z-basis, with no generators stored: they are
    // its working Z-basis, whose elements are created only when they are asked for (see
    // create_ideal).
    N:=AbsoluteDimension(A);
    if assigned J`Generators and #J`Generators lt N then
        l,Zs:=int_rep_matrices(J`Generators);
    else
        if assigned J`ZBasis then
            dJ,MJ:=zb_dM(J);
        else
            dJ,MJ:=int_matrix(MatrixAtoQ(J`Generators));
        end if;
        l,Zs:=int_rep_matrices(MJ : A:=A, d:=dJ);
    end if;
    e,W:=inclusion_matrix_int(I);
    det,M:=colon_dM(l,Zs,e,W);
    IJ:=create_ideal(O : Z:=zb_from_dM(A,det,M));
    assert2 IJ*J subset I;
    return IJ;
end intrinsic;

/// Given an order $\mathcal{O}$ and a fractional $\mathcal{O}$-ideal $J$, returns $(\mathcal{O}:J)$.
intrinsic ColonIdeal(O::AlgEtQOrd,J::AlgEtQIdl)->AlgEtQIdl
{Given an order O and a fractional O-ideal J, returns (O:J).}
    // (O:J) is stored in J when O is the order of J: IsInvertible computes it, and the callers
    // often need it again, e.g. NonGorensteinPrimes after IsGorenstein. It is an invariant of the
    // lattice of J and of O, as the attributes copied by 'eq' must be. The order of the stored
    // ideal is checked with IsIdentical, as for the stored extensions of an ideal (see extension).
    // Every call returns the stored ideal itself, which the callers may change (e.g. ShortElement
    // replaces its Z-basis by an LLL-reduced one, in SmallRepresentative; IsInvertible gives it J
    // as inverse): it stays (O:J), so the later calls get a valid output, maybe with another
    // Z-basis than the first one.
    if assigned J`ColonIdealOfOrder and IsIdentical(Order(J`ColonIdealOfOrder),O) then
        return J`ColonIdealOfOrder;
    end if;
    require is_ideal_of(J,O) : "The ideal J must be defined over the order O.";
    C:=ColonIdeal(OneIdeal(O), J);
    if IsIdentical(Order(J),O) then
        J`ColonIdealOfOrder:=C;
    end if;
    return C;
end intrinsic;

/// Given a fractional $\mathcal{O}$-ideal $I$ and an order $\mathcal{O}$, returns $(I:\mathcal{O})$.
intrinsic ColonIdeal(I::AlgEtQIdl,O::AlgEtQOrd)->AlgEtQIdl
{Given a fractional O-ideal I and an order O, returns (I:O).}
    require is_ideal_of(I,O) : "The ideal I must be defined over the order O.";
    return I; //since we require O=Order(I)
end intrinsic;

///## Invertibility and multiplicator ring
/// Let $I$ be a fractional $R$-ideal.
/// The `multiplicator ring` of $I$ is the biggest order $S$ such that $I$ is a fractional $S$-ideal.
/// It is easy to verify that the multiplicator ring of $I$ is the overorder $(I:I)$ of $R$.
/// We say that $I$ is `invertible` if $I\cdot (R:I) = R$.
/// If $I$ is invertible, we say that $(R:I)$ is its `inverse`.
/// This definition depends on the order of definition of $I$.
/// In fact, if $I$ is invertible then $R=(I:I)$.
/// If $R$ is the maximal order of the algebra, then every fractional $R$-ideal is invertible.

intrinsic IsInvertible(I::AlgEtQIdl) ->BoolElt
{Returns whether the fractional ideal is invertible in its order of definition.}
    if not assigned I`IsInvertible then
        O:=Order(I);
        if assigned I`IsPrime and I`IsPrime then
            // A prime P of O is invertible if and only if (P:P) = O: if P is not invertible then
            // P*P^-1 = P, so P^-1, which is strictly bigger than O, is contained in (P:P). One
            // colon ideal, compared by the index ((P:P) contains O), instead of the colon (O:P) and
            // the product P*(O:P): measurably faster. The order (P:P) is created only when it
            // is not O: creating it, with the lookup among the known orders, would cost more than
            // the colon.
            if assigned I`MultiplicatorRing then
                test:=I`MultiplicatorRing eq O;
            else
                C:=ColonIdeal(I,I);
                test:=Index(C) eq Index(O);
                if test then
                    I`MultiplicatorRing:=O;
                else
                    // the order (P:P) from the HNF of the colon, see MultiplicatorRing
                    H,d:=hnf_of(C);
                    I`MultiplicatorRing:=create_order(Algebra(I) : H:=H, d:=d);
                end if;
            end if;
            I`IsInvertible:=test;
        else
            COI:=ColonIdeal(O,I); // (O:I) is then stored in I, see ColonIdeal
            // I*(O:I) is contained in O, so it is O if and only if it has the same index. Its
            // lattice is spanned by the products of the generators of I with ZBasis((O:I)): the
            // index is read from the HNF of these products (see products_hnf), without creating the
            // ideal I*(O:I) (its generators, hash, and inclusion matrix for the membership of 1).
            // If I = O, which is cheap to see when the hash of I is known, then the HNF is not
            // needed (as for the product, which returns (O:I) for I = O).
            if assigned I`Hash and I`Hash eq myHash(OneIdeal(O)) then
                test:=true;
            else
                H,d:=products_hnf(Generators(I),COI);
                N:=Nrows(H);
                test:=&*[ H[i,i] : i in [1..N] ]/d^N eq Index(O);
            end if;
            assert2 test eq (One(O) in Ideal(O,Generators(I))*Ideal(O,ZBasis(COI))); // on copies
            I`IsInvertible:=test;
            if test then
                I`MultiplicatorRing:=O;
                COI`IsInvertible:=true;
                COI`MultiplicatorRing:=O;
                COI`Inverse:=I;
                I`Inverse:=COI;
            end if;
        end if;
    end if;
    return I`IsInvertible;
end intrinsic;

intrinsic Inverse(I::AlgEtQIdl) ->AlgEtQIdl
{Returns the inverse of an invertible fractional ideal, which must be invertible in its order of definition.}
    if not assigned I`Inverse and assigned I`InverseData then
        // the inverse is a^-1*C (see the attribute InverseData)
        a,C:=Explode(I`InverseData);
        Iinv:=(1/a)*C;
        Iinv`IsInvertible:=true;
        Iinv`MultiplicatorRing:=Order(I);
        Iinv`Inverse:=I;
        I`Inverse:=Iinv;
    end if;
    if not assigned I`Inverse then
        require IsInvertible(I) : "The ideal I must be invertible in its order of definition.";
    end if;
    if not assigned I`Inverse then // IsInvertible stores the inverse when it computes it
        O:=Order(I);
        COI:=ColonIdeal(O,I);
        COI`IsInvertible:=true;
        COI`MultiplicatorRing:=O;
        COI`Inverse:=I;
        I`Inverse:=COI;
    end if;
    return I`Inverse;
end intrinsic;

intrinsic MultiplicatorRing(I::AlgEtQIdl) -> AlgEtQOrd
{Returns the multiplicator ring of the given fractional ideal.}
    if not assigned I`MultiplicatorRing then
        R:=Order(I);
        if num_gens(I) eq 1 then
            I`MultiplicatorRing:=R;
        elif assigned R`IsMaximal and R`IsMaximal then
            I`MultiplicatorRing:=R;
        elif assigned I`IsInvertible and I`IsInvertible then
            I`MultiplicatorRing:=R;
        else
            // The lattice of (I:I) is closed under multiplication and contains 1: it is an order,
            // and no closure is needed. The order is created from the HNF of the lattice of the
            // colon ideal (see hnf_of in Lattices.m, which computes it from the integer matrix of
            // the Z-basis of the colon, and create_order in Ord.m): the elements of the Z-basis of
            // the colon are not created. If the order is already known, the known one is
            // returned; a new one has the LLL reduction of the HNF as working Z-basis.
            H,d:=hnf_of(ColonIdeal(I,I));
            I`MultiplicatorRing:=create_order(Algebra(I) : H:=H, d:=d);
        end if;
    end if;
    return I`MultiplicatorRing;
end intrinsic;

intrinsic MultiplicatorRing(R::AlgEtQOrd) -> AlgEtQOrd
{Returns the multiplicator ring of the order, that is, the order itself.}
    return R;
end intrinsic;


//----------
// On Sequences
//----------

/// Returns the sum $I_1+\dots+I_n$ of the fractional ideals $I_1,\dots,I_n$ in the sequence, which must not be empty and must consist of fractional ideals over the same order.
intrinsic '&+'(seq::SeqEnum[AlgEtQIdl])->AlgEtQIdl
{Returns the sum of the fractional ideals in the sequence, which must not be empty and must consist of fractional ideals over the same order.}
    require #seq gt 0 : "The sequence must not be empty.";
    S:=Order(seq[1]);
    require forall{ I : I in seq | is_ideal_of(I,S) } : "The ideals must be over the same order.";
    if &+[ num_gens(I) : I in seq ] le AbsoluteDimension(Algebra(S)) then
        // few generators: the ideal is created without computing its ZBasis
        return Ideal(S,&cat[ Generators(I) : I in seq ]);
    end if;
    // Ideal(S,gens) would compute the HNF of the #gens*dim products of the generators with
    // ZBasis(S). As a Z-module, the sum is spanned by the ZBasis of the summands: we use it when it
    // is known, and the products of the generators with ZBasis(S) for the other summands. The HNF
    // is the same, hence also ZBasis and Hash of the output. E.g. in WKICM the summands have a
    // known LLL-reduced ZBasis, which shares no element with the others, so the repeated generators
    // removed by Ideal are rare.
    // The summands with a known Z-basis contribute the integer matrix of its record (see
    // sum_of_lattices_hnf); for the others, the products of their generators with ZBasis(S).
    known:=[ I : I in seq | assigned I`ZBasis ];
    zgens:=[ Algebra(S) | ];
    for I in seq do
        if not assigned I`ZBasis then
            zgens cat:=[ g*s : g in Generators(I), s in ZBasis(S) ];
        end if;
    end for;
    H,d:=sum_of_lattices_hnf(known : extra:=zgens);
    return ideal_from_hnf(S,H,d);
end intrinsic;
// an analogous definition of &* seems to be very slow, probably because the number of generators
// grows too fast.

///## Random elements
/// A random element of a fractional ideal is a combination of the elements of its stored $\mathbb{Z}$-basis with random integer coefficients of bounded absolute value.

/// Returns a random element of the given fractional ideal with coefficients with respect to the stored $\mathbb{Z}$-basis bounded by `bd`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
intrinsic Random(I::AlgEtQIdl , bd::RngIntElt : ZeroDivisorsAllowed:=false ) -> AlgEtQElt
{Returns a random element of the given fractional ideal with coefficients with respect to the stored Z-basis bounded by bd. One can allow zero-divisors using the parameter ZeroDivisorsAllowed, which is set to false by default.}
    require bd gt 0 : "The bound bd must be a positive integer.";
    B := ZBasis(I);
    if ZeroDivisorsAllowed then
       elt:=DotProduct([ Random([-bd..bd]) : b in B ],B);
    else
        repeat
            elt:=DotProduct([ Random([-bd..bd]) : b in B ],B);
        until not IsZeroDivisor(elt);
    end if;
    return elt;
end intrinsic;

/// Returns a random element of the given fractional ideal. The coefficients with respect to the stored $\mathbb{Z}$-basis can be bounded by setting the parameter `CoeffRange`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
intrinsic Random(I::AlgEtQIdl : CoeffRange:=3, ZeroDivisorsAllowed:=false ) -> AlgEtQElt
{Returns a random element of the given fractional ideal. The coefficients with respect to the stored Z-basis can be bounded by setting the parameter CoeffRange. One can allow zero-divisors using the parameter ZeroDivisorsAllowed, which is set to false by default.}
      return Random(I,CoeffRange : ZeroDivisorsAllowed:=ZeroDivisorsAllowed);
end intrinsic;

///## Various properties of the ideals

/// Returns whether the fractional ideal is a product of ideals in the number fields defining the algebra, that is, whether its order of definition is a product of orders $S_i$ in these number fields. If so, it returns also the tuple of these ideals (over the orders $S_i$); otherwise the second value is the empty tuple.
intrinsic IsProductOfIdeals(I::AlgEtQIdl) -> BoolElt, Tup
{Returns whether the fractional ideal is a product of ideals in the number fields defining the algebra, that is, whether its order of definition is a product of orders S_i in these number fields. If so, it returns also the tuple of these ideals (over the orders S_i); otherwise the second value is the empty tuple.}
    if not assigned I`IsProductOfIdeals then
        // Over a product of orders every ideal is the product of its projections, as the
        // idempotents are in the order: Order(I) need not be the multiplicator ring of I.
        O:=Order(I);
        A:=Algebra(O);
        test,orders:=IsProductOfOrders(O);
        if test then
            nf,_,projs:=Components(A);
            zb:=ZBasis(I);
            ideals:=< ideal< orders[i] | [ projs[i](z) : z in zb ] > : i in [1..#orders] >;
            I`IsProductOfIdeals:=<true, ideals>;
        else
            I`IsProductOfIdeals:=<false,<>>;
        end if;
    end if;
    return Explode(I`IsProductOfIdeals);
end intrinsic;

coprime_integral:=function(I,J)
// Given integral ideals I and J over the same order S (not checked), returns whether I+J=S: the
// minimal integers are coprime, or 1 is in the lattice spanned by I and J, which is tested on the
// HNF of the sum (see sum_of_lattices_hnf), without creating the ideal I+J.
    if GCD(MinimalInteger(I),MinimalInteger(J)) eq 1 then
        return true;
    end if;
    H,d:=sum_of_lattices_hnf([I,J]);
    is_in:=CanChangeRing(MatrixAtoQ([One(Algebra(I))])*(d*crZQ(H)^-1),Integers()); // first value
    return is_in;
end function;

/// Given two integral ideals $I$ and $J$ over the same order $S$, returns whether $I+J=S$.
intrinsic IsCoprime(I::AlgEtQIdl,J::AlgEtQIdl) -> BoolElt
{Given two integral ideals I and J over the same order S, returns whether I+J=S.}
    require Algebra(I) cmpeq Algebra(J) : "The ideals must be in the same algebra.";
    S:=Order(J);
    require Order(I) eq S: "The ideals must be over the same order.";
    if I eq J then
        return I eq OneIdeal(S); // I+I = I
    end if;
    if assigned I`IsPrime and assigned J`IsPrime then
        if IsPrime(I) and IsPrime(J) then
            return true; //we already know that the ideals are distinct
        end if;
    end if;
    require IsIntegral(I) and IsIntegral(J): "The ideals must be integral.";
    // from the minimal integers, or from the HNF of the sum, without creating the ideal I+J
    return coprime_integral(I,J);
end intrinsic;

intrinsic IsIntegral(I::AlgEtQIdl) -> BoolElt
{Returns whether the given fractional ideal is integral in its order of definition.}
    if not assigned I`IsIntegral then
        S:=Order(I);
        I`IsIntegral:=I subset S;
    end if;
    return I`IsIntegral;
end intrinsic;

/// Given a fractional $S$-ideal $I$, returns the ideal $d*I$ and the integer $d$, where $d$ is the smallest positive integer such that $d\cdot I$ is integral in $S$. Compare with the intrinsic `SmallRepresentative`.
intrinsic MakeIntegral(I::AlgEtQIdl) -> AlgEtQIdl,RngIntElt
{Given a fractional S-ideal I, returns the ideal d*I and the integer d, where d is the smallest positive integer such that d*I is integral in S. Compare with SmallRepresentative.}
    if IsIntegral(I) then return I,1; end if;
    S:=Order(I);
    d:=LCM(&cat[ [Denominator(x_coord) : x_coord in x] : x in AbsoluteCoordinates(Generators(I),S)]);
    dI:=d*I;
    assert2 dI subset S;
    return dI, d;
end intrinsic;

intrinsic MinimalInteger(I::AlgEtQIdl) -> RngIntElt
{Returns the smallest positive integer contained in the given fractional ideal, which must be integral.}
    if not assigned I`MinimalInteger then
        if assigned I`IsPrime and I`IsPrime then
            // I meet Z = pZ, where [S:I] = p^f: no coordinates
            _,min:=IsPrimePower(Integers()!Index(Order(I),I));
        else
            require IsIntegral(I): "The ideal I must be integral.";
            min:=min_multiple_in(One(Algebra(I)),I);
        end if;
        assert2 min in I;
        I`MinimalInteger:=min;
    end if;
    return I`MinimalInteger;
end intrinsic;


coprime_rep_from_primes:=function(I,Iinv,zb,pp)
// Given an invertible fractional S-ideal I, its inverse Iinv, a short Z-basis zb of Iinv and the
// sequence pp of the primes of S containing an integral ideal J, returns x in Iinv, not a
// zero-divisor, such that x*I is coprime to J, that is, x is not in Q*Iinv for any Q in pp. It is
// built prime by prime, without the CRT (whose idempotents cost a CRT over all the primes each, too
// much when there are many primes):
//  - xs[k] is an element of Iinv not in pp[k]*Iinv;
//  - es[k] is a product of elements of S, one in each pp[j] with j ne k but not in pp[k], so es[k]
//    is in every pp[j] with j ne k and, pp[k] being prime, not in pp[k].
// Then x:=&+[ es[k]*xs[k] ] is congruent to es[k]*xs[k] modulo pp[k]*Iinv, and es[k]*xs[k] is not
// in pp[k]*Iinv: locally at pp[k], Iinv is generated by one element w (I is invertible), xs[k]=u*w
// with u a unit at pp[k], and es[k]*u is not in pp[k]. Finally x is replaced by a short element of
// its class modulo L:=(Q_1...Q_r)*Iinv, which does not change its class modulo any pp[k]*Iinv. The
// choices use only data which depend on the lattices (zb, which in CoprimeRepresentative depends
// only on Iinv, the minimal integers and the HNF bases of the primes), so the output depends only
// on I and pp.
    A:=Algebra(I);
    if #pp eq 0 then
        // J = S: any non-zero-divisor of Iinv works, for example its smallest positive integer
        return A!min_multiple_in(One(A),Iinv);
    end if;
    gI:=Generators(I);
    // x is in Q*Iinv if and only if x*g is in Q for every generator g of I, since I is invertible
    not_in_QIinv:=func< x,Q | exists{ g : g in gI | not x*g in Q } >;
    // xs[k] is an element of Iinv not in pp[k]*Iinv: it exists since pp[k]*Iinv ne Iinv
    xs:=[ [ z : z in zb | not_in_QIinv(z,Q) ][1] : Q in pp ];
    // An element of the prime P not in the prime Q ne P: the rational prime below P if Q is above
    // another one; otherwise an element of the HNF basis of P (whose entries are smaller than the
    // rational prime), which exists since P is not contained in Q.
    r:=#pp;
    ps:=[ MinimalInteger(P) : P in pp ];
    hnf_basis:=function(P)
        H,d:=hnf_of(P); // read from the hash of P, if it is known
        return MatrixQtoA(A,(1/d)*crZQ(H));
    end function;
    hnfs:=[ ps[j] in Remove(ps,j) select hnf_basis(pp[j]) else [] : j in [1..r] ]; // only if needed
    elt_in_not_in:=func< j,k | ps[j] ne ps[k] select A!ps[j] else [ z : z in hnfs[j] | not z in pp[k] ][1] >;
    if r eq 1 then
        x:=xs[1];
    else
        es:=[ &*[ elt_in_not_in(j,k) : j in [1..r] | j ne k ] : k in [1..r] ];
        x:=&+[ es[k]*xs[k] : k in [1..r] ];
    end if;
    // Adding an element of L does not change the class of x modulo any pp[k]*Iinv.
    L:=(&*pp)*Iinv;
    // with respect to the LLL reduction of the HNF of L, so that the short element depends only on
    // L
    x:=ShortElementModulo(x,L : Canonical:=true);
    if IsZeroDivisor(x) then
        // This can happen only if J has no prime in some component of A: then x is not determined
        // there modulo L. We add a multiple of the smallest positive integer y in L: x+t*y is a
        // zero-divisor for at most one t per component.
        y:=min_multiple_in(One(A),L);
        t:=1;
        while IsZeroDivisor(x+t*y) do
            t+:=1;
        end while;
        x:=x+t*y;
    end if;
    assert2 forall{ Q : Q in pp | not_in_QIinv(x,Q) };
    return x;
end function;

/// Given an invertible fractional ideal $I$ and an integral ideal $J$, defined over the same order, returns a unit $x$ of the parent algebra such that $x\cdot I$ is an integral fractional ideal coprime with $J$, together with the product $x\cdot I$. The output depends only on $I$ and $J$ (it is not random), and $x$ is a short element of $I^{-1}$, so $x\cdot I$ is small. If $I$ is already integral and coprime with $J$, then $x=1$, unless the vararg `MakeSmall` is set to true: then $x$ is always a short element of $I^{-1}$, so that $x\cdot I$ is small also in this case.
intrinsic CoprimeRepresentative(I::AlgEtQIdl,J::AlgEtQIdl : MakeSmall:=false) -> AlgEtQElt,AlgEtQIdl
{Given an invertible fractional ideal I and an integral ideal J, defined over the same order, returns a unit x of the parent algebra such that x*I is an integral fractional ideal coprime with J, together with the product x*I. The output depends only on I and J (it is not random), and x is a short element of I^-1, so x*I is small. If I is already integral and coprime with J, then x=1, unless the vararg MakeSmall is set to true: then x is always a short element of I^-1, so that x*I is small also in this case.}
    require IsIntegral(J) : "The ideal J must be integral.";
    S:=Order(I);
    require is_ideal_of(J,S): "The ideals must be over the same order.";
    A:=Algebra(I);
    // Let Q_1,...,Q_r be the primes of S containing J. For x in I^-1, x*I is integral, and x*I+J=S
    // if and only if x is not in Q_k*I^-1 for every k, that is, if and only if for every k some
    // x*g, with g a generator of I, is not in Q_k. We try candidates in a fixed order: 1 if I is
    // integral, then short elements of I^-1, from the LLL reduction of the HNF of I^-1, which
    // depends only on the lattice (see ZBasisLLLFromHNF).
    // If the primes of J are known (for example for the conductor, which shares them with
    // SingularPrimes) a candidate is tested with the memberships above; otherwise with
    // coprime_integral, which does not need them: J
    // is factored only if no candidate works (then x is built prime by prime, see
    // coprime_rep_from_primes), which can happen when there are many primes with small residue
    // fields.
    // x*I and J are coprime if MinimalInteger(x*I) and MinimalInteger(J) are: the test without the
    // primes starts from it, and so does the test of x = 1 with the primes. For x in I^-1, the
    // integer m is in x*I if and only if m*x^-1 is in I: so MinimalInteger(x*I) is the lcm of the
    // denominators of the coordinates of x^-1 in the Z-basis of I, read with the inclusion matrix
    // of I (computed once for all the candidates), without creating x*I, which is created only if
    // the minimal integers are not coprime. MinimalInteger(x*I) would compute the inclusion matrix
    // of each new ideal x*I (several times more expensive per candidate). The formula above and the
    // test of x = 1 by the minimal integers with the primes both gain in the computation of Picard
    // groups. Testing also the other candidates first by the minimal integers when the primes are
    // known was slower.
    one:=One(A); // created once: One(A) creates a new element at each call
    min_int_xI:=function(x)
        if x eq one then
            return MinimalInteger(I);
        end if;
        m:=min_multiple_in(1/x,I);
        assert2 m eq MinimalInteger(x*I); // on a new ideal x*I
        return m;
    end function;
    known_primes:=assigned J`PrimesAbove or assigned J`Factorization;
    if known_primes then
        pp:=PrimesAbove(J);
        is_good:=function(x)
            gI:=Generators(I);
            return forall{ Q : Q in pp | exists{ g : g in gI | not x*g in Q } };
        end function;
    else
        // x*I is integral by construction (x is 1 for an integral I, or in I^-1): no IsCoprime,
        // whose requires and the shortcut I eq J would cost an HNF and an inclusion per candidate
        is_good:=function(x)
            m:=min_int_xI(x);
            if GCD(m,MinimalInteger(J)) eq 1 then
                return true;
            end if;
            xI:=x eq one select I else x*I;
            xI`IsIntegral:=true;
            xI`MinimalInteger:=m; // so that coprime_integral does not compute it again
            return coprime_integral(xI,J);
        end function;
    end if;
    // x = 1 is tested first by the minimal integers also when the primes are known
    if not MakeSmall and IsIntegral(I) and
       (GCD(MinimalInteger(I),MinimalInteger(J)) eq 1 or is_good(one)) then
        x:=one;
    else
        Iinv:=Inverse(I); // cached
        // the LLL reduction of the HNF of Iinv, stored in Iinv: it depends only on the lattice
        zb:=ZBasisLLLFromHNF(Iinv);
        // the candidates are the elements of short_non_zero_divisors(zb,30), generated one at a
        // time: usually the first one works, and the others are not computed
        found:=false;
        more,z,state:=next_short_non_zero_divisor(zb,30,<0,1,0>);
        while more do
            if is_good(z) then
                x:=z;
                found:=true;
                break;
            end if;
            more,z,state:=next_short_non_zero_divisor(zb,30,state);
        end while;
        if not found then
            vprintf AlgEtQIdl,2: "CoprimeRepresentative: no candidate works, we build one prime by prime\n";
            x:=coprime_rep_from_primes(I,Iinv,zb,PrimesAbove(J));
        end if;
    end if;
    xI:=x eq one select I else x*I;
    assert2 IsIntegral(xI) and IsCoprime(xI,J) and not IsZeroDivisor(x);
    vprintf AlgEtQIdl,2: "CoprimeRepresentative:\n  I = %o\n  xI = %o\n",PrintSeqAlgEtQElt(ZBasis(I)),PrintSeqAlgEtQElt(ZBasis(xI));
    return x,xI;
end intrinsic;

/* TESTS

    printf "### Testing Ideals:";
    //AttachSpec("../spec");
    SetVerbose("AlgEtQIdl",1);
    SetAssertions(2);

    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    E1:=EquationOrder(A);
    E2:=ProductOfEquationOrders(A);
    for i in [1..100] do
        a:=Random(A);
        assert 1 eq #{Ideal(E1,a),a*E1,E1*a};
        assert 1 eq #{Ideal(E2,a),a*E2,E2*a};
        assert a*E2 eq E2!!(a*E1);
        assert E1!!(E2!!(a*E1)) ne a*E1;
        printf ".";
    end for;

    _:={ Random(E1)*E1 : i in [1..100] };
    _:=a*E1 + E1!!(a*E2);
    _:=&*[Random(E1)*E1 : i in [1..100]];
    _:=&*[(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    l:=[(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    assert forall{ I : I in l | not assigned I`ZBasis };
    assert forall{ I : I in l | I eq Ideal(E1,ZBasis(I))};
    assert forall{ I : I in l | assigned I`ZBasis };
    _:=&+[ i eq j select 1 else 0 : i,j in l ];
    I:=Ideal(E1,[Random(E1) : i in [1..100]]);
    J:=&*[I : i in [1..100]];
    JJ:=I^100;
    assert J eq JJ;
    _:=&meet[(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    assert forall{ I : I in [Random(E1)*E1 : i in [1..100]] | not IsProductOfIdeals(I)};
    printf ".";
    assert forall{ I : I in [Random(E2)*E2 : i in [1..100]] | IsProductOfIdeals(I)};
    // also for an ideal over a product order which is not its multiplicator ring
    I:=Conductor(E2);
    test,comps:=IsProductOfIdeals(I);
    assert test and MultiplicatorRing(I) ne E2 and Ideal(E2,comps) eq I;
    _:=[TraceDualIdeal(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    _:=[IsIntegral(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    _:=[MakeIntegral(Random(E1)*E1+Random(E1)*E1) : i in [1..100]];
    printf ".";

    ids:=[ Ideal(E1,[Random(E1) : i in [1..10]]) : i in [1..200]];
    _:=&meet(ids);
    rr:=[ResidueRing(E1,I) : I in ids ];
    cc:=[ ColonIdeal(I,J) : I,J in ids[1..10]  ];
    for I in ids do
        x:=Random(I);
        abs:=AbsoluteCoordinates(x,I);
        assert abs eq AbsoluteCoordinates([x],I)[1];
        assert x eq DotProduct(abs,ZBasis(I));
    end for;

    O:=MaximalOrder(A);
    test,O_prod:=IsProductOfOrders(O);
    assert test;
    for i in [1..100] do
        _:=Ideal(O,<ideal< O_prod[i] | [Random(O_prod[i],3): j in [1..3]]> : i in [1..#O_prod] >);
        printf ".";
    end for;

    ids:=[ Ideal(E1,[Random(E1) : i in [1..10]]) : i in [1..20]];
    cc2:=[ TraceDualIdeal(TraceDualIdeal(I)*J) : I,J in ids  ];
    cc:=[ ColonIdeal(I,J) : I,J in ids  ];
    assert cc eq cc2;
    printf ".";

    // testing KnownPowers
    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    E1:=EquationOrder(A);
    I:=Conductor(E1);
    assert not IsInvertible(I);
    _:=I^2;
    is_def,I2:=IsDefined(I`KnownPowers,2);
    assert is_def and I2 eq I*I;
    _:=I^5;
    is_def,I4:=IsDefined(I`KnownPowers,4);
    assert is_def and I4 eq (I*I)*(I*I);
    is_def,I5:=IsDefined(I`KnownPowers,5);
    assert is_def and I5 eq (I*I)*(I*I)*I;
    printf ".";

    // testing Hash: sets, indexed sets and associative arrays of ideals, also when the hash values
    // collide
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^4+16)*(x^4-x^2+4));
    E:=EquationOrder(A);
    SetSeed(1);
    ids:=[]; // distinct ideals
    seen:={};
    while #ids lt 60 do
        I:=Ideal(E,[ A!Random(E,3) : i in [1..2] ]);
        if not myHash(I) in seen then
            Include(~seen,myHash(I));
            Append(~ids,I);
        end if;
    end while;
    assert #Seqset(ids) eq #ids and #{@ I : I in ids @} eq #ids;
    // copies: the same ideals, as new objects whose hash is computed in different ways
    copies1:=[ Ideal(E,ZBasis(I)) : I in ids ]; // computed later, by myHash
    // computed at creation
    copies2:=[ Ideal(E,ZBasis(I) cat [ZBasis(I)[1]+ZBasis(I)[2]]) : I in ids ];
    copies3:=[ (1/2)*(2*I) : I in ids ];
    assert forall{ i : i in [1..#ids] | Hash(copies1[i]) eq Hash(ids[i]) and Hash(copies2[i]) eq Hash(ids[i])
                                        and Hash(copies3[i]) eq Hash(ids[i]) };
    X:={@ I : I in ids @};
    assert forall{ i : i in [1..#ids] | Index(X,copies1[i]) eq i and copies2[i] in X and copies3[i] in X };
    assert #Seqset(ids cat copies1 cat copies2 cat copies3) eq #ids;
    AA:=AssociativeArray();
    for i in [1..#ids] do AA[ids[i]]:=i; end for;
    assert #Keys(AA) eq #ids;
    assert forall{ i : i in [1..#ids] | AA[copies1[i]] eq i and AA[copies2[i]] eq i and AA[copies3[i]] eq i };
    printf ".";
    // Forced collisions: all the copies get the same hash value, stored in the attribute HashValue.
    for I in copies1 cat copies2 do J:=I; J`HashValue:=0; end for; // J and I are the same object
    assert #{ Hash(I) : I in copies1 cat copies2 } eq 1;
    assert #Seqset(copies1) eq #ids;
    assert #Seqset(copies1 cat copies2) eq #ids;
    X:={@ I : I in copies1 @};
    assert forall{ i : i in [1..#ids] | Index(X,copies2[i]) eq i };
    AA:=AssociativeArray();
    for i in [1..#ids] do AA[copies1[i]]:=i; end for;
    assert #Keys(AA) eq #ids;
    assert forall{ i : i in [1..#ids] | AA[copies2[i]] eq i };
    printf ".";

    // testing that eq does not copy the working Z-basis (with the flag lll) to an ideal which has
    // one
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^8+16);
    E:=EquationOrder(A);
    SetSeed(2);
    I:=Ideal(E,[ A!Random(E,50) : i in [1..3] ]);
    J:=Ideal(E,Generators(I));
    MJ:=Matrix([ AbsoluteCoordinates(z) : z in ZBasis(J) ]); // an HNF basis...
    assert LLL(MJ) ne MJ; // ...which is not LLL-reduced
    ZBasisLLL(I);
    assert I`ZBasis`lll;
    assert J eq I;
    assert not J`ZBasis`lll;
    ZBasisLLL(J);
    MJ:=Matrix([ AbsoluteCoordinates(z) : z in ZBasis(J) ]);
    assert LLL(MJ) eq MJ;
    printf ".";

    // I*J for ideals with few and many generators, with and without a known Z-basis: when the
    // products of the generators are more than the dimension, '*' computes the Z-basis from the
    // products of the generators of one ideal with a Z-basis of the other. We compare with the
    // ideal generated by the products of the generators.
    for f in [ x^4+16, (x^2+5)*(x^3-2) ] do
        A:=EtaleAlgebra(f);
        dim:=Dimension(A);
        for S in [ EquationOrder(A), MaximalOrder(A) ] do
            ids:=[ Ideal(S,[ Random(S,20) : i in [1..k] ]) : k in [2,2,3,dim,dim+1,dim+3] ];
            for i in [1,3,4] do
                _:=ZBasis(ids[i]);
            end for;
            ZBasisLLL(ids[5]);
            for I,J in ids do
                gens:=[ i*j : i in Generators(I), j in Generators(J) ];
                IJ:=I*J;
                assert IJ eq Ideal(S,gens) and #ZBasis(IJ) eq dim;
                assert forall{ g : g in gens | g in IJ };
            end for;
            assert forall{ I : I in ids[1..3] | (I*I)*I eq I*(I*I) and I^3 eq (I*I)*I };
            // I+J: when the generators are more than the dimension, '+' computes the Z-basis from
            // ZBasis(I) and ZBasis(J). We compare with the ideal generated by the generators: same
            // HNF, hence same ZBasis and Hash.
            for I,J in ids do
                gens:=Generators(I) cat Generators(J);
                IpJ:=I+J;
                K:=Ideal(S,gens);
                assert IpJ eq K and myHash(IpJ) eq myHash(K) and #ZBasis(IpJ) eq dim;
                assert forall{ g : g in gens | g in IpJ };
                assert I subset IpJ and J subset IpJ;
            end for;
            // the same for &+, on the first k ideals
            for k in [1..#ids] do
                gens:=&cat[ Generators(I) : I in ids[1..k] ];
                IpJ:=&+ids[1..k];
                K:=Ideal(S,gens);
                assert IpJ eq K and myHash(IpJ) eq myHash(K) and #ZBasis(IpJ) eq dim;
                assert forall{ I : I in ids[1..k] | I subset IpJ };
            end for;
        end for;
        printf ".";
    end for;

    // The Z-bases computed from the products of generators with a Z-basis (by '*' when the
    // products of the generators are more than the dimension, by ZBasis for an ideal with several
    // generators, by Ideal with more generators than the dimension) are computed from integer
    // matrices, without the products: they are the HNF basis of the products, as computed here
    // from their coordinates, and the generators of the ideals created with them. Also for
    // fractional ideals, orders with a Z-basis with denominators, ideals with and without a known
    // Z-basis.
    hnf_coords:=function(elts)
        Q:=Matrix([ AbsoluteCoordinates(z) : z in elts ]);
        d:=Denominator(Q);
        H:=HermiteForm(ChangeRing(d*Q,Integers()));
        return [ [ c/d : c in Eltseq(H[i]) ] : i in [1..Ncols(H)] ];
    end function;
    for f in [ x^4+16, (x^2+5)*(x^3-2), (x^2+23)*(x^2+92) ] do
        A:=EtaleAlgebra(f);
        dim:=Dimension(A);
        O:=MaximalOrder(A);
        for S in [ EquationOrder(A), O, Order([ One(A) ] cat [ 2*z : z in ZBasis(O) ]) ] do
            // random elements of the product of the primes above 30, so that the ideals are proper
            // (random elements of S often generate S)
            P30:=&*PrimesAbove(Ideal(S,[ A!30 ]));
            gss:=[ [ Random(P30,20) : i in [1..k] ] : k in [2,3,dim,dim+2] ];
            gss cat:=[ [ g/3 : g in gs ] : gs in gss[1..2] ]; // fractional ideals
            for gs in gss do
                I:=Ideal(S,gs);
                if #Generators(I) gt 1 and not assigned I`ZBasis then
                    assert [ AbsoluteCoordinates(z) : z in ZBasis(I) ] eq hnf_coords([ g*s : g in gs, s in ZBasis(S) ]);
                end if;
                if #gs gt dim then
                    assert assigned I`ZBasis and Generators(I) eq ZBasis(I);
                    assert [ AbsoluteCoordinates(z) : z in ZBasis(I) ] eq hnf_coords([ g*s : g in gs, s in ZBasis(S) ]);
                end if;
            end for;
            // fresh ideals for each product, with a Z-basis (HNF, LLL-reduced, or x times the
            // one of another ideal) or without
            mk:=function(gs,k)
                I:=Ideal(S,gs);
                if k eq 2 then
                    _:=ZBasis(I);
                elif k eq 3 then
                    ZBasisLLL(I);
                elif k eq 4 then
                    ZBasisLLL(I); I:=(gs[1]+1)*I;
                end if;
                return I;
            end function;
            count:=0; // the products computed from the integer matrices
            for gsI,gsJ in gss, k in [1..4] do
                I:=mk(gsI,k); J:=mk(gsJ,5-k);
                gI:=Generators(I); gJ:=Generators(J);
                IJ:=I*J;
                // '*' returns the other ideal if one of them is S
                if #gI gt 1 and #gJ gt 1 and #gI*#gJ gt dim and I ne OneIdeal(S) and J ne OneIdeal(S) then
                    assert assigned IJ`ZBasis and IJ`ZBasis`hnf and Generators(IJ) eq ZBasis(IJ);
                    assert [ AbsoluteCoordinates(z) : z in ZBasis(IJ) ] eq hnf_coords([ g*z : g in gI, z in ZBasis(J) ]);
                    assert myHash(IJ) eq myHash(Ideal(S,[ i*j : i in gI, j in gJ ]));
                    count+:=1;
                end if;
            end for;
            assert count gt 50;
        end for;
        printf ".";
    end for;

    // IsCoprime(I,I) holds only for I = S. An ideal needs a generator, and a single generator
    // cannot be a zero-divisor.
    A:=EtaleAlgebra((x^2+5)*(x^3-2));
    S:=EquationOrder(A);
    assert IsCoprime(OneIdeal(S),OneIdeal(S));
    P:=PrimesAbove(Ideal(S,[A!2]))[1];
    assert not IsCoprime(P,P);
    // IsCoprime from the HNF of the sum (see coprime_integral), on copies of the primes above 2
    // and 3 and of their products, which are not marked prime: minimal integers not coprime
    pp:=PrimesAbove(Ideal(S,[A!6]));
    ids:=[ Ideal(S,Generators(Q)) : Q in pp ] cat [ Ideal(S,Generators(Q*R)) : Q, R in pp ];
    assert #pp ge 3 and not exists{ I : I in ids | assigned I`IsPrime };
    for I, J in ids do
        assert IsCoprime(I,J) eq (I+J eq OneIdeal(S));
    end for;
    idem:=OrthogonalIdempotents(A)[1];
    for gens in [ [], [idem], [idem,idem] ] do
        test:=false;
        try
            _:=Ideal(S,gens);
        catch err
            test:=true;
        end try;
        assert test;
    end for;
    I:=Ideal(S,[idem,One(A)]); // several generators, some of which zero-divisors, are fine
    assert idem in I and One(A) in I and #ZBasis(I) eq Dimension(A);
    printf ".";
    // 'eq' copies the ZBasis of an ideal together with the attributes that depend on it
    I:=Ideal(S,[Random(S,100) : i in [1..2]]);
    ZBasisLLL(I);
    J:=Ideal(S,Generators(I));
    assert not assigned J`ZBasis;
    assert I eq J;
    assert ZBasis(J) eq ZBasis(I) and J`ZBasis`lll;
    printf ".";

    // CoprimeRepresentative: x*I is integral and coprime to J, x is not a zero-divisor, and the
    // output does not depend on the random state nor on the stored Z-basis of I. For J the
    // conductor (its primes are known, shared with SingularPrimes: tested with memberships), a copy
    // of it (primes not known: tested with coprime_integral), and J = S.
    check_coprime_rep:=procedure(I,J)
        x,xI:=CoprimeRepresentative(I,J);
        assert xI eq x*I and IsIntegral(xI) and IsCoprime(xI,J) and not IsZeroDivisor(x);
        SetSeed(7);
        I2:=Ideal(Order(I),[ 2*z : z in ZBasis(I) ] cat ZBasis(I)); // equal to I, another Z-basis
        assert I2 eq I;
        x2:=CoprimeRepresentative(I2,J);
        assert x2 eq x;
        SetSeed(1);
    end procedure;
    for f in [ (x^2+5)*(x^3-2000), x^4-1000*(x^3+x^2+x+1) ] do
        A:=EtaleAlgebra(f);
        E:=EquationOrder(A);
        F:=Conductor(E);
        _:=SingularPrimes(E); // the primes of F are stored in F (see SingularPrimes)
        assert assigned F`PrimesAbove;
        F2:=Ideal(E,ZBasis(F)); // equal to F, its primes are not known
        s:=1;
        ids:=[];
        while #ids lt 6 do
            gs:=[];
            for k in [1..2] do
                cs:=[];
                for i in [1..Dimension(A)] do
                    s:=(48271*s) mod (2^31-1);
                    Append(~cs,(s mod 7)-3);
                end for;
                Append(~gs,DotProduct(cs,AbsoluteBasis(A)));
            end for;
            if not IsZeroDivisor(gs[1]) then // then gs spans a lattice of full rank
                I:=Ideal(E,gs);
                if IsInvertible(I) then
                    Append(~ids,I);
                end if;
            end if;
        end while;
        for I in ids do
            for J in [ F, F2, OneIdeal(E) ] do
                check_coprime_rep(I,J);
            end for;
        end for;
        printf ".";
    end for;
    // The construction prime by prime, used when no candidate works: in a product of four imaginary
    // quadratic fields where 2 splits, J = 2O has eight primes of norm 2, so a candidate works with
    // probability 1/256 and the candidates usually all fail. With J = 6O, there are also five
    // primes above 3.
    A:=EtaleAlgebra([ NumberField(x^2-x+k) : k in [2,4,6,8] ]);
    O:=MaximalOrder(A);
    J:=2*O;
    assert #PrimesAbove(J) eq 8;
    // the primes above 2 are principal only in Q(sqrt(-7)), the first component
    np:=[ P : P in PrimesAbove(J) | not IsPrincipal(P) ];
    assert #np eq 6;
    for I in [ J, J^2, np[1], np[1]*np[3]^2 ] do
        check_coprime_rep(I,J);
    end for;
    J6:=6*O;
    assert #PrimesAbove(J6) eq 13;
    for I in [ J6, np[2], np[2]*PrimesAbove(3*O)[1] ] do
        check_coprime_rep(I,J6);
    end for;
    printf ".";

    // MakeSmall: for an integral ideal coprime to J, x = 1 by default, and a short element of I^-1
    // with MakeSmall; the postconditions hold in both cases, and the output does not depend on the
    // seed.
    E:=EquationOrder(EtaleAlgebra(x^4-1000*x^3-1000*x^2-1000*x-1000));
    F:=Conductor(E);
    _:=SingularPrimes(E);
    I:=Ideal(E,[ (ZBasis(E)[2]+3)^4, ZBasis(E)[3]+7 ])^3;
    if IsCoprime(I,F) then
        x1,xI1:=CoprimeRepresentative(I,F);
        assert x1 eq One(Algebra(E)) and IsIdentical(xI1,I);
    end if;
    xs,xIs:=CoprimeRepresentative(I,F : MakeSmall:=true);
    assert xIs eq xs*I and IsIntegral(xIs) and IsCoprime(xIs,F) and not IsZeroDivisor(xs);
    SetSeed(7);
    I2:=Ideal(E,ZBasis(I));
    assert CoprimeRepresentative(I2,F : MakeSmall:=true) eq xs;
    SetSeed(1);
    printf ".";

    // ColonIdeal: the same Z-basis as with the rational computation used in earlier versions (the
    // denominator of the rational matrix M, and the inverse of a rational matrix), on pairs of
    // ideals of equation and maximal orders, in a product of fields and in K x K, also with a big
    // index.
    old_colon_zbasis:=function(I,J)
        A:=Algebra(I);
        mIinv:=Matrix([ AbsoluteCoordinates(z) : z in ZBasis(I) ])^-1;
        M:=VerticalJoin([ Transpose(RepresentationMatrix(g)*mIinv) : g in Generators(J) ]);
        d:=Denominator(M);
        H:=HermiteForm(ChangeRing(d*M,Integers()));
        H:=RowSubmatrix(H,1,Ncols(H));
        P:=Transpose((1/d)*ChangeRing(H,Rationals()))^-1;
        return [ &+[ P[r,i]*AbsoluteBasis(A)[i] : i in [1..Ncols(P)] ] : r in [1..Nrows(P)] ];
    end function;
    K:=NumberField(x^4+x^2+529);
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2000)), EtaleAlgebra([K,K]) ] do
        for S in [ EquationOrder(A), MaximalOrder(A) ] do
            s:=1;
            ids:=[];
            while #ids lt 5 do
                gs:=[];
                for k in [1..2] do
                    cs:=[];
                    for i in [1..Dimension(A)] do
                        s:=(48271*s) mod (2^31-1);
                        Append(~cs,(s mod 7)-3);
                    end for;
                    Append(~gs,DotProduct(cs,AbsoluteBasis(A)));
                end for;
                if not IsZeroDivisor(gs[1]) then
                    Append(~ids,Ideal(S,gs));
                end if;
            end while;
            Append(~ids,ids[1]*ids[2]*ids[3]^3); // a big index
            // the same ideals, given with 3 generators
            ids:=[ Ideal(S,Generators(I) cat [ZBasis(I)[1]+ZBasis(I)[2]]) : I in ids ] cat ids;
            for I,J in ids do
                if #Generators(J) gt 1 then
                    assert ZBasis(ColonIdeal(I,J)) eq old_colon_zbasis(I,J);
                end if;
            end for;
            printf ".";
        end for;
    end for;

    // ColonIdeal takes generators of J in the form in which J has them: fewer than dim stored
    // generators as elements; a Z-basis by its integer matrix, for an ideal created from an HNF
    // (which has no stored generators), also after ZBasisLLL; dim stored generators without a
    // Z-basis by their coordinates. In each form, and for I in each form, the Z-basis is the one
    // of the rational computation above, and it is what Generators returns; also in an algebra
    // where the representation matrices of the absolute basis have denominators (a defining
    // polynomial which is not monic). The same forms for x*I: its Z-basis is x times the one of
    // I, and it is the ideal generated by x times the generators of I.
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2000)), EtaleAlgebra(x^8+16),
               EtaleAlgebra([ NumberField(3*x^2-2), NumberField(x^3-5) ]) ] do
        dim:=AbsoluteDimension(A);
        O:=MaximalOrder(A);
        nzd:=function(g)
            while IsZeroDivisor(g) do
                g+:=One(A);
            end while;
            return g;
        end function;
        for R in [ Order([ One(A) ] cat [ 6*z : z in ZBasis(O) ]), O ] do
            zb:=ZBasis(R);
            g1:=nzd(zb[2]+3*zb[dim]); g2:=nzd(5*zb[1]-zb[3]); g3:=nzd(g1+2*g2);
            forms:=function()
            // the same two ideals in five forms each
                out:=[];
                for gs in [ [ g1/3, g2 ], [ 7*g3, g1*g2 ] ] do
                    J1:=Ideal(R,gs);
                    J2:=Ideal(R,gs); _:=ZBasis(J2);
                    more:=gs cat [ gs[2]*z+gs[1] : z in zb ]; // more than dim: created from an HNF
                    J3:=Ideal(R,more);
                    J4:=Ideal(R,more); ZBasisLLL(J4);
                    J5:=Ideal(R,ZBasis(J3));
                    assert #J1`Generators eq 2 and not assigned J1`ZBasis and assigned J2`ZBasis;
                    assert not assigned J3`Generators and not assigned J4`Generators and J4`ZBasis`lll;
                    assert #J5`Generators eq dim and not assigned J5`ZBasis;
                    out cat:=[ J1, J2, J3, J4, J5 ];
                end for;
                return out;
            end function;
            Is:=forms();
            for iI in [1..#Is] do
                I:=Is[iI];
                Js:=forms(); // new ones: old_colon_zbasis computes the Z-basis of I
                for J in Js do
                    C:=ColonIdeal(I,J);
                    assert ZBasis(C) eq old_colon_zbasis(I,J) and Order(C) eq R;
                    assert Generators(C) eq ZBasis(C); // none stored at creation
                end for;
            end for;
            for I in forms() do
                for y in [ g3, g1/5, A!(2/3) ] do
                    had_zb:=assigned I`ZBasis;
                    J:=y*I;
                    assert assigned J`ZBasis eq had_zb;
                    if had_zb then
                        assert ZBasis(J) eq [ y*z : z in ZBasis(I) ];
                    end if;
                    assert J eq Ideal(R,[ y*g : g in Generators(I) ]);
                end for;
            end for;
            printf ".";
        end for;
    end for;

    // Conductor: its multiplicator ring is the maximal order, stored when it is computed, and it is
    // invertible only for the maximal order. A copy computes the multiplicator ring from scratch.
    for f in [ (x^2+5)*(x^3-2000), x^4-1000*x^3-1000*x^2-1000*x-1000 ] do
        A:=EtaleAlgebra(f);
        E:=EquationOrder(A);
        O:=MaximalOrder(A);
        F:=Conductor(E);
        assert assigned F`MultiplicatorRing and F`MultiplicatorRing eq O and not F`IsInvertible;
        F2:=Ideal(E,ZBasis(F));
        assert MultiplicatorRing(F2) eq O and not IsInvertible(F2);
        assert Conductor(O) eq OneIdeal(O) and IsInvertible(Conductor(O));
    end for;
    printf ".";

    // products with the unit ideal, and attributes kept by T!!I
    A:=EtaleAlgebra((x^2+5)*(x^2+7));
    E:=EquationOrder(A);
    O:=MaximalOrder(A);
    pi:=PrimitiveElement(A);
    I:=Ideal(E,[ 2*pi+1, 3*pi^2 ]);
    assert IsIdentical(I*OneIdeal(E),I) and IsIdentical(OneIdeal(E)*I,I) and IsIdentical(I*Ideal(E,One(A)),I);
    S1:=Ideal(E,ZBasis(E)); // the unit ideal, given by a Z-basis: the product is computed
    assert S1*I eq I and I*S1 eq I;
    J:=O!!I;
    _:=Index(J); _:=MinimalInteger(J); _:=AbsoluteCoordinates([One(A)],J);
    J2:=E!!J;
    assert assigned J2`Index and assigned J2`ZBasis`Minv and not assigned J2`MinimalInteger;
    assert J2`Index eq Index(Ideal(E,ZBasis(J)));
    assert J2 eq Ideal(E,ZBasis(J)) and AbsoluteCoordinates([One(A)],J2) eq AbsoluteCoordinates([One(A)],J);
    // ..also the hash and the multiplicator ring, which depend only on the lattice (copy_attributes
    // with ideal_lattice_invariants): those of a new ideal with the same lattice
    _:=Hash(J); _:=MultiplicatorRing(J);
    J3:=E!!J; F:=Ideal(E,ZBasis(J));
    assert J3`Hash eq myHash(F) and J3`HashValue eq Hash(F) and J3`MultiplicatorRing eq MultiplicatorRing(F);
    // OneIdeal(S) has the Z-basis of S and its index, also for an order created without the closure
    S:=Order(ZBasis(O) : Check:=0, CheckIsKnownOrder:=false); _:=Index(S);
    U:=OneIdeal(S);
    assert assigned U`ZBasis and assigned U`Index and ZBasis(U) eq ZBasis(S);
    assert U`Index eq Index(Ideal(S,ZBasis(S))) and myHash(U) eq myHash(Ideal(S,ZBasis(S)));
    printf ".";

    // T!!I for orders T and Order(I) not contained in each other: the result is I*T
    A:=EtaleAlgebra(x^2-2); O:=MaximalOrder(A); r:=PrimitiveElement(A);
    S:=Order([2*r]); T:=Order([3*r]); // S*T = O
    assert not S subset T and not T subset S;
    assert T!!OneIdeal(S) eq Ideal(T,ZBasis(O));
    I:=Ideal(S,[One(A),2*r]); _:=IsInvertible(I);
    assert MultiplicatorRing(T!!I) eq O;
    // x*I is refused for a zero-divisor x
    A:=EtaleAlgebra((x^2+5)*(x^2+7)); E:=EquationOrder(A); pi:=PrimitiveElement(A);
    I:=Ideal(E,[A!2,pi]); _:=ZBasis(I); e1:=OrthogonalIdempotents(A)[1];
    failed:=false; try _:=e1*I; catch e failed:=true; end try; assert failed;
    printf ".";
    // generators which do not span a lattice of full rank
    A:=EtaleAlgebra((x^2+5)*(x^2+7)); E:=EquationOrder(A); e1:=OrthogonalIdempotents(A)[1];
    failed:=false; try _:=Ideal(E,[e1,2*e1]); catch e failed:=true; end try; assert failed;
    printf ".";
    // subset and Index across orders: only the algebra must be the same
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); E:=Order([2*i]);
    // OneIdeal(O) is generated by 1, which is in E, but O is not contained in E: the generators of
    // an ideal over another order do not suffice
    assert not OneIdeal(O) subset OneIdeal(E);
    assert OneIdeal(E) subset OneIdeal(O);
    assert Index(OneIdeal(O),OneIdeal(E)) eq 2 and Index(O,OneIdeal(E)) eq 2;
    assert OneIdeal(E) subset O and not OneIdeal(O) subset E and not O subset OneIdeal(E);
    I:=Ideal(E,[A!3]); J:=Ideal(O,[A!3]); // 3E = 3Z+6iZ and 3O = 3Z+3iZ
    assert I subset J and not J subset I and Index(J,I) eq 2;
    // the memberships of all the elements at once agree with the elements one by one
    A:=EtaleAlgebra((x^2+5)*(x^3-2)); E:=EquationOrder(A); O:=MaximalOrder(A);
    s:=48271;
    for k in [1..30] do
        s:=48271*s mod (2^31-1);
        y:=&+[ ((s div 7^j) mod 7 - 3)*b/((s mod 3)+1) : j->b in AbsoluteBasis(A) ];
        P:=PrimesAbove(((s mod 5)+2)*OneIdeal(E))[1];
        assert (y in P) eq forall{ c : c in AbsoluteCoordinates(y,P) | IsCoercible(Integers(),c) };
        assert (y in E) eq forall{ c : c in AbsoluteCoordinates([y],E)[1] | IsCoercible(Integers(),c) };
    end for;
    printf ".";
    // meet reads the HNF from the hash when it is known: the same intersection as from fresh copies
    // without a hash (Ideal and Order with dim elements and Check:=0 compute none)
    A:=EtaleAlgebra((x^2+5)*(x^3-2)); E:=EquationOrder(A); O:=MaximalOrder(A);
    ids:=[ PrimesAbove(p*OneIdeal(E))[1] : p in [2,3,5] ] cat [ Conductor(E), 6*OneIdeal(E) ];
    for I,J in ids do
        IJ:=I meet J;
        I0:=Ideal(E,ZBasis(I)); J0:=Ideal(E,ZBasis(J));
        assert not assigned I0`Hash and not assigned J0`Hash;
        IJ0:=I0 meet J0;
        assert ZBasis(IJ) eq ZBasis(IJ0) or (IJ eq I or IJ eq J);
        assert IJ eq IJ0;
    end for;
    oo:=[ E, O, Order(ZBasis(E) cat [ 2*z : z in ZBasis(O) ]), Order(ZBasis(E) cat [ 3*z : z in ZBasis(O) ]) ];
    for S,T in oo do
        assert (S meet T) eq (Order(ZBasis(S) : Check:=0) meet Order(ZBasis(T) : Check:=0));
    end for;
    printf ".";
    // IsInvertible of a prime (marked prime): the test (P:P) eq Order(P) gives the same answer as
    // the general test on a copy which is not marked, and the multiplicator ring it stores is
    // correct
    _<x>:=PolynomialRing(Integers());
    for f in [ (x^2+5)*(x^2+7), x^4+16, x^6+3*x^5+99*x^2+2997 ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A);
        for S in OverOrders(E) do
            for P in PrimesAbove(6*OneIdeal(S)) do
                P1:=Ideal(S,ZBasis(P)); P1`IsPrime:=true;
                P2:=Ideal(S,ZBasis(P));
                assert IsInvertible(P1) eq IsInvertible(P2);
                assert P1`MultiplicatorRing eq MultiplicatorRing(Ideal(S,ZBasis(P)));
            end for;
        end for;
    end for;
    printf ".";
    // The multiplicator ring computed from the colon ideal (I:I), by MultiplicatorRing and by
    // IsInvertible of a prime: the order with the lattice of (I:I), the largest one over which I is
    // an ideal. IsInvertible of a prime stores the order of the prime itself (the same object, also
    // for an order which is not among the known ones) when the prime is invertible.
    for f in [ (x^2+5)*(x^2+7), x^6+3*x^5+99*x^2+2997 ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A);
        oo:=OverOrders(E);
        E2:=Order(ZBasis(E) : Check:=0, CheckIsKnownOrder:=false); // equal to E, not a known order
        for S in [ E, E2 ] do
            ids:=[ Ideal(S,ZBasis(S!!OneIdeal(T))) : T in oo ] cat [ Ideal(S,ZBasis(P)) : P in PrimesAbove(6*OneIdeal(E)) ];
            primes:=[ Ideal(S,ZBasis(P)) : P in PrimesAbove(6*OneIdeal(E)) ];
            for i in [1..#primes] do
                P:=primes[i]; // an attribute cannot be assigned to a loop variable
                P`IsPrime:=true;
                inv:=IsInvertible(P); // it stores the multiplicator ring
                assert assigned P`MultiplicatorRing and inv eq IsIdentical(P`MultiplicatorRing,S);
            end for;
            for I in ids cat primes do
                M:=MultiplicatorRing(I);
                C:=ColonIdeal(I,I);
                assert myHash(M) eq myHash(C) and (M eq S) eq (Index(C) eq Index(S));
                assert M eq MultiplicatorRing(Ideal(S,ZBasis(I)));
                assert #[ T : T in oo | forall{ z : z in ZBasis(T) | forall{ g : g in ZBasis(I) | z*g in I } } and M subset T ] eq 1;
            end for;
        end for;
    end for;
    printf ".";
    // RepresentationMatrix with respect to the Z-basis of a fractional ideal I: the i-th row
    // contains the coordinates of b times the i-th element of the Z-basis; the matrix is conjugate
    // to the one in the absolute basis, and integral if and only if b is in the multiplicator ring
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+5)*(x^2+7)); a:=PrimitiveElement(A);
    E:=EquationOrder(A); O:=MaximalOrder(A);
    for I in [ E!!OneIdeal(O), (1/3)*Ideal(E,[ A!2, a+1 ]), PrimesAbove(2*OneIdeal(E))[1] ] do
        for b in [ a, (a^2+1)/2, A!(1/2) ] cat ZBasis(O) do
            M:=RepresentationMatrix(b,I);
            assert [ Eltseq(r) : r in Rows(M) ] eq AbsoluteCoordinates([ b*z : z in ZBasis(I) ],I);
            assert CharacteristicPolynomial(M) eq CharacteristicPolynomial(RepresentationMatrix(b));
            assert CanChangeRing(M,Integers()) eq (b in MultiplicatorRing(I));
        end for;
    end for;
    printf ".";
    // x*I is created directly: the Z-basis (when the one of I is known) is x times the Z-basis of
    // I, the generators are x times the stored generators of I, or the Z-basis when the Z-basis of
    // I is known and I has dim stored generators or none, and the ideal is the one generated by
    // the products
    _<x>:=PolynomialRing(Integers());
    for f in [ (x^2+5)*(x^3-2000), x^8+16 ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A); O:=MaximalOrder(A); pi:=PrimitiveElement(A);
        for S in [ E, O ] do
            I1:=Ideal(S,[ 2*pi+1, 3*pi^2-5, pi^3 ]); // no Z-basis
            I2:=Ideal(S,[ 2*pi+1, 3*pi^2-5 ]); _:=ZBasis(I2); // the HNF basis
            I3:=Ideal(S,[ (pi+3)^5, 7*pi ]); ZBasisLLL(I3); // an LLL-reduced basis
            I4:=Conductor(E); // with its multiplicator ring, not invertible
            I5:=(1/7)*I3; // a fractional ideal
            I6:=Ideal(S,ZBasis(I3)); _:=myHash(I6); // dim generators
            for I in [ I1, I2, I3, I4, I5, I6 ] do
                for y in [ pi, (pi^2+1)/3, A!(1/2), 1+pi^7 ] do
                    few:=not assigned I`ZBasis or (assigned I`Generators and #I`Generators lt AbsoluteDimension(A));
                    J:=y*I;
                    assert Order(J) eq Order(I);
                    assert (assigned J`ZBasis) eq (assigned I`ZBasis);
                    if assigned I`ZBasis then
                        assert ZBasis(J) eq [ y*z : z in ZBasis(I) ];
                    end if;
                    assert Generators(J) eq (few select [ g*y : g in Generators(I) ] else ZBasis(J));
                    // the comparison computes the hash of J, which can replace its working Z-basis
                    assert J eq Ideal(Order(I),[ g*y : g in Generators(I) ]) and I*y eq J;
                    assert myHash(J) eq myHash(Ideal(Order(I),[ g*y : g in Generators(I) ]));
                    if assigned I`MultiplicatorRing then
                        assert J`MultiplicatorRing eq I`MultiplicatorRing;
                    end if;
                    if assigned I`IsInvertible then
                        assert J`IsInvertible eq I`IsInvertible;
                    end if;
                end for;
            end for;
        end for;
        printf ".";
    end for;
    // IsInvertible: the index of I*(O:I) gives the same answer as the membership of 1 in the
    // product, on trace duals of overorders (invertible if and only if the order is Gorenstein) and
    // on ideals with two generators, also the unit ideal; (O:I) is stored in I and ColonIdeal
    // returns it, but not for another (equal) order object
    for f in [ (x^2+5)*(x^2+7), x^4+16, (x^3-2)*(x^3-3) ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A); pi:=PrimitiveElement(A);
        oo:=OverOrders(E);
        ids:=[ TraceDualIdeal(S) : S in oo ] cat [ Ideal(E,[ A!p, pi^k+1 ]) : p in [2,3,5], k in [1..3] ];
        U:=Ideal(E,[ A!2, A!3 ]); _:=myHash(U); // the unit ideal, with its hash: no HNF needed
        Append(~ids,U);
        for I in ids do
            O:=Order(I);
            I0:=Ideal(O,Generators(I)); C0:=ColonIdeal(O,I0); // fresh copies
            test0:=One(A) in Ideal(O,Generators(I0))*Ideal(O,ZBasis(C0));
            assert IsInvertible(I) eq test0;
            // the stored (O:I), also after a change of its Z-basis (here ZBasisLLL)
            C:=ColonIdeal(O,I);
            assert assigned I`ColonIdealOfOrder and C eq C0;
            ZBasisLLL(C);
            C2:=ColonIdeal(O,I);
            assert IsIdentical(C2,C) and C2 eq C0;
            if test0 then
                assert Inverse(I) eq C;
            end if;
        end for;
        // for one generator g, (O:J) = (1/g)*O, stored as well; 'eq' passes the stored one of an
        // equal ideal with two generators
        g:=pi+1;
        J0:=Ideal(E,[ g ]);
        C0:=ColonIdeal(E,J0);
        assert C0 eq Ideal(E,[ 1/g ]) and IsIdentical(ColonIdeal(E,J0),C0);
        J1:=Ideal(E,[ g ]); J2:=Ideal(E,[ g, 2*g ]);
        C2:=ColonIdeal(E,J2);
        assert assigned J2`ColonIdealOfOrder and J1 eq J2 and assigned J1`ColonIdealOfOrder;
        C1:=ColonIdeal(E,J1);
        assert IsIdentical(C1,C2) and C1 eq C0;
        S:=oo[#oo]; I:=TraceDualIdeal(S);
        S2:=Order(ZBasis(S) : Check:=0, CheckIsKnownOrder:=false); // equal to S, another object
        assert S2 eq S and not IsIdentical(S2,S);
        C2:=ColonIdeal(S2,I);
        assert IsIdentical(Order(C2),S2) and IsIdentical(Order(ColonIdeal(S,I)),S);
        printf ".";
    end for;
    // T!!I for T the multiplicator ring of I: the same lattice, with the Z-basis record of I and T
    // as multiplicator ring; also for the conductor, whose multiplicator ring is the maximal order
    for f in [ (x^2+5)*(x^2+7), x^4+16 ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A); O:=MaximalOrder(A); pi:=PrimitiveElement(A);
        F:=Conductor(E);
        ids:=[ F ] cat [ Ideal(E,[ A!p, pi^k+1 ]) : p in [2,3], k in [1..2] ];
        for I in ids do
            T:=MultiplicatorRing(I);
            if T ne E then
                _:=myHash(I);
                TI:=T!!I;
                assert assigned TI`ZBasis and ZBasis(TI) eq ZBasis(I) and myHash(TI) eq myHash(I);
                assert TI eq Ideal(T,Generators(I)) and TI eq Ideal(T,ZBasis(I));
                assert MultiplicatorRing(TI) eq T and IsIdentical(T!!I,TI);
                if T ne O then
                    assert O!!TI eq O!!I;
                end if;
                // the stored generators of I are kept; an ideal created from a matrix has none,
                // and none are created for it or for the extension
                assert Generators(TI) eq Generators(I);
                M,d:=ZBasisMatrix(I);
                J:=Ideal(E,M,d : ZSpan);
                assert MultiplicatorRing(J) eq T and not assigned J`Generators;
                TJ:=T!!J;
                assert not assigned J`Generators and not assigned TJ`Generators;
                assert TJ eq TI and ZBasis(TJ) eq ZBasis(J) and MultiplicatorRing(TJ) eq T;
            end if;
        end for;
        printf ".";
    end for;
    // The inverse of I is the stored (O:I), and 'eq' copies it (Inverse, InverseData): it is the
    // inverse of every ideal J equal to I, with the back-link to I, which is equal to J; also for
    // the inverse of one generator g and for the lazy inverse stored by SmallRepresentative
    // (InverseData), which Inverse forms for the ideal it was copied to, with the back-link to
    // that ideal
    A:=EtaleAlgebra((x^2+5)*(x^3-2000)); E:=EquationOrder(A); pi:=PrimitiveElement(A);
    s:=1; ids:=[];
    while #ids lt 3 do
        gs:=[];
        for k in [1..2] do
            cs:=[];
            for i in [1..Dimension(A)] do
                s:=(48271*s) mod (2^31-1);
                Append(~cs,(s mod 7)-3);
            end for;
            Append(~gs,DotProduct(cs,AbsoluteBasis(A)));
        end for;
        if not IsZeroDivisor(gs[1]) and IsInvertible(Ideal(E,gs)) then
            Append(~ids,Ideal(E,gs));
        end if;
    end while;
    g:=pi^2+3;
    for I in ids cat [ Ideal(E,[ g ]) ] do
        Iinv:=Inverse(I);
        assert IsIdentical(Iinv`Inverse,I) and IsIdentical(Iinv,I`ColonIdealOfOrder);
        assert I*Iinv eq OneIdeal(E);
        J:=Ideal(E,Generators(I) cat [ 2*Generators(I)[1] ]); // equal to I, other generators
        assert not assigned J`Inverse;
        assert J eq I and IsIdentical(J`Inverse,Iinv) and IsIdentical(Inverse(J),Iinv);
        assert IsIdentical(Iinv`Inverse,I) and Iinv`Inverse eq J and J*Inverse(J) eq OneIdeal(E);
        assert Inverse(J) eq ColonIdeal(E,Ideal(E,Generators(J))); // a new computation
        aI:=SmallRepresentative(I);
        assert assigned aI`InverseData;
        K:=Ideal(E,ZBasis(aI));
        assert not assigned K`InverseData and not assigned K`Inverse;
        fresh:=not assigned aI`Inverse; // else 'eq' gives K the inverse of aI
        assert K eq aI and assigned K`InverseData;
        Kinv:=Inverse(K); // formed from the InverseData of aI, if fresh
        assert (not fresh or IsIdentical(Kinv`Inverse,K)) and K*Kinv eq OneIdeal(E);
        assert Kinv eq ColonIdeal(E,Ideal(E,ZBasis(aI))) and aI*Inverse(aI) eq OneIdeal(E);
    end for;
    printf ".";
    // Ideals created from an HNF (products and sums with many generators, intersections, Ideal with
    // more than dim generators): no generators are stored, Generators returns the working Z-basis
    // (the HNF basis, also after ZBasisLLL), 'eq' does not give them the generators of an equal
    // ideal, and the operations that depend on the number of generators work as with a copy with
    // the Z-basis as generators.
    hnf_coords:=function(elts)
        Q:=Matrix([ AbsoluteCoordinates(z) : z in elts ]);
        d:=Denominator(Q);
        H:=HermiteForm(ChangeRing(d*Q,Integers()));
        return [ [ c/d : c in Eltseq(H[i]) ] : i in [1..Ncols(H)] ];
    end function;
    for f in [ (x^2+5)*(x^3-2000), x^8+16 ] do
        A:=EtaleAlgebra(f); dim:=Dimension(A); pi:=PrimitiveElement(A);
        for S in [ EquationOrder(A), MaximalOrder(A) ] do
            // proper ideals, contained in 2*S, 3*S and 5*S
            I:=Ideal(S,[ A!12, 2*pi+2, 2*pi^2-4 ]); J:=Ideal(S,[ A!30, 3*pi^2+9, 3*pi^3-3*pi ]);
            K:=Ideal(S,[ A!15, 5*pi^3+5*pi+5, 35*pi ]); P:=PrimesAbove(Ideal(S,[ A!7 ]))[1];
            // the products and the sums have more generators than dim (two of them are created
            // from an HNF), and the intersection is one if I and J are not contained in each other
            lazy:=[ I*J, (I*J)+K, I meet J, Ideal(S,ZBasis(J) cat [ pi^3 ]), (I*J)*(I+K), K*(I*J) ];
            lazy:=[ X : X in lazy | not assigned X`Generators ];
            assert #lazy ge 5;
            incl:={ }; // the values of X subset I below
            for X in lazy do
                assert assigned X`ZBasis and X`ZBasis`hnf;
                assert [ AbsoluteCoordinates(z) : z in ZBasis(X) ] eq hnf_coords(ZBasis(X));
                Y:=Ideal(S,Reverse(ZBasis(X))); _:=myHash(Y); // the same lattice, other generators
                assert Y eq X and not assigned X`Generators;
                X0:=Ideal(S,ZBasis(X)); // a copy with the Z-basis as generators
                // the inclusions are tested on the matrix of the Z-basis (X contains 360 or 15)
                assert (X subset P) eq (X0 subset P) and (X subset S) eq (X0 subset S);
                assert not X subset 7*OneIdeal(S) and not assigned X`Generators;
                assert X subset I+J+K+X;
                assert MultiplicatorRing(X) eq MultiplicatorRing(X0);
                assert ZBasis(ColonIdeal(I,X)) eq ZBasis(ColonIdeal(I,X0));
                // ColonIdeal(I,X) stored the inclusion matrix of I as an integer matrix: X subset I
                // is then tested with integer matrices, X subset J with the rational one
                assert assigned I`ZBasis`Zinv and not assigned J`ZBasis`Zinv;
                assert (X subset I) eq (X0 subset I) and (X subset J) eq (X0 subset J);
                Include(~incl,X subset I);
                assert ZBasis(ColonIdeal(S,X)) eq ZBasis(ColonIdeal(S,Ideal(S,ZBasis(X))));
                for Z in [ I, J, K, X0 ] do
                    assert myHash(X*Z) eq myHash(X0*Z) and myHash(Z*X) eq myHash(Z*X0);
                    assert myHash(X+Z) eq myHash(X0+Z) and myHash(&+[ X, Z, J ]) eq myHash(&+[ X0, Z, J ]);
                end for;
                assert Generators(X) eq ZBasis(X) and assigned X`Generators;
                ZBasisLLL(X);
                assert Generators(X) eq ZBasis(X) and X`ZBasis`lll;
            end for;
            assert incl eq { true, false };
            // ZBasisLLL replaces the Z-basis of an ideal without generators: Generators returns
            // the new one
            Z:=(I*J)*K;
            assert not assigned Z`Generators;
            ZBasisLLL(Z);
            assert not assigned Z`Generators and Z`ZBasis`lll and Generators(Z) eq ZBasis(Z);
        end for;
        printf ".";
    end for;
    // CoprimeRepresentative: x = 1 for an integral ideal coprime to J, whose minimal integer is or
    // is not coprime to the one of J (in both algebras some primes above the primes dividing
    // MinimalInteger(F) are regular), with the primes of J known (memberships) and not
    // (coprime_integral); other candidates are tested from MinimalInteger(x*I), computed without
    // x*I (checked at level 2 against a new ideal x*I)
    for f in [ (x^2+5)*(x^3-2000), (x^2+5)*(x^2+7)*(x^2+11) ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A);
        F:=Conductor(E); _:=SingularPrimes(E);
        assert assigned F`PrimesAbove;
        F2:=Ideal(E,ZBasis(F)); // its primes are not known
        mF:=MinimalInteger(F);
        // the invertible primes above the primes dividing mF and above 7 and 11, and the
        // principal ideals generated by these primes
        ps:=PrimeDivisors(mF) cat [ 7, 11 ];
        ids:=[ P : P in &cat[ PrimesAbove(Ideal(E,[ A!p ])) : p in ps ] | IsInvertible(P) ];
        ids cat:=[ Ideal(E,[ A!p ]) : p in ps ];
        cases:={ };
        for I in ids do
            for J in [ F, F2 ] do
                y,yI:=CoprimeRepresentative(I,J);
                assert (y eq One(A)) eq IsCoprime(I,F) and IsIntegral(yI) and IsCoprime(yI,F);
                Include(~cases,<y eq One(A),GCD(MinimalInteger(I),mF) eq 1>);
            end for;
        end for;
        assert cases eq { <true,true>, <true,false>, <false,false> };
        printf ".";
    end for;
    // The attributes of a new ideal (see create_ideal): its generators, or its Z-basis and its
    // hash when it is created from an HNF; it is known to be invertible, with its order as
    // multiplicator ring, over an order known to be maximal, and when it has one generator.
    A:=EtaleAlgebra((x^2+5)*(x^3-2000)); pi:=PrimitiveElement(A);
    E:=EquationOrder(A); O:=MaximalOrder(A);
    for S in [ E, O ] do
        max:=IsMaximal(S);
        I:=Ideal(S,[ A!12, 2*pi+2, 2*pi^2-4 ]);
        assert #I`Generators eq 3 and not assigned I`ZBasis and not assigned I`Hash;
        assert (assigned I`IsInvertible) eq max and (assigned I`MultiplicatorRing) eq max;
        J:=Ideal(S,[ A!30, 3*pi^2+9, 3*pi^3-3*pi ]);
        for X in [ I+J, I meet J, Ideal(S,ZBasis(J) cat [ pi^3 ]) ] do // created from an HNF
            assert not assigned X`Generators and X`ZBasis`hnf and assigned X`Hash;
            assert (assigned X`IsInvertible) eq max and (assigned X`MultiplicatorRing) eq max;
            assert not max or (X`IsInvertible and IsIdentical(X`MultiplicatorRing,S));
        end for;
        K:=Ideal(S,[ pi+3 ]); // one generator
        assert K`IsInvertible and IsIdentical(K`MultiplicatorRing,S);
        aK:=(pi^2+1)*K; // a multiple has the multiplicator ring and the invertibility of the ideal
        assert #aK`Generators eq 1 and aK`IsInvertible and IsIdentical(aK`MultiplicatorRing,S);
        F:=Conductor(E);
        aF:=(pi^2+1)*F;
        assert IsIdentical(aF`MultiplicatorRing,O) and aF`IsInvertible eq IsMaximal(E);
    end for;
    // T!!I, for T inside Order(I), and OneIdeal(T) get the data of the lattice that are known: the
    // working Z-basis, the hash and its value, the index, the canonical Z-basis
    IO:=Ideal(O,[ A!12, 2*pi+2, 2*pi^2-4 ]);
    hv:=Hash(IO); ind:=Index(IO); can:=ZBasisLLLFromHNF(IO);
    IE:=E!!IO;
    assert not assigned IE`Generators and ZBasis(IE) eq ZBasis(IO) and IE`Hash eq IO`Hash;
    assert IE`HashValue eq hv and IE`Index eq ind and ZBasisLLLFromHNF(IE) eq can;
    assert IsIdentical(IE`MultiplicatorRing,O) and not assigned IE`IsInvertible;
    // the same for an ideal without a Z-basis, and for one created from an HNF, whose Z-basis has
    // no elements yet: they are computed by T!!I, and shared with the new ideal
    I1:=Ideal(O,[ A!12, 2*pi+2 ]);
    assert not assigned I1`ZBasis;
    J1:=E!!I1;
    assert assigned I1`ZBasis`seq and ZBasis(J1) eq ZBasis(I1) and J1 eq Ideal(E,ZBasis(I1));
    I2:=Ideal(O,[ A!12, 2*pi+2, 2*pi^2-4 ])+Ideal(O,[ A!30, 3*pi^2+9, 3*pi^3-3*pi ]);
    assert I2`ZBasis`hnf and not assigned I2`ZBasis`seq;
    J2:=E!!I2;
    assert assigned I2`ZBasis`seq and assigned J2`ZBasis`seq and ZBasis(J2) eq ZBasis(I2);
    J3:=E!!I2; // nothing left to compute
    assert not IsIdentical(J3,J2) and ZBasis(J3) eq ZBasis(I2) and J3`Hash eq I2`Hash;
    T:=Order([ 6*pi ] : CheckIsKnownOrder:=false);
    hv:=Hash(T); ind:=Index(T);
    U:=OneIdeal(T);
    assert ZBasis(U) eq ZBasis(T) and U`Hash eq T`Hash and U`HashValue eq hv and U`Index eq ind;
    assert U`IsInvertible and IsIdentical(U`MultiplicatorRing,T) and Generators(U) eq [ One(A) ];
    // In dimension 1 every ideal has one generator: also the ideals created from an HNF are known
    // to be invertible, over an order which is not known to be maximal.
    A:=EtaleAlgebra([ NumberField(x-1 : DoLinearExtension) ]);
    S:=Order([ One(A) ] : CheckIsKnownOrder:=false);
    assert not assigned S`IsMaximal;
    I4:=Ideal(S,[ A!4 ]); I6:=Ideal(S,[ A!6 ]);
    for t in [* <I4+I6,2>, <I4 meet I6,12>, <Ideal(S,[ A!4, A!6 ]),2>, <&+[ I4, I6 ],2> *] do
        X:=t[1];
        assert X`ZBasis`hnf and X`IsInvertible and IsIdentical(X`MultiplicatorRing,S);
        assert X eq Ideal(S,[ A!t[2] ]);
    end for;
    printf ".";

    // Ideal(S,M,d) from an integer matrix, and the accessors ZBasisMatrix and InclusionMatrix
    // the integer matrix d*(coordinates of zb), for a d which makes it integral
    int_mat:=func< zb, d | Matrix(Integers(),[ [ Integers()!(d*c) : c in AbsoluteCoordinates(z) ] : z in zb ]) >;
    // whether f() fails with an error whose message contains msg
    fails:=function(f,msg)
        try
            _:=f();
        catch e
            return msg in Join(Split(e`Object," \n")," ");
        end try;
        return false;
    end function;
    for f in [ x^4+6*x^2+25, (x^2+5)*(x^3-2), x^6+3*x^5+99*x^2+2997 ] do
        A:=EtaleAlgebra(f);
        dim:=AbsoluteDimension(A);
        E:=EquationOrder(A);
        O:=MaximalOrder(A);
        a:=PrimitiveElement(A);
        pp:=SingularPrimes(E);
        Is:=[ Ideal(E,[ 3*a+1, A!12 ]), Conductor(E), pp[1], pp[1]*pp[#pp], Ideal(E,[ a/5 ]), ColonIdeal(E,pp[1]) ];
        for I in Is do
            S:=Order(I);
            M,d:=ZBasisMatrix(I);
            assert d eq Denominator(Matrix([ AbsoluteCoordinates(z) : z in ZBasis(I) ]));
            assert M eq int_mat(ZBasis(I),d);
            // the coordinates
            Minv:=InclusionMatrix(I);
            assert (1/d)*ChangeRing(M,Rationals())*Minv eq IdentityMatrix(Rationals(),dim);
            for x in [ Random(I,3), Random(O,3)/2 ] do
                c:=Eltseq(Vector(AbsoluteCoordinates(x))*Minv);
                assert c eq AbsoluteCoordinates(x,I) and (x in I) eq forall{ t : t in c | IsIntegral(t) };
            end for;
            // the round trip: the same Z-basis, also with another denominator
            for J in [ Ideal(S,M,d : ZSpan), Ideal(S,5*M,5*d : ZSpan) ] do
                assert J eq I and ZBasis(J) eq ZBasis(I) and ZBasisMatrix(J) eq M;
                assert not J`ZBasis`lll and not J`ZBasis`hnf and Generators(J) eq ZBasis(I);
            end for;
            // the S-span of the rows of the Z-basis, and of generators, is the ideal
            assert Ideal(S,M,d) eq I and Ideal(S,M,d)`ZBasis`hnf;
            G:=int_mat(Generators(I),d*Denominator(Matrix([ AbsoluteCoordinates(g) : g in Generators(I) ])));
            assert Ideal(S,G,d*Denominator(Matrix([ AbsoluteCoordinates(g) : g in Generators(I) ]))) eq I;
            // HNF: kept, with the hash read from it
            H:=HermiteForm(M);
            J:=Ideal(S,H,d : ZSpan, HNF);
            assert J`ZBasis`hnf and assigned J`Hash and J`Hash eq myHash(I) and ZBasisMatrix(J) eq H and J eq I;
            // LLL: kept, and not reduced again
            L:=LLL(M);
            J:=Ideal(S,L,d : ZSpan, LLL);
            assert J`ZBasis`lll and ZBasisMatrix(J) eq L;
            ZBasisLLL(J);
            assert ZBasisMatrix(J) eq L and J eq I;
            J:=Ideal(S,H,d : ZSpan, HNF, LLL);
            assert J`ZBasis`lll and J`ZBasis`hnf and assigned J`Hash and ZBasisMatrix(J) eq H;
            // Canonical: also the canonical Z-basis
            zbc:=ZBasisLLLFromHNF(I);
            C:=int_mat(zbc,d);
            J:=Ideal(S,C,d : ZSpan, Canonical);
            assert assigned J`CanonicalZBasis and J`ZBasis`lll and ZBasisMatrix(J) eq C;
            assert ZBasisLLLFromHNF(J) eq zbc and ZBasis(J) eq zbc and J eq I;
            // a longer matrix: its HNF
            J:=Ideal(S,VerticalJoin(M,7*M),d : ZSpan);
            assert J eq I and J`ZBasis`hnf and assigned J`Hash;
        end for;
        // the S-span against ZSpan: the rows of ZBasisMatrix(E) span E over Z, and O over O
        M,d:=ZBasisMatrix(E);
        assert Ideal(O,M,d) eq OneIdeal(O);
        if E ne O then
            // with ZSpan, the Z-span of the rows is assumed to be an O-module: it fails at
            // assertion level 2
            assert fails(func< | Ideal(O,M,d : ZSpan) >,"Assertion failed");
        end if;
        // one row: the principal ideal, over E and over O
        M1:=int_mat([ 2*a+1 ],1);
        assert Ideal(E,M1,1) eq Ideal(E,[ 2*a+1 ]) and Ideal(O,M1,1) eq Ideal(O,[ 2*a+1 ]);
        // the requires
        assert fails(func< | Ideal(E,ZeroMatrix(Integers(),dim,dim+1),1) >,"as many columns");
        assert fails(func< | Ideal(E,ChangeRing(M,Rationals()),d) >,"integer entries");
        assert fails(func< | Ideal(E,M,0) >,"integer entries");
        assert fails(func< | Ideal(E,M1,1 : ZSpan) >,"full rank");
        M0:=M; M0[dim]:=M0[1];
        // a square matrix with ZSpan is assumed to have full rank: verified at assertion level 2
        assert fails(func< | Ideal(E,M0,d : ZSpan) >,"Assertion failed");
        assert fails(func< | Ideal(E,VerticalJoin(M0,M0),d : ZSpan) >,"full rank");
        // the S-span of the rows of M0 is not of full rank if a component is missing
        e1:=OrthogonalIdempotents(A)[1];
        if #Components(A) gt 1 then
            assert fails(func< | Ideal(E,int_mat([ e1 ],Denominator(Matrix([ AbsoluteCoordinates(e1) ]))),Denominator(Matrix([ AbsoluteCoordinates(e1) ]))) >,"full rank over the order");
        end if;
        assert fails(func< | Ideal(E,M,d : HNF) >,"square matrix");
        assert fails(func< | Ideal(E,VerticalJoin(M,M),d : ZSpan, LLL) >,"square matrix");
    end for;
    printf ".";

    // RestrictToSuborder, ExtendToMaximalOrder, ExtendToMultiplicatorRing and ExtendToOverorder:
    // the ideals of T!!I, with the same attributes; the stored extensions are returned again, also
    // by '!!', which shares them; with Check:=true the inclusion of the orders is required, and
    // Check:=false gives the same ideals on valid input. In fresh algebras: ExtendToMaximalOrder
    // computes the maximal order.
    lat:=func< J | myHash(Ideal(Order(J),ZBasis(J))) >; // the lattice of J, from a fresh copy
    for f in [ (x^2+5)*(x^3-2000), x^4+16 ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A); pi:=PrimitiveElement(A);
        I:=Ideal(E,[ A!12, 2*pi+2 ]);
        assert not assigned A`MaximalOrder;
        IO:=ExtendToMaximalOrder(I);
        O:=MaximalOrder(A);
        assert IsIdentical(Order(IO),O) and IO`IsInvertible and IsIdentical(IO`MultiplicatorRing,O);
        assert lat(IO) eq lat(Ideal(O,Generators(I)));
        assert IsIdentical(ExtendToMaximalOrder(I),IO) and IsIdentical(O!!I,IO); // stored in I
        assert IsIdentical(ExtendToMaximalOrder(IO),IO) and IsIdentical(RestrictToSuborder(I,E),I);
        // the conductor, whose multiplicator ring is O: the extension has its lattice and Z-basis,
        // and it is stored as the extension to the maximal order
        F:=Conductor(E);
        FO:=ExtendToMaximalOrder(F);
        assert ZBasis(FO) eq ZBasis(F) and IsIdentical(FO`MultiplicatorRing,O);
        assert IsIdentical(ExtendToMultiplicatorRing(F),FO) and IsIdentical(O!!F,FO);
        for J in [ I, F ] cat [ Ideal(E,[ A!p, pi^k+1 ]) : p in [2,3], k in [1..2] ] do
            T:=MultiplicatorRing(J);
            JT:=ExtendToMultiplicatorRing(J);
            if T eq E then
                assert IsIdentical(JT,J);
            else
                assert IsIdentical(Order(JT),T) and ZBasis(JT) eq ZBasis(J) and IsIdentical(JT`MultiplicatorRing,T);
                assert IsIdentical(ExtendToMultiplicatorRing(J),JT) and IsIdentical(T!!J,JT);
                assert IsIdentical(ExtendToOverorder(J,T),JT);
            end if;
        end for;
        // through the overorders: the extensions and their restrictions to E
        for T in [ T : T in OverOrders(E) | T ne E ] do
            for J in [ I, F, Ideal(E,[ A!3, pi+1 ]) ] do
                JT:=ExtendToOverorder(J,T);
                JT2:=T!!J;
                assert IsIdentical(Order(JT),T) and lat(JT) eq lat(JT2);
                assert (assigned JT`IsInvertible) eq (assigned JT2`IsInvertible);
                assert lat(ExtendToOverorder(J,T : Check:=false)) eq lat(JT);
                _:=Index(JT); _:=MultiplicatorRing(JT); _:=myHash(JT);
                JE:=RestrictToSuborder(JT,E);
                assert IsIdentical(Order(JE),E) and ZBasis(JE) eq ZBasis(JT) and lat(JE) eq lat(E!!JT);
                assert JE`Index eq JT`Index and JE`Hash eq JT`Hash and IsIdentical(JE`MultiplicatorRing,JT`MultiplicatorRing);
                assert not assigned JE`Generators and not assigned JE`IsInvertible;
                assert ZBasis(RestrictToSuborder(JT,E : Check:=false)) eq ZBasis(JT);
                assert IsIdentical(RestrictToSuborder(JT,T),JT) and IsIdentical(ExtendToOverorder(J,E),J);
            end for;
        end for;
        // the inclusions are required with Check:=true: O is not contained in E
        assert fails(func< | RestrictToSuborder(I,O) >,"contained");
        assert fails(func< | ExtendToOverorder(IO,E) >,"must contain");
        printf ".";
    end for;
    // orders not contained in each other: refused by both, with Check:=true
    A:=EtaleAlgebra(x^2-2); r:=PrimitiveElement(A);
    S:=Order([2*r]); T:=Order([3*r]); // S*T is the maximal order
    assert fails(func< | RestrictToSuborder(OneIdeal(S),T) >,"contained");
    assert fails(func< | ExtendToOverorder(OneIdeal(S),T) >,"must contain");
    printf ".";
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras.
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    S:=EquationOrder(A); I:=Ideal(S,[A!3,PrimitiveElement(A)+1]); J:=Ideal(EquationOrder(B),[B!2,PrimitiveElement(B)+1]);
    msg:="The ideals must be over the same order.";
    assert fails(func< | I meet J >,msg) and fails(func< | ColonIdeal(I,J) >,msg);
    assert fails(func< | &+[I,J] >,msg) and fails(func< | CoprimeRepresentative(I,J) >,msg);
    assert fails(func< | ColonIdeal(S,J) >,"The ideal J must be defined over the order O.");
    assert fails(func< | ColonIdeal(J,S) >,"The ideal I must be defined over the order O.");
    printf ".";
    // Intersections in an algebra whose absolute basis is far from its lattices: the components
    // are given by polynomials of large index in their maximal orders, so that the lattices have
    // huge denominators and the intersections are computed in the coordinates of the first lattice
    // (see meet_hnf_dM in Lattices.m). The algebra is isomorphic to the one of (x^2-5)*(x^2-3),
    // where the denominators are small: in both the intersections have the defining properties,
    // and the numbers of overorders and of weak equivalence classes of Z+6O (two singular primes:
    // the multiplicator rings of the classes are intersections of local orders) agree.
    _<x>:=PolynomialRing(Integers());
    nums:=[];
    for f in [ (x^2-5)*(x^2-3), (x^2-5*10^80)*(x^2-3*10^80) ] do
        A:=EtaleAlgebra(f); O:=MaximalOrder(A);
        S:=Order([ One(A) ] cat [ 6*z : z in ZBasis(O) ]);
        pp:=SingularPrimes(S);
        ids:=[ OneIdeal(S), Conductor(S) ] cat pp cat [ P^2 : P in pp ] cat
             [ (1/MinimalInteger(P))*P : P in pp ];
        for I,J in ids do
            K:=I meet J;
            assert K subset I and K subset J and Index(I,K) eq Index(I+J,J);
        end for;
        oo:=OverOrders(S);
        for k in [1..20] do
            T1:=Random(oo); T2:=Random(oo);
            T:=T1 meet T2;
            I1:=S!!OneIdeal(T1); I2:=S!!OneIdeal(T2); // T1 and T2 as S-ideals
            assert T subset T1 and T subset T2 and Index(T1,T) eq Index(I1+I2,I2);
        end for;
        Append(~nums,[ #oo, #WKICM(S) ]);
    end for;
    assert nums[1] eq nums[2];
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

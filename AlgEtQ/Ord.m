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

declare verbose AlgEtQOrd, 3;

declare type AlgEtQOrd;

import "Lattices.m" : crZQ, hnf, MatrixAtoQ, MatrixQtoA, lattice_hnf, hash_from_hnf, zb_from_seq,
                      zb_from_dM, zb_from_hnf, zb_seq, zb_dM, replace_zbasis_if_smaller,
                      inclusion_matrix, all_in, representation_matrix,
                      meet_hnf, closure_step_hnf, is_closed, gcd_with_entries;
import "ComplexConj.m" : conjugates;

declare attributes AlgEtQ : MaximalOrder,
                           ProductOfEquationOrders,
                           EquationOrder,
                           AbsoluteBasisDiscriminant, // the discriminant of the absolute basis of
                                                      // the algebra, see Discriminant for orders
                           KnownOrders; // An indexed set containing all the orders in the algebra
                                        // constructed so far.
                                        // We store them to avoid creating multiple copies
                                        // of the same order. In particular, this is more efficient
                                        // for the attributes. Looking up an order in it uses the
                                        // intrinsic Hash for orders. The attribute is populated at
                                        // creation of the order.

declare attributes AlgEtQOrd : IsMaximal,
                              IsProductOfOrders,
                              IsProductOfOrdersInFactorAlgebras,
                              Index,
                              ZBasis, // the working Z-basis, a record of format zbasis_fmt
                              CanonicalZBasis, // the LLL reduction of the HNF, a record of format
                                               // zbasis_fmt: see ZBasisLLLFromHNF
                              Generators,
                              OneIdeal,
                              Algebra,
                              TraceDualIdeal,
                              Conductor,
                              IsGorenstein,
                              IsBass,
                              Hash, // the sequence returned by myHash
                              HashValue, // the integer returned by Hash
                              Discriminant; // see Discriminant

///hide-all
intrinsic Print(A::AlgEtQOrd)
{Print the order.}
  printf"Order in %o", A`Algebra;
end intrinsic;

intrinsic IsCoercible(S::AlgEtQOrd, x::.) -> BoolElt, Any
{Return whether x is coercible into S and the result if so.}
    bool,x:=IsCoercible(Algebra(S),x);
    if bool and x in S then
        return true,x;
    else
        return false,_;
    end if;
end intrinsic;

///hide-none

///# Orders in étale algebras over $\mathbb{Q}$
/// Let $A$ be an étale algebra over $\mathbb{Q}$. An `order` in $A$ is a subring $R$ of $A$ whose underlying additive group is a free abelian group of rank equal to the absolute dimension of $A$.
/// Given an order $R$ in $A$, we say that $S$ is an `overorder` of $R$ if $R\subseteq S$.
/// In MAGMA, orders have type `AlgEtQOrd`. Elements will always be considered as elements of the algebra.

///## Creation
/// Whenever we create an order, we populate the attribute `ZBasis`. The attribute `Generators` is populated if the order is created from at most as many generators as the dimension of the algebra, which are then kept; otherwise `Generators` returns the $\mathbb{Z}$-basis.
/// The stored $\mathbb{Z}$-basis of a new order (the working one, see `ZBasis`) is LLL-reduced (see `ZBasisLLL`): it is the LLL reduction of the Hermite normal form of the lattice or, when `Order` is given a $\mathbb{Z}$-basis (as many elements as the dimension of the algebra with `Check:=0`, or a square matrix), of this basis, whichever has the smaller entries. A square matrix declared LLL-reduced with the parameter `LLL` (or `Canonical`) is kept as it is. If the order is already known (see the attribute `KnownOrders` below), the known order is returned as it is, with its own stored $\mathbb{Z}$-basis. The complex conjugate of an order (see `ComplexConjugate`) and the orders loaded with `LoadWKICM` keep the conjugate and the saved $\mathbb{Z}$-basis, respectively, as they are.
/// The Hermite normal form of the numerators of the coordinates of a $\mathbb{Z}$-basis, divided by their common denominator, uniquely determines the order, and it is used for hashing it (see below).

//----------
// The creation of orders
//----------
// Every order is created by create_order, which has the only New(AlgEtQOrd) of the packages. The
// intrinsics call it, or conjugate_order. The other files create orders with the intrinsics (e.g.
// Order(A,M,d) from an integer matrix), except for the complex conjugate of an order
// (conjugate_order, see ComplexConj.m) and LoadWKICM (PrintSave.m), which keeps the saved Z-basis
// as it is (create_order with Reduce:=false).

create_order:=function(A : H:=false, d:=1, Z:=false, gens:=[], Reduce:=true, CheckIsKnownOrder:=true)
// The order of A with the given lattice, which is assumed to be an order, that is, to contain 1
// and to be closed under multiplication: this is verified only at assertion level 2, here, for
// every order which is created. The lattice is given in at least one of two ways:
// - H, d: its HNF, as in lattice_hnf (H is square: the lattice has full rank). The hash of the
//   order is then stored, for free (see hash_from_hnf);
// - Z: a record of format zbasis_fmt (see Lattices.m) with a Z-basis of it, which becomes the
//   working Z-basis of the order. If Z is not given, the working Z-basis is the HNF basis, the
//   rows of (1/d)*H: its elements are created only when they are asked for (see zbasis_fmt). This
//   avoids converting the HNF basis to elements and back (MatrixQtoA, MatrixAtoQ and the
//   denominator of the matrix can cost more than the LLL reduction itself).
// The other parameters:
// - gens: generators of the order as a Z-algebra, stored if they are at most dim; otherwise
//   Generators returns the working Z-basis;
// - Reduce: whether the working Z-basis is then replaced by an LLL-reduced one (see ZBasisLLL and
//   lll_zbasis: the LLL reduction of the working Z-basis or of the HNF, whichever has the smaller
//   entries; the HNF is read from the hash when it is known), unless it is marked as LLL-reduced.
//   With Reduce:=false, and both H, d and Z given, the working Z-basis is Z as it is given (with Z
//   alone, the HNF computed for the hash would replace it if it is smaller, see myHash);
// - CheckIsKnownOrder: if it is true and the order is already known (see IsKnownOrder), the known
//   one is returned, as it is: Z, gens and Reduce are not used.
    dim:=AbsoluteDimension(A);
    from_hnf:=Type(H) ne BoolElt;
    has_Z:=Type(Z) eq Rec;
    R:=New(AlgEtQOrd);
    R`Algebra:=A;
    if not has_Z then
        assert from_hnf;
        Z,hash:=zb_from_hnf(A,H,d);
        R`ZBasis:=Z;
        R`Hash:=hash;
    else
        assert (assigned Z`M select Nrows(Z`M) else #Z`seq) eq dim;
        R`ZBasis:=Z;
        if from_hnf then
            R`Hash:=hash_from_hnf(H,d);
        end if;
    end if;
    if GetAssertions() ge 2 then
        // the lattice is closed under multiplication (it contains 1: see below), and Z is a
        // Z-basis of it
        if has_Z then
            if assigned Z`M then
                Hzb:=hnf(Z`M); dzb:=Z`d;
            else
                Hzb,dzb:=lattice_hnf(Z`seq);
            end if;
            assert Nrows(Hzb) eq dim; // Z is a Z-basis of a lattice of full rank
            if from_hnf then
                assert hash_from_hnf(Hzb,dzb) eq R`Hash;
            else
                H:=Hzb; d:=dzb;
            end if;
        end if;
        assert is_closed(A,H,d);
    end if;
    if CheckIsKnownOrder then
        R0:=R;
        IsKnownOrder(~R);
        if not IsIdentical(R,R0) then // R is the stored copy of a known order
            return R;
        end if;
    end if;
    if #gens gt 0 and #gens le dim then // otherwise Generators returns the Z-basis
        R`Generators:=gens;
    end if;
    assert2 One(A) in R;
    if Reduce then
        ZBasisLLL(R); // for better coefficients
    end if;
    return R;
end function;

conjugate_order:=function(O)
// The complex conjugate of the order O, in an étale algebra with complex conjugation (see
// HasComplexConjugate): O itself if O is conjugate stable. See the intrinsics IsConjugateStable and
// ComplexConjugate in ComplexConj.m, which call this function.
// Complex conjugation is a ring automorphism of the algebra: the conjugates of a Z-basis of O are
// a Z-basis of the conjugate order Ob, and the conjugates of generators of O generate Ob. So the
// closure under multiplication computed by Order (the products of the generators and their HNFs)
// and its test that the generators are integral (one minimal polynomial each) are not needed: one
// HNF gives the hash of Ob, which tells whether Ob is O and is used to look up Ob among the known
// orders. A known order is returned as it is, so that equal orders stay identical objects, which
// share their attributes (and some caches compare orders with IsIdentical, e.g. the extensions of
// ideals in Idl.m). A new one has the conjugates of the working Z-basis of O as working Z-basis,
// and the conjugates of the generators of O as generators, when O has stored ones (otherwise the
// generators are the Z-basis, see Generators). The Z-basis is not LLL-reduced again, nor marked as
// reduced when the one of O is: complex conjugation is not an isometry of the absolute
// coordinates.
    zb:=conjugates(ZBasis(O));
    H,d:=lattice_hnf(zb);
    if hash_from_hnf(H,d) eq myHash(O) then
        return O;
    end if;
    gens:=assigned O`Generators select conjugates(O`Generators) else [];
    return create_order(Algebra(O) : H:=H, d:=d, Z:=zb_from_seq(Algebra(O),zb), gens:=gens,
                        Reduce:=false);
end function;

closure_hnf:=function(A,H,d,Check,integral)
// The closure loop of Order: the order generated by a lattice L in A which contains 1. Given H and
// d as in lattice_hnf for L, the lattice is replaced by the lattice spanned by it and the products
// of the elements of its Z-basis (see closure_step_hnf; the algebra is commutative: the products
// b_i*b_j with i le j suffice), until it does not change, at most Check+1 times. The lattices are
// kept as H and d (see lattice_hnf), which depend only on the lattice: so they do not change if and
// only if the lattice does not change. The elements are not needed: the order is created from H and
// d.
// integral is a function without arguments which returns whether the generators of L are integral:
// it is called only if the first step changes L (see below). Returns 0, H and d of the order, or a
// reason why there is no order (and H and d of the last lattice): 1 if the generators are not
// integral, 2 if the lattice is not of full rank, 3 if the lattice did not stop growing.
    dim:=AbsoluteDimension(A);
    fail:=0;
    repeat
        H_old:=H; d_old:=d;
        H,d:=closure_step_hnf(A,H,d);
        fail +:=1;
        if d eq d_old and H cmpeq H_old then
            // The rank of the lattice is Nrows(H), since H has no zero rows. We compute the Rank of
            // the rational matrix of its Z-basis all the same, as the closure computed with the
            // products of elements did.
            return (Rank((1/d)*crZQ(H)) eq dim select 0 else 2),H,d;
        elif fail eq 1 then
            // The generators must be integral. A lattice which contains 1 and is closed under
            // multiplication is a ring which is finitely generated as a Z-module: its elements are
            // integral. So if the first step finds L again (e.g. when the generators are a Z-basis
            // of an order), the generators are integral and the test is not needed: for Z-bases
            // with denominators (IsIntegral then computes the characteristic polynomials of the
            // components) it took 10% to 75% of the time of Order (2026-11-30). Otherwise we test
            // them now, after the first step and not later: for generators which are not integral
            // the lattices never stop growing (and their denominators grow at each step), so the
            // loop would only stop after Check+1 steps, with another error.
            if not integral() then
                return 1,H,d;
            end if;
        end if;
    until fail gt Check;
    return 3,H,d;
end function;

/// Returns the order generated as an algebra over $\mathbb{Z}$ by a given sequence of elements. The parameter `Check` (default $100$) determines how many times the program tries to obtain a multiplicatively closed lattice by adding the product of the given generators. If `Check` is $0$ then this step is skipped: the $\mathbb{Z}$-span of the given elements is assumed to be closed under multiplication, which is not verified, and it is returned as an order. The parameter `CheckIsKnownOrder` determines whether the program checks if the order is already known, i.e. in the attribute `KnownOrders` of the algebra. The default value is true. The stored $\mathbb{Z}$-basis is LLL-reduced.
intrinsic Order( gens::SeqEnum[AlgEtQElt] : Check:=100 , CheckIsKnownOrder:=true ) -> AlgEtQOrd
{Returns the order generated as an algebra over ZZ by a given sequence of elements. The parameter Check (default 100) determines how many times the program tries to obtain a multiplicatively closed lattice by adding the product of the given generators. If Check is 0 then this step is skipped: the ZZ-span of the given elements is assumed to be closed under multiplication, which is not verified, and it is returned as an order. The parameter CheckIsKnownOrder determines whether the program checks if the order is already known, i.e. in the attribute KnownOrders of the algebra. The default value is true. The stored ZBasis is LLL-reduced.}
    A:=Universe(gens);
    dim:=AbsoluteDimension(A);
    // We remove duplicates, which matter when the generators are used as they are: in the closure
    // loop, and when they are taken as a Z-basis. With Check eq 0 and more than dim generators only
    // their Z-span (an HNF) is used, so the duplicates do not matter, and removing them costs a
    // comparison of elements per pair with the same hash (about 25% of OverOrders for many
    // overorders).
    if Check gt 0 or #gens le dim then
        gens:=Setseq(Seqset(gens));
    end if;
    if Check le 0 then
        // the Z-span of the elements is assumed to be an order: in particular, they are integral
        assert2 forall{g : g in gens | IsIntegral(g) };
    end if;
    if Check gt 0 then
        gens0:=gens;
        if not One(A) in gens then
            gens0:=[One(A)] cat gens0;
        end if;
        // the order generated by the lattice spanned by gens0
        H,d:=lattice_hnf(gens0);
        code,H,d:=closure_hnf(A,H,d,Check,func< | forall{g : g in gens | IsIntegral(g) } >);
        require code ne 1 : "The elements must all be integral to generate an order.";
        if code eq 2 then
            error "The algebra over ZZ generated by the given set is not a full ZZ-lattice in the étale algebra.";
        elif code eq 3 then
            error "The program failed to compute the Z-algebra generated by the given set. Try to increase the parameter Check.";
        end if;
        // the working Z-basis is the LLL reduction of the HNF, see create_order
        return create_order(A : H:=H, d:=d, gens:=gens, CheckIsKnownOrder:=CheckIsKnownOrder);
    elif #gens gt dim then
    // We assume that gens generates over Z a multiplicatively closed lattice: we only need its
    // Z-basis (one HNF), and its generators are its Z-basis. Examples:
    // - S_1+...+S_n, for overorders S_i of an order S which differ from S at pairwise distinct
    //   primes of S: at each prime of S the sum is locally equal to one of the S_i, hence it is
    //   closed under multiplication;
    // - S+I, for an order S and an integral ideal I of an overorder of S.
        H,d:=lattice_hnf(gens);
        return create_order(A : H:=H, d:=d, CheckIsKnownOrder:=CheckIsKnownOrder);
    else
    // We assume that gens is a Z-basis of a multiplicatively closed lattice: it is the working
    // Z-basis, which create_order LLL-reduces.
        require #gens eq dim : "With Check:=0 at least as many elements as the dimension of the algebra must be given.";
        return create_order(A : Z:=zb_from_seq(A,gens), gens:=gens, CheckIsKnownOrder:=CheckIsKnownOrder);
    end if;
end intrinsic;

/// Given an étale algebra $A$, an integer matrix $M$ with as many columns as the absolute dimension of $A$, and a positive integer $d$, returns the order whose underlying lattice is spanned over $\mathbb{Z}$ by the elements whose absolute coordinates are the rows of $\frac{1}{d}M$, which must span a lattice of full rank. The parameter `Check` (default $100$) is as for `Order` of a sequence of elements: if it is positive, the output is the order generated by the lattice as an algebra over $\mathbb{Z}$, computed with at most `Check` steps; if it is $0$, the lattice is assumed to be an order, which is not verified (except at assertion level 2). As for `Order` of a sequence of elements, the stored $\mathbb{Z}$-basis is LLL-reduced (see `ZBasisLLL`): it is the LLL reduction of the rows of $\frac{1}{d}M$, if $M$ is square and the lattice is an order, or of the Hermite normal form, whichever has the smaller entries. The parameters `HNF`, `LLL` and `Canonical` (default false) describe a square $M$, and are not verified: with `HNF:=true`, $M$ is in Hermite normal form (as returned by `HermiteForm`, with integer entries), and the hash of the order is read from it; with `LLL:=true`, its rows are LLL-reduced: they are kept as the stored $\mathbb{Z}$-basis, which `ZBasisLLL` does not reduce again (so `ZBasisMatrix` gives back $M$, divided by the greatest common divisor of $d$ and of the entries of $M$); with `Canonical:=true`, the rows of $\frac{1}{d}M$ are the $\mathbb{Z}$-basis returned by `ZBasisLLLFromHNF`, the LLL reduction of the Hermite normal form (this implies `LLL:=true`). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of orders is silently wrong. The parameter `CheckIsKnownOrder` is as for `Order` of a sequence of elements: an order which is already known is returned as it is, with its own stored $\mathbb{Z}$-basis. The generators of the order are its $\mathbb{Z}$-basis.
intrinsic Order(A::AlgEtQ, M::Mtrx, d::RngIntElt : HNF:=false, LLL:=false, Canonical:=false, Check:=100, CheckIsKnownOrder:=true) -> AlgEtQOrd
{Given an étale algebra A, an integer matrix M with as many columns as the absolute dimension of A, and a positive integer d, returns the order whose underlying lattice is spanned over ZZ by the elements whose absolute coordinates are the rows of (1/d)*M, which must span a lattice of full rank. The parameter Check (default 100) is as for Order of a sequence of elements: if it is positive, the output is the order generated by the lattice as an algebra over ZZ, computed with at most Check steps; if it is 0, the lattice is assumed to be an order, which is not verified (except at assertion level 2). As for Order of a sequence of elements, the stored ZBasis is LLL-reduced (see ZBasisLLL): it is the LLL reduction of the rows of (1/d)*M, if M is square and the lattice is an order, or of the Hermite normal form, whichever has the smaller entries. The parameters HNF, LLL and Canonical (default false) describe a square M, and are not verified: with HNF:=true, M is in Hermite normal form (as returned by HermiteForm, with integer entries), and the hash of the order is read from it; with LLL:=true, its rows are LLL-reduced: they are kept as the stored ZBasis, which ZBasisLLL does not reduce again (so ZBasisMatrix gives back M, divided by the greatest common divisor of d and of the entries of M); with Canonical:=true, the rows of (1/d)*M are the ZBasis returned by ZBasisLLLFromHNF, the LLL reduction of the Hermite normal form (this implies LLL:=true). A wrong claim gives wrong results later: for example, a matrix which is not in Hermite normal form gives a wrong hash, with which equality of orders is silently wrong. The parameter CheckIsKnownOrder is as for Order of a sequence of elements: an order which is already known is returned as it is, with its own stored ZBasis. The generators of the order are its ZBasis.}
    dim:=assigned A`AbsoluteDimension select A`AbsoluteDimension else AbsoluteDimension(A);
    if HNF and Check eq 0 and not (LLL or Canonical) then
        // An order created from its HNF, which is assumed to be an order: what the package does
        // most often, in the fewest steps (each step of an intrinsic costs about 0.1-0.4
        // microseconds, against about 20 for the creation of an order in dimension 4). The entries
        // of an HNF are integers: like the rest of the claim, this is verified only at assertion
        // level 2 (BaseRing costs about 0.4 microseconds).
        require Nrows(M) eq dim and Ncols(M) eq dim and d gt 0 : "If HNF, LLL or Canonical is set, the matrix must be a square matrix with as many columns as the absolute dimension of the algebra, and d must be positive.";
        assert2 BaseRing(M) cmpeq Integers();
        return create_order(A : H:=M, d:=d, CheckIsKnownOrder:=CheckIsKnownOrder);
    end if;
    require Ncols(M) eq dim and BaseRing(M) cmpeq Integers() and d gt 0 : "The matrix must have integer entries and as many columns as the absolute dimension of the algebra, and d must be positive.";
    LLL:=LLL or Canonical;
    square:=Nrows(M) eq dim;
    require square or not (HNF or LLL) : "If HNF, LLL or Canonical is set, the matrix must be a square matrix.";
    // H, d as in lattice_hnf (d is not necessarily the denominator of the lattice): for the hash
    if HNF then
        // A square HNF without zero rows has full rank. That M is in HNF is not verified: a
        // second HNF would cost as much as the creation of the order.
        H:=M;
    else
        H:=hnf(M);
        require Nrows(H) eq dim : "The rows of the matrix must span a lattice of full rank.";
    end if;
    if Check gt 0 then
        // the order generated by the lattice, which contains 1 (see closure_hnf): the row of the
        // coordinates of 1 is added
        one:=Matrix(Integers(),1,dim,[ d*c : c in AbsoluteCoordinates(One(A)) ]);
        // the generators are integral if and only if the elements of a Z-basis of their lattice
        // are: the integral elements of A form a ring
        integral:=func< | forall{ g : g in MatrixQtoA(A,(1/d)*crZQ(H)) | IsIntegral(g) } >;
        // H1 and d1 as in lattice_hnf, with d1 the denominator: otherwise the first step of the
        // closure would find another d1 for the same lattice, and take one more step
        H1:=hnf(VerticalJoin(H,one));
        g:=gcd_with_entries(d,H1);
        d1:=d div g;
        if g ne 1 then
            H1:=H1 div g;
        end if;
        code,H1,d1:=closure_hnf(A,H1,d1,Check,integral);
        require code ne 1 : "The rows must all be integral to generate an order.";
        if code eq 3 then
            error "The program failed to compute the Z-algebra generated by the rows. Try to increase the parameter Check.";
        end if;
        assert code eq 0; // the lattice of H has full rank
        if hash_from_hnf(H1,d1) ne hash_from_hnf(H,d) then
            // the lattice is not an order: the order it generates, with the LLL reduction of the
            // HNF as working Z-basis (see create_order)
            return create_order(A : H:=H1, d:=d1, CheckIsKnownOrder:=CheckIsKnownOrder);
        end if;
    end if;
    // The working Z-basis is LLL-reduced by create_order, as for Order(gens), unless M is declared
    // LLL-reduced: then it is kept, marked as reduced.
    if not square or (HNF and not LLL) then
        // the LLL reduction of the HNF (the record of the HNF basis comes with the hash, see
        // zb_from_hnf)
        return create_order(A : H:=H, d:=d, CheckIsKnownOrder:=CheckIsKnownOrder);
    end if;
    // the LLL reduction of M or of the HNF (see lll_zbasis), or M itself
    Z:=zb_from_dM(A,d,M : lll:=LLL, hnf:=HNF);
    S:=create_order(A : H:=H, d:=d, Z:=Z, CheckIsKnownOrder:=CheckIsKnownOrder);
    if Canonical and not assigned S`CanonicalZBasis then
        // the canonical Z-basis depends only on the lattice: it is also the one of a known order
        S`CanonicalZBasis:=Z;
    end if;
    return S;
end intrinsic;

/// Given an étale algebra and a tuple of orders in the components of the étale algebra, it generates the direct sum order.
intrinsic Order(A::AlgEtQ , orders::Tup) -> AlgEtQOrd
{Given an étale algebra and a tuple of orders in the components of the étale algebra, it generates the direct sum order.}
    nf,embs:=Components(A);
    // ISA, not Type(S) in {...}: the orders of cyclotomic and quadratic fields have the types
    // RngCyc and RngQuad, which are subtypes of RngOrd.
    require #nf eq #orders and forall{ i : i in [1..#orders] | NumberField(orders[i]) eq nf[i]} and
forall{ S : S in orders | ISA(Type(S),RngOrd) } : "The tuple orders must consist of orders in the components of A, in the order of the components.";
    gens:=&cat[ [ embs[i](z) : z in AbsoluteBasis(orders[i]) ] : i in [1..#nf] ];
    O:=Order(gens : Check:=0); // the gens given generate a multiplicatively closed lattice in A
    assert2 O eq Order(gens);
    O`IsProductOfOrders:=<true,orders>;
    return O;
end intrinsic;

///## Equation orders
/// If $a$ is the stored primitive element of $A$, and $a$ is integral, then we refer to the order $\mathbb{Z}[a]$ as the `equation order` of $A$.

/// Returns the monogenic order of the étale algebra, which depends on the stored primitive element, defined only if the primitive element is integral.
intrinsic EquationOrder(A::AlgEtQ) -> AlgEtQOrd
{Returns the monogenic order of the étale algebra, which depends on the stored primitive element, defined only if the primitive element is integral.}
    if not assigned A`EquationOrder then
        require IsIntegral(PrimitiveElement(A)) : "The primitive element must be integral.";
        pow:=PowerBasis(A);
        // the primitive element is pow[2] if the dimension is at least 2; in dimension 1, pow is
        // [1] and the equation order is Z
        a:=PrimitiveElement(A);
        E:=Order(pow : Check:=0); //the PowerBasis generates a multiplicatively closed lattice
        assert2 E eq Order([a]);
        E`Generators:=[a]; // I want the generator set to be small, so I put only the primitive
                           // element
        A`EquationOrder:=E;
    end if;
    return A`EquationOrder;
end intrinsic;

/// Given an étale algebra $A$, returns the order consisting of the product of the equation orders of the number fields, defined only if the primitive elements of the components of degree at least $2$ are integral.
intrinsic ProductOfEquationOrders(A::AlgEtQ)->AlgEtQOrd
{Given an étale algebra A, returns the order consisting of the product of the equation orders of the number fields, defined only if the primitive elements of the components of degree at least 2 are integral.}
    if not assigned A`ProductOfEquationOrders then
        // Magma's EquationOrder(K) is Z[K.1], defined only if K.1 is integral, and Z if K has
        // degree 1: otherwise it fails with "There is no known equation order for this field".
        // K.1 is integral if and only if the defining polynomial of K (its minimal polynomial,
        // which Magma stores without content) is monic with integer coefficients. We test the
        // polynomial and not IsIntegral(K.1), which can use random numbers (e.g. for x^8+16) and
        // so change the random choices made later.
        integral:=func< K | IsMonic(f) and forall{ c : c in Coefficients(f) | IsIntegral(c) }
                                where f:=DefiningPolynomial(K) >;
        require forall{ K : K in Components(A) | Degree(K) eq 1 or integral(K) } : "The primitive elements of the components of degree at least 2 must all be integral.";
        E:=Order( A , <EquationOrder(E) : E in Components(A)> );
        A`ProductOfEquationOrders := E;
    end if;
    return A`ProductOfEquationOrders ;
end intrinsic;

///## Maximal Order
/// If $A$ has components $K_1,\ldots,K_n$ then product $\mathcal{O}_A$ of the ring of integers $\mathcal{O}_{K_i}$ of $K_i$ is an order, which contains every other order of $A$. For this reason, we refer to $\mathcal{O}_A$ as the `maximal order` of $A$.

/// Returns the maximal order of the étale algebra $A$. It is the direct sum of the ring of integers of the number fields composing the algebra.
intrinsic MaximalOrder(A::AlgEtQ)->AlgEtQOrd
{Returns the maximal order of the étale algebra A. It is the direct sum of the ring of integers of the number fields composing the algebra.}
    if not assigned A`MaximalOrder then
        O:=Order( A , <MaximalOrder(E) : E in Components(A)> );
        O`IsMaximal:=true;
        A`MaximalOrder:=O;
    end if;
    return A`MaximalOrder;
end intrinsic;

///## The attribute `KnownOrders`
/// An étale algebra $A$ has an attribute `KnownOrders`, in which all previously constructed orders are stored.
/// Whenever the creation intrinsic for orders is called, the program checks if the order has already been constructed. This is done to prevent the creation of the same order multiple times. This check can be turned off with the appropriate parameter.

/// This procedure checks whether the given order is already in the list of known orders of the parent algebra. If so then it replaces the given order with the stored copy. If not, it is added to the storage.
intrinsic IsKnownOrder(~R::AlgEtQOrd)
{This procedure checks whether the given order is already in the list of known orders of the parent algebra. If so then it replaces the given order with the stored copy. If not, it is added to the storage.}
    A:=Algebra(R);
    // A`KnownOrders is an indexed set: looking up R uses the intrinsic Hash for orders.
    if not assigned A`KnownOrders then
        A`KnownOrders:={@ R @};
    else
        i:=Index(A`KnownOrders,R);
        if i gt 0 then
            R:=A`KnownOrders[i];
        else
            // We take the indexed set out of the attribute, so that Include modifies it in place:
            // otherwise the whole set is copied, and every order in it hashed again, at every new
            // order.
            K:=A`KnownOrders;
            delete A`KnownOrders;
            Include(~K,R);
            A`KnownOrders:=K;
        end if;
    end if;
end intrinsic;

///## Main attributes of an order

/// Returns the algebra of the order.
intrinsic Algebra(S::AlgEtQOrd) -> AlgEtQ
{Returns the algebra of the order.}
  return S`Algebra;
end intrinsic;

/// Returns the stored $\mathbb{Z}$-basis of the order, the working one: it is replaced by `ZBasisLLL`, and also when a smaller $\mathbb{Z}$-basis of the same lattice becomes known (for example its Hermite normal form, computed by `myHash`), see `ReplaceZBasis`. So the coordinates returned by `AbsoluteCoordinates` refer to the $\mathbb{Z}$-basis stored at the time of the call.
intrinsic ZBasis(S::AlgEtQOrd)->SeqEnum[AlgEtQElt]
{Returns the stored Z-basis of the order, the working one: it is replaced by ZBasisLLL, and also when a smaller Z-basis of the same lattice becomes known (for example its Hermite normal form, computed by myHash), see ReplaceZBasis. So the coordinates returned by AbsoluteCoordinates refer to the Z-basis stored at the time of the call.}
    // the record is assigned at creation, its elements possibly only now (see zbasis_fmt)
    return zb_seq(S);
end intrinsic;

/// Return a set of generators as a $\mathbb{Z}$-algebra of the order.
intrinsic Generators(S::AlgEtQOrd)->SeqEnum[AlgEtQElt]
{Return a set of generators (as a Z-algebra) of the order.}
    // assigned at creation, unless the order was created from more than dim elements: then the
    // generators are the Z-basis
    if not assigned S`Generators then
        S`Generators:=ZBasis(S);
    end if;
    return S`Generators;
end intrinsic;

///## Equality
/// Equality of orders is performed using the `Hash` attribute which is constructed as follows.
/// Let $S$ be an order.
/// Let $P$ be the upper triangular Hermite normal form of the integer square matrix $d\cdot M$ where $M$ is the matrix whose rows are the coefficients of a $\mathbb{Z}$-basis of $S$ and $d$ is the least common denominator of its entries.
/// The `Hash` of $S$ is defined to be the sequence consisting of $d$ and the entries of the upper triangular part of $P$ (which are integers).
/// This hashing method has no collisions and it is independent of the choice of $\mathbb{Z}$-basis from which we start the procedure.
/// We observed that applying the in-built Hash function to the sequence defined above, while giving a smaller hash, it often leads to collisions. For this reason, equality is tested using the whole sequence.
/// The intrinsic `Hash` returns an integer computed from this sequence, which is used by Magma to build sets, indexed sets and associative arrays of orders: only orders with the same hash value are compared with `eq`, so collisions only cost an extra comparison.

/// Returns the hash of the order, the sequence described above (see the equality of orders): two orders are equal if and only if their hashes are equal.
intrinsic myHash(S::AlgEtQOrd)->SeqEnum[RngIntElt]
{Returns the hash of the order, the sequence described above (see the equality of orders): two orders are equal if and only if their hashes are equal.}
// two orders have the same hash if and only if they are equal
    if not assigned S`Hash then
        d,M:=zb_dM(S);
        H:=hnf(M);
        assert2 IsUpperTriangular(H);
        S`Hash:=hash_from_hnf(H,d);
        // the HNF is a Z-basis of S: it becomes the working one if it is smaller
        _:=replace_zbasis_if_smaller(S,zb_from_dM(Algebra(S),d,H : hnf:=true));
    end if;
    return S`Hash;
end intrinsic;

/// Returns a hash value of the order, so that equal orders have the same hash value. It is computed from the sequence returned by `myHash` and it is stored in the attribute `HashValue`. Magma uses it to build sets, indexed sets and associative arrays of orders: only orders with the same hash value are compared with `eq`. Different orders might have the same hash value: this only costs an extra comparison.
intrinsic Hash(S::AlgEtQOrd) -> RngIntElt
{Returns a hash value of the order, so that equal orders have the same hash value. It is computed from the sequence returned by myHash and it is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of orders: only orders with the same hash value are compared with eq. Different orders might have the same hash value: this only costs an extra comparison.}
    if not assigned S`HashValue then
        // The universe matters, e.g. Hash([1,2]) ne Hash([1/1,2/1]), so we make sure it is
        // Integers().
        S`HashValue:=Hash(ChangeUniverse(myHash(S),Integers()));
    end if;
    return S`HashValue;
end intrinsic;

/// Checks equality of orders.
intrinsic 'eq'(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt
{Checks equality of orders.}
    if IsIdentical(O1,O2) then
        return true;
    end if;
    require Algebra(O1) cmpeq Algebra(O2) : "The orders must be defined in the same algebra.";
    if myHash(O1) eq myHash(O2) then
        out:=true;
    else
        out:=false;
    end if;
    vprintf AlgEtQOrd,3 : "output of equality = %o\n",out;
    return out;
end intrinsic;

///## Inclusion and coordinates
/// Inclusion testing of elements, orders and ideals in a fixed order is performed by multiplying by the `inclusion matrix`, returned by `InclusionMatrix`. This matrix, which is stored in an attribute, is the inverse of the matrix with coefficients the $\mathbb{Z}$-basis of the order. If the output of the multiplication has integer coefficients then we have an inclusion.
/// The same matrix can be used to obtain the coordinates of a sequence of elements with respect to the $\mathbb{Z}$-basis.

/// Returns an integer matrix $M$ and a positive integer $d$ such that the rows of $\frac{1}{d}M$ are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of the order $S$ (see `ZBasis`), where $d$ is the smallest such integer. So `Order(Algebra(S),M,d)` returns $S$ (see `Order`), and if the stored $\mathbb{Z}$-basis of $S$ is LLL-reduced (see `ZBasisLLL`), `Order(Algebra(S),M,d : LLL, CheckIsKnownOrder:=false)` returns a new order equal to $S$, with the same stored $\mathbb{Z}$-basis.
intrinsic ZBasisMatrix(S::AlgEtQOrd) -> Mtrx, RngIntElt
{Returns an integer matrix M and a positive integer d such that the rows of (1/d)*M are the absolute coordinates of the elements of the stored ZBasis of the order S (see ZBasis), where d is the smallest such integer. So Order(Algebra(S),M,d) returns S (see Order), and if the stored ZBasis of S is LLL-reduced (see ZBasisLLL), Order(Algebra(S),M,d : LLL, CheckIsKnownOrder:=false) returns a new order equal to S, with the same stored ZBasis.}
    d,M:=zb_dM(S);
    return M,d;
end intrinsic;

/// Returns the inclusion matrix of the order $S$: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored $\mathbb{Z}$-basis of $S$ (see `ZBasis`). The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored $\mathbb{Z}$-basis (see `AbsoluteCoordinates`): they are integers if and only if the element is in $S$. The matrix is stored, and it refers to the stored $\mathbb{Z}$-basis at the time of the call (see `ReplaceZBasis`).
intrinsic InclusionMatrix(S::AlgEtQOrd) -> Mtrx
{Returns the inclusion matrix of the order S: the inverse of the matrix whose rows are the absolute coordinates of the elements of the stored ZBasis of S (see ZBasis). The absolute coordinates of an element, a row vector, times this matrix are its coordinates with respect to the stored ZBasis (see AbsoluteCoordinates): they are integers if and only if the element is in S. The matrix is stored, and it refers to the stored ZBasis at the time of the call (see ReplaceZBasis).}
    return inclusion_matrix(S);
end intrinsic;

/// Inclusion of an element in the order.
intrinsic 'in'(x::AlgEtQElt,O::AlgEtQOrd) -> BoolElt
{Inclusion of an element in the order.}
    require Algebra(x) cmpeq Algebra(O) : "The element x and the order O must be in the same algebra.";
    return all_in([x],O);
end intrinsic;

///ditto
intrinsic 'in'(x::RngIntElt,O::AlgEtQOrd) -> BoolElt
{Inclusion of elements.}
    return (Algebra(O)!x) in O;
end intrinsic;

///ditto
intrinsic 'in'(x::FldRatElt,O::AlgEtQOrd) -> BoolElt
{Inclusion of elements.}
    return (Algebra(O)!x) in O;
end intrinsic;

/// Checks if the first argument is inside the second.
intrinsic 'subset'(O1 :: AlgEtQOrd, O2 :: AlgEtQOrd) -> BoolElt
{Checks if the first argument is inside the second.}
  require Algebra(O1) cmpeq Algebra(O2) : "The orders must be in the same algebra.";
  if not Index(O2, O1) in Integers() then
    return false;
  end if;
  return all_in(Generators(O1),O2); // ring generators suffice: O2 is closed under products
end intrinsic;

/// Given an element $x$ and an order $S$, returns the coordinates of the element with respect to the stored $\mathbb{Z}$-basis of $S$.
intrinsic AbsoluteCoordinates(x::AlgEtQElt,S::AlgEtQOrd) -> SeqEnum
{Given an element x and an order S, returns the coordinates of the element with respect to the stored Z-basis of S.}
    return AbsoluteCoordinates([x],S)[1];
end intrinsic;

/// Returns the absolute coordinates of a sequence of elements  with respect to the stored $\mathbb{Z}$-basis of the given order.
intrinsic AbsoluteCoordinates(seq::SeqEnum[AlgEtQElt],O::AlgEtQOrd) -> SeqEnum
{Returns the absolute coordinates of a sequence of elements  with respect to the stored Z-basis of the given order.}
    require forall{ x : x in seq | Algebra(x) cmpeq Algebra(O)} : "The elements of seq and the order O must be in the same algebra.";
    Minv:=inclusion_matrix(O);
    M:=MatrixAtoQ(seq)*Minv;
    return [Eltseq(r) : r in Rows(M)];
end intrinsic;

/// Given an element $x$ and an order $S$ in the same algebra, returns the matrix of the multiplication by $x$ with respect to the stored $\mathbb{Z}$-basis of $S$: its $i$-th row contains the coordinates of $x$ times the $i$-th element of the $\mathbb{Z}$-basis. It has integer entries if and only if $x$ is in $S$. If the stored $\mathbb{Z}$-basis is replaced (see `ReplaceZBasis`), then the matrix refers to the new one.
intrinsic RepresentationMatrix(x::AlgEtQElt,S::AlgEtQOrd) -> AlgMatElt
{Given an element x and an order S in the same algebra, returns the matrix of the multiplication by x with respect to the stored Z-basis of S: its i-th row contains the coordinates of x times the i-th element of the Z-basis. It has integer entries if and only if x is in S. If the stored Z-basis is replaced (see ReplaceZBasis), then the matrix refers to the new one.}
    require Algebra(x) cmpeq Algebra(S) : "The element x and the order S must be in the same algebra.";
    return representation_matrix(x,S);
end intrinsic;

///## Special and random elements in an order

/// Returns the multiplicative unit of the order.
intrinsic One(S::AlgEtQOrd)->AlgEtQElt
{Returns the multiplicative unit of the order.}
    A:=Algebra(S);
    return One(A);
end intrinsic;

/// Returns the additive neutral element of the order.
intrinsic Zero(S::AlgEtQOrd)->AlgEtQElt
{Returns the additive neutral element of the order.}
    A:=Algebra(S);
    return Zero(A);
end intrinsic;

/// Returns a random element of the given order with coefficients with respect to the stored $\mathbb{Z}$-basis bounded by `bd`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
intrinsic Random(O::AlgEtQOrd , bd::RngIntElt : ZeroDivisorsAllowed:=false ) -> AlgEtQElt
{Returns a random element of the given order with coefficients with respect to the stored Z-basis bounded by bd. One can allow zero-divisors using the parameter ZeroDivisorsAllowed, which is set to false by default.}
    require bd gt 0 : "The bound bd must be a positive integer.";
    B := ZBasis(O);
    if ZeroDivisorsAllowed then
       elt:=DotProduct([ Random([-bd..bd]) : b in B ],B);
    else
        repeat
            elt:=DotProduct([ Random([-bd..bd]) : b in B ],B);
        until not IsZeroDivisor(elt);
    end if;
    return elt;
end intrinsic;

/// Returns a random element of the given order. The coefficients with respect to the stored $\mathbb{Z}$-basis can be bounded by setting the parameter `CoeffRange`. One can allow zero-divisors using the parameter `ZeroDivisorsAllowed`, which is set to false by default.
intrinsic Random(O::AlgEtQOrd : CoeffRange:=3, ZeroDivisorsAllowed:=false ) -> AlgEtQElt
{Returns a random element of the given order. The coefficients with respect to the stored Z-basis can be bounded by setting the parameter CoeffRange. One can allow zero-divisors using the parameter ZeroDivisorsAllowed, which is set to false by default.}
      return Random(O,CoeffRange : ZeroDivisorsAllowed:=ZeroDivisorsAllowed);
end intrinsic;


//----------
// Index
//----------

/// Given an order $T$ returns the absolute value of the determinant of the change of basis from a $\mathbb{Z}$-basis of $T$ to the basis of the parent algebra.
intrinsic Index(T::AlgEtQOrd) -> FldRatElt
{Given an order T returns the absolute value of the determinant of the change of basis from a Z-basis of T to the basis of the parent algebra.}
  if not assigned T`Index then
    // the determinant of (1/d)*M, see zbasis_fmt
    d,M:=zb_dM(T);
    T`Index := Abs(Determinant(M))/d^Nrows(M);
  end if;
  return T`Index;
end intrinsic;

/// Given two orders $S$ and $T$ returns the ratio of their indices, that is, the rational number `Index(T)/Index(S)`. It is returned as an integer when it is integral. If $T\subseteq S$ the output is the index of the inclusion, that is, it equals $[S:T] = \#(S/T)$.
intrinsic Index(S::AlgEtQOrd, T::AlgEtQOrd) -> Any
{Given two orders S and T returns the ratio of their indices, that is, the rational number Index(T)/Index(S). It is returned as an integer when it is integral. If T is contained in S the output is the index of the inclusion, that is, it equals [S:T] = #(S/T).}
  require Algebra(T) cmpeq Algebra(S) : "The orders must be in the same algebra.";
  elt := Index(T)/Index(S);
  if IsCoercible(Integers(), elt) then
    elt := Integers() ! elt;
  end if;
  return elt;
end intrinsic;

///## Discriminant

/// Returns the discriminant of the order $S$, that is, the determinant of the trace form $\mathrm{Tr}_{A/\mathbb{Q}}(z_iz_j)$ on a $\mathbb{Z}$-basis $z_1,\ldots,z_n$ of $S$. It does not depend on the $\mathbb{Z}$-basis. If $T$ is an overorder of $S$ then the discriminant of $S$ is $[T:S]^2$ times the discriminant of $T$.
intrinsic Discriminant(S::AlgEtQOrd) -> RngIntElt
{Returns the discriminant of the order S, that is, the determinant of the trace form Tr(z_i*z_j) on a Z-basis z_1,...,z_n of S. It does not depend on the Z-basis. If T is an overorder of S then the discriminant of S is [T:S]^2 times the discriminant of T.}
    // With B the matrix of the absolute coordinates of ZBasis(S), the trace form of ZBasis(S) is
    // B times the trace form of the absolute basis times B^T, and |det(B)| is Index(S): the
    // discriminant is Index(S)^2 times the discriminant of the absolute basis of the algebra. The
    // latter is the product of the discriminants of the bases of the components (the absolute basis
    // is their concatenation, and the trace form is block diagonal), computed once. For a component
    // K = Q[x]/(f) with its power basis, it is the discriminant of the monic polynomial f/lc(f),
    // which needs no arithmetic in K (Discriminant(K) is not it when f is not monic and integral);
    // otherwise the determinant of the trace form of Basis(K).
    if assigned S`Discriminant then
        return S`Discriminant;
    end if;
    A:=Algebra(S);
    if not assigned A`AbsoluteBasisDiscriminant then
        discs:=[];
        for K in Components(A) do
            if BaseField(K) cmpeq Rationals() and Basis(K) eq [ K.1^i : i in [0..Degree(K)-1] ] then
                f:=ChangeRing(DefiningPolynomial(K),Rationals());
                Append(~discs,Discriminant(f/LeadingCoefficient(f)));
            else
                Append(~discs,Determinant(Matrix(Rationals(),[ [ Trace(b*c) : c in Basis(K) ] : b in Basis(K) ])));
            end if;
        end for;
        A`AbsoluteBasisDiscriminant:=&*discs;
        assert2 A`AbsoluteBasisDiscriminant eq &*[ Determinant(Matrix(Rationals(),[ [ Trace(b*c) : c in Basis(K) ] : b in Basis(K) ])) : K in Components(A) ];
    end if;
    d:=Index(S)^2*A`AbsoluteBasisDiscriminant;
    assert IsIntegral(d); // S is an order: the traces of its elements are integers
    // stored: e.g. SingularPrimes and IsMaximal factor it (Magma remembers the factorizations of
    // integers, so the second Factorization is free)
    S`Discriminant:=Integers()!d;
    return S`Discriminant;
end intrinsic;

///## Product and intersection of orders

/// Returns the order generated by the orders $O_1$ and $O_2$.
intrinsic '*'(O1::AlgEtQOrd,O2::AlgEtQOrd)->AlgEtQOrd
{Returns the order generated by the orders O_1 and O_2.}
    require Algebra(O1) cmpeq Algebra(O2) : "The orders must be defined in the same algebra.";
    if O1 eq O2 then
        return O1;
    end if;
    if assigned O1`IsMaximal and O1`IsMaximal then
    //calling IsMaximal(O1) would trigger the computation of the maximal order, which might be
    //expensive
        return O1;
    end if;
    if assigned O2`IsMaximal and O2`IsMaximal then
        return O2;
    end if;
    if O1 subset O2 then
        return O2;
    end if;
    if O2 subset O1 then
        return O1;
    end if;
    gens:=Setseq( Seqset(Generators(O1) cat Generators(O2)) );
    return Order(gens);
end intrinsic;

/// Returns the order given by the intersection of two given orders.
intrinsic 'meet'(O1::AlgEtQOrd,O2::AlgEtQOrd)->AlgEtQOrd
{Returns the order given by the intersection of two given orders.}
    require Algebra(O1) cmpeq Algebra(O2) : "The orders must be defined in the same algebra.";
    if assigned O1`IsMaximal and O1`IsMaximal then
    //calling IsMaximal(O1) would trigger the computation of the maximal order, which might be
    //expensive
        return O2;
    end if;
    if assigned O2`IsMaximal and O2`IsMaximal then
        return O1;
    end if;
    if O1 eq O2 then
        return O1;
    end if;
    if O1 subset O2 then
        return O1;
    end if;
    if O2 subset O1 then
        return O2;
    end if;
    // The intersection of two orders is an order: it is created from the HNF of the intersection
    // of the lattices, and it is looked up among the known orders (see create_order).
    H,d:=meet_hnf(O1,O2);
    return create_order(Algebra(O1) : H:=H, d:=d);
end intrinsic;

///## Orders which are direct products of orders

/// Returns whether the argument is a product of orders in the components of its parent algebra. If so, it returns also a tuple containing these orders.
intrinsic IsProductOfOrdersInComponents(O::AlgEtQOrd)->BoolElt, Tup
{Returns whether the argument is a product of orders in the components of its parent algebra. If so, it returns also a tuple containing these orders.}
    return IsProductOfOrders(O);
end intrinsic;

///ditto
intrinsic IsProductOfOrders(O::AlgEtQOrd)->BoolElt, Tup
{ " } // "
    if not assigned O`IsProductOfOrders then
        A:=Algebra(O);
        idem:=OrthogonalIdempotents(A);
        test:=all_in(idem,O);
        if test then
            nf,_,projs:=Components(A);
            if #nf eq 1 then
                orders:=< Order([ projs[1](z) : z in ZBasis(O) ])  >;
            else
                zb:=ZBasis(O);
                orders:=< Order( [ projs[i](z) : z in zb ] ) : i in [1..#idem] >;
                assert2 O eq Order(A,orders);
            end if;
            if assigned O`IsMaximal and O`IsMaximal then
                // the orders of the components of the maximal order are maximal: Magma is told so,
                // as for its own MaximalOrder (e.g. ClassGroup refuses an order not known to be
                // maximal). This happens when O was found maximal by IsMaximal, without computing
                // the maximal orders of the components.
                for OL in orders do
                    SetOrderMaximal(OL,true);
                end for;
            end if;
            O`IsProductOfOrders:=<true,orders>;
        else
            O`IsProductOfOrders:=<false,<>>;
        end if;
    end if;
    return Explode(O`IsProductOfOrders);
end intrinsic;

/// Returns whether the given order is a product of orders living in some factor algebras of the parent algebra. This is equivalent to the order containing some idempotents of the algebra other than $0$ and $1$. If this is the case, it returns also a sequence of $D$ idempotents of the order, linearly independent over $\mathbb{F}_2$ as vectors in the components of the algebra, where $2^D$ is the number of idempotents of the algebra contained in the order.
intrinsic IsProductOfOrdersInFactorAlgebras(S::AlgEtQOrd)->BoolElt,SeqEnum[AlgEtQElt]
{Returns whether the given order is a product of orders living in some factor algebras of the parent algebra. This is equivalent to the order containing some idempotents of the algebra other than 0 and 1. If this is the case, it returns also a sequence of D idempotents of the order, linearly independent over F_2 as vectors in the components of the algebra, where 2^D is the number of idempotents of the algebra contained in the order.}
    if not assigned S`IsProductOfOrdersInFactorAlgebras then
        A:=Algebra(S);
        idem:=[ i : i in Idempotents(A) | i in S]; // idempotents in S
        output:=[PowerStructure(AlgEtQElt)|];
        if Seqset(idem) eq { One(A), Zero(A) } then
            S`IsProductOfOrdersInFactorAlgebras:=<false,output>;
        else
            test,D:=IsPowerOf(#idem,2);
            assert test;
            F2:=GF(2);
            V:=VectorSpace(F2,#Components(A));
            idem_inV:=[ V![ c eq 1 select F2!1 else F2!0 : c in Components(i) ] : i in idem ];
            arr:=AssociativeArray();
            for j in [1..#idem] do
                i:=idem[j];
                v:=idem_inV[j];
                n:=#[ x : x in Eltseq(v) | x eq 1 ];
                if not IsDefined(arr,n) then
                    arr[n]:=[];
                end if;
                Append(~arr[n],j);
            end for;
            W:=sub<V|>;
            n:=1;
            while Dimension(W) lt D do
                if IsDefined(arr,n) then
                    for j in arr[n] do
                        v:=idem_inV[j];
                        if not v in W then
                            Append(~output,idem[j]);
                            W:=sub<V| W,v>;
                            if Dimension(W) eq D then
                                break;
                            end if;
                        end if;
                    end for;
                end if;
                n+:=1;
            end while;
            assert #output eq D;
            assert2 OneIdeal(S) eq Ideal(S , [ z*g : z in ZBasis(S) , g in output ]);

            S`IsProductOfOrdersInFactorAlgebras:=<true, output>;
        end if;
    end if;
    return Explode(S`IsProductOfOrdersInFactorAlgebras);
end intrinsic;

///# Example 3
/// ```
/// _<x>:=PolynomialRing(Integers());
/// // We consider the following three number fields
/// K1:=NumberField(x^2-2);
/// K2:=NumberField(x^2-3);
/// K3:=NumberField(x^2-5);
/// // We define the product étale algebra A and the factor algebras B and C consisting of only the first two components and the last one, respectively.
/// B:=EtaleAlgebra([K1,K2]);
/// C:=EtaleAlgebra([K3]);
/// A,embs,projs:=DirectProduct([B,C]);
/// // The maximal order of A is the product of the three rings of integers.
/// OA:=MaximalOrder(A);
/// IsProductOfOrdersInComponents(OA);
/// // The equation order of A is not a product in any factor algebra
/// EA:=EquationOrder(A);
/// IsProductOfOrdersInFactorAlgebras(EA);
/// // Now we construct an order that is a product of an order in B and one in C, but does not admit further splittings.
/// a:=PrimitiveElement(A);
/// e1:=A![1,0,0];
/// e2:=A![0,1,1];
/// R:=Order([a*e1,a*e2]);
/// IsProductOfOrdersInFactorAlgebras(R);
/// ```

/* TESTS

    printf "### Testing Orders:";
    //AttachSpec("../spec");
    SetVerbose("AlgEtQOrd",1);
    SetAssertions(2);

    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    O1:=Order(Basis(A));
    _:=ZBasis(O1);
    _:=Generators(O1);
    O2:=Order(AbsoluteBasis(A) : Check:=0);
    O3:=Order(AbsoluteBasis(A));
    _:=O1 eq O2;
    _:=O2 eq O3;
    assert EquationOrder(A) ne ProductOfEquationOrders(A);
    printf ".";

    // we test KnownOrders
    OA:=MaximalOrder(A);
    O:=Order(ZBasis(OA));
    assert assigned O`IsMaximal; //at creation O<-OA since we call IsKnownOrder
    assert O eq OA;
    printf ".";

    ff:=Conductor(EquationOrder(A));
    T:=MultiplicatorRing(ff);
    assert T in A`KnownOrders;
    // these two attributes are assigned when we created OA above.
    assert assigned T`IsMaximal and assigned T`IsProductOfOrders;
                                                                  // hence T points to the same
                                                                  // memory spot of OA
    printf ".";

    O:=Order(ZBasis(OA));
    assert IsProductOfOrders(O);
    assert IsMaximal(O);
    printf ".";

    O:=MaximalOrder(A);
    G:=[[ Random(O) : i in [1..3] ] : i in [1..100]];
    S:=[ Order(s) : s in G ];
    _:=#Seqset(S);
    printf ".";

    assert forall{z : z in ZBasis(O1) | z in O1 };
    for O in [O1,O2,O3] do
        for i in [1..100] do
            elt:=Random(O);
            assert elt in O;
            abs:=AbsoluteCoordinates(elt,O);
            assert abs eq AbsoluteCoordinates([elt],O)[1];
            assert elt eq DotProduct(abs,ZBasis(O));
        end for;
    end for;
    printf ".";

    seq:=[x^2-5*25,x^2-7*49];
    seq:=[NumberField(f) : f in seq];
    A:=EtaleAlgebra(seq);
    O1:=Order(Basis(A));
    O2:=Order(AbsoluteBasis(A));
    assert O1 eq O2;
    for O in [O1,O2] do
        for i in [1..100] do
            assert Random(O) in O;
        end for;
    end for;
    printf ".";

    E1:=EquationOrder(A);
    E2:=ProductOfEquationOrders(A);
    E3:=Order(A,<EquationOrder(seq[1]) , MaximalOrder(seq[2])>);
    E4:=Order(A,<MaximalOrder(seq[1]) , EquationOrder(seq[2])>);
    OA:=MaximalOrder(A);
    for E in [E1,E2,E3,E4] do
        _:=Index(OA,E);
    end for;
    assert E1 subset E2;
    assert E1 subset E3;
    assert E3*E4 eq OA;
    assert OA meet E1 eq E1;
    assert not E2 meet E1 eq E2;
    printf ".";

    // testing Hash: sets, indexed sets and associative arrays of orders, also when the hash values
    // collide
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+3)*(x^2+27));
    oo:=FindOverOrders(EquationOrder(A)); // distinct orders
    assert #oo eq 85;
    assert #Seqset(oo) eq #oo and #{@ S : S in oo @} eq #oo;
    // copies: the same orders, as new objects whose hash is computed from scratch
    copies1:=[ Order(ZBasis(S) : Check:=0, CheckIsKnownOrder:=false) : S in oo ];
    copies2:=[ Order(ZBasis(S) cat [One(A)] : CheckIsKnownOrder:=false) : S in oo ];
    assert forall{ i : i in [1..#oo] | Hash(copies1[i]) eq Hash(oo[i]) and Hash(copies2[i]) eq Hash(oo[i]) };
    X:={@ S : S in oo @};
    assert forall{ i : i in [1..#oo] | Index(X,copies1[i]) eq i and copies2[i] in X };
    assert #Seqset(oo cat copies1 cat copies2) eq #oo;
    AA:=AssociativeArray();
    for i in [1..#oo] do AA[oo[i]]:=i; end for;
    assert #Keys(AA) eq #oo;
    assert forall{ i : i in [1..#oo] | AA[copies1[i]] eq i and AA[copies2[i]] eq i };
    printf ".";
    // Forced collisions: all the copies get the same hash value, stored in the attribute HashValue.
    // We do not modify the orders in oo, since they are stored in A`KnownOrders.
    for S in copies1 cat copies2 do T:=S; T`HashValue:=0; end for; // T and S are the same object
    assert #{ Hash(S) : S in copies1 cat copies2 } eq 1;
    assert #Seqset(copies1) eq #oo;
    assert #Seqset(copies1 cat copies2) eq #oo;
    X:={@ S : S in copies1 @};
    assert forall{ i : i in [1..#oo] | Index(X,copies2[i]) eq i };
    AA:=AssociativeArray();
    for i in [1..#oo] do AA[copies1[i]]:=i; end for;
    assert #Keys(AA) eq #oo;
    assert forall{ i : i in [1..#oo] | AA[copies2[i]] eq i };
    printf ".";

    // components given by QuadraticField and CyclotomicField: their maximal orders have types
    // RngQuad and RngCyc
    A:=EtaleAlgebra([QuadraticField(-5),CyclotomicField(5)]);
    O:=MaximalOrder(A);
    assert IsMaximal(O);
    test,OasProd:=IsProductOfOrders(O);
    assert test and [ Type(S) : S in OasProd ] eq [ RngQuad, RngCyc ];
    P:=PicardGroup(O);
    assert #P eq 2; // the class numbers of Q(sqrt(-5)) and Q(zeta_5) are 2 and 1
    printf ".";

    // The hashes stored without computing them (from an HNF computed anyway, or copied from an
    // object with the same lattice) must be the ones computed from scratch: we compare with fresh
    // copies, built from the Z-bases, which compute their hash. Intersections of orders and of
    // ideals, ZBasisLLL, restriction of ideals, OneIdeal.
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+5)*(x^4+16));
    E:=EquationOrder(A);
    oo:=OverOrders(E);
    fresh_order:=function(S)
        F:=Order(ZBasis(S) : Check:=0, CheckIsKnownOrder:=false);
        delete F`Hash; // stored by ZBasisLLL at creation: we want it computed from scratch by
                       // myHash
        return F;
    end function;
    fresh_ideal:=func< I | Ideal(Order(I),ZBasis(I)) >; // its hash is computed by ZBasis or myHash
    for i,j in [1..#oo by 3] do
        S:=oo[i] meet oo[j];
        assert myHash(S) eq myHash(fresh_order(S));
    end for;
    pp:=SingularPrimes(E);
    ids:=[ P^2 : P in pp ] cat [ Conductor(E), 2*OneIdeal(E), Ideal(E,[A!7,PrimitiveElement(A)+1]) ];
    for I,J in ids do
        nested:=I subset J or J subset I; // then meet returns one of them, as it is
        K:=I meet J;
        assert (nested or assigned K`Hash) and myHash(K) eq myHash(fresh_ideal(K));
    end for;
    for I in ids do
        J:=fresh_ideal(I);
        // a Z-basis but no hash: ZBasisLLL computes the hash and stores it (a copy of the record of
        // the Z-basis of I, not LLL-reduced)
        Z:=I`ZBasis; Z`lll:=false; J`ZBasis:=Z;
        assert not assigned J`Hash;
        ZBasisLLL(J);
        assert assigned J`Hash and myHash(J) eq myHash(fresh_ideal(J)) and J eq I;
        K:=RestrictToSuborder(ExtendToOverorder(I,oo[#oo]),E); // the restriction keeps the hash
        assert myHash(K) eq myHash(fresh_ideal(K));
    end for;
    for S in oo do
        assert myHash(OneIdeal(S)) eq myHash(fresh_ideal(OneIdeal(S))) and myHash(OneIdeal(S)) eq myHash(S);
    end for;
    printf ".";

    // Check:=1 suffices when one enlargement is needed; EquationOrder needs an integral primitive
    // element
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^3-2);
    assert Order([PrimitiveElement(A)] : Check:=1) eq EquationOrder(A);
    _<y>:=PolynomialRing(Rationals());
    failed:=false; try _:=EquationOrder(EtaleAlgebra(y^2-1/2)); catch e failed:=true; end try; assert failed;
    // in dimension 1 the equation order is Z, generated by the primitive element (an integer), also
    // when it is already known as the maximal order
    for A in [ EtaleAlgebra(x-1), EtaleAlgebra(x), EtaleAlgebra([NumberField(y-3 : DoLinearExtension)]) ] do
        O:=MaximalOrder(A);
        E:=EquationOrder(A);
        assert E eq O and Generators(E) eq [PrimitiveElement(A)] and ProductOfEquationOrders(A) eq O;
    end for;
    E:=EquationOrder(EtaleAlgebra(x+5));
    assert E eq Order([One(Algebra(E))]);
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    // ProductOfEquationOrders: a component of degree at least 2 whose primitive element is not
    // integral is refused with a clear message (Magma's EquationOrder has none for it), while a
    // component of degree 1 has equation order Z
    A:=EtaleAlgebra([NumberField(2*y^2+1), NumberField(3*y^2+1)]);
    failed:=false; try _:=ProductOfEquationOrders(A); catch e failed:="must all be integral" in words(e); end try; assert failed;
    A:=EtaleAlgebra([NumberField(2*y-1 : DoLinearExtension), NumberField(y^2+1)]);
    assert ProductOfEquationOrders(A) eq MaximalOrder(A);
    printf ".";
    // with Check:=0, fewer elements than the dimension are refused
    A:=EtaleAlgebra(x^3-2);
    failed:=false; try _:=Order([One(A)] : Check:=0); catch e failed:=true; end try; assert failed;
    printf ".";
    // The creation of orders (see create_order). At assertion level 2 a lattice which is not closed
    // under multiplication is refused, whether it is given by a Z-basis or by more elements, and
    // so is one which does not contain 1.
    a:=PrimitiveElement(A);
    for gens in [ [One(A),a,4*a^2], [One(A),a,4*a^2,One(A)+a], [2*One(A),2*a,2*a^2], [a,a^2,A!2] ] do
        failed:=false; try _:=Order(gens : Check:=0, CheckIsKnownOrder:=false); catch e failed:=true; end try; assert failed;
    end for;
    // The attributes of a new order, for each way of giving its lattice: from the closure, the
    // stored generators are the given ones; from more elements than the dimension, the generators
    // are the Z-basis; from a Z-basis, the generators are its elements. In each case the hash is
    // the one computed from scratch, the working Z-basis is LLL-reduced and spans the lattice.
    _<x>:=PolynomialRing(Integers());
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2)*(x-1)), EtaleAlgebra(x^4+6*x^2+25) ] do
        a:=PrimitiveElement(A);
        O:=MaximalOrder(A);
        dim:=AbsoluteDimension(A);
        E:=Order([ 6*a ]);
        zbE:=[ One(A) ] cat [ (6*a)^i : i in [1..dim-1] ];
        T:=Order(zbE cat [ 3*z : z in ZBasis(O) ] : Check:=0); // E+3O
        news:=[* <Order([ 6*a, 36*a^2 ] : CheckIsKnownOrder:=false), [ 6*a, 36*a^2 ]>,
                 <Order(zbE cat [ 6*a+1 ] : Check:=0, CheckIsKnownOrder:=false), []>,
                 <Order(zbE : Check:=0, CheckIsKnownOrder:=false), zbE>,
                 <Order([ 2*z : z in ZBasis(O) ]) meet T, []> *];
        for t in news do
            S:=t[1];
            assert S`ZBasis`lll and assigned S`Hash and #ZBasis(S) eq dim;
            if #t[2] gt 0 then
                assert Seqset(Generators(S)) eq Seqset(t[2]);
            else
                assert Generators(S) eq ZBasis(S);
            end if;
            F:=Order(ZBasis(S) : CheckIsKnownOrder:=false); // the closure of the Z-basis
            assert myHash(F) eq myHash(S) and One(A) in S;
        end for;
        assert news[1][1] eq E and news[2][1] eq E and news[3][1] eq E;
        // the intersection S of S1 = Z+2O and T, which are not contained in each other: S is
        // contained in both, and [S1:S] = [S1+T:T] for the lattice S1+T
        S:=news[4][1];
        S1:=Order([ 2*z : z in ZBasis(O) ]);
        assert not S1 subset T and not T subset S1 and S subset S1 and S subset T;
        assert Index(S)*Index(Ideal(E,ZBasis(S1) cat ZBasis(T))) eq Index(S1)*Index(T);
        // a known order is returned as it is
        assert IsIdentical(Order(zbE : Check:=0),E) and IsIdentical(Order(zbE cat [ 6*a+1 ] : Check:=0),E);
    end for;
    printf ".";
    // Discriminant: the determinant of the trace form on a Z-basis, which does not depend on the
    // Z-basis; disc(S) = [T:S]^2*disc(T) for an overorder T; the maximal order has the product of
    // the discriminants of the maximal orders of the components (also for a component of degree 1
    // and a non-monic defining polynomial).
    _<y>:=PolynomialRing(Rationals());
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2)*(x-1)), EtaleAlgebra(x^6+3*x^5+99*x^2+2997),
               EtaleAlgebra([NumberField(2*y^2+1), NumberField(y^3-y/2+1/3)]) ] do
        O:=MaximalOrder(A);
        S:=Order([ 6*z : z in ZBasis(O) ]);
        for R in [ S, O ] do
            zb:=ZBasis(R);
            assert Discriminant(R) eq Determinant(Matrix([ [ AbsoluteTrace(a*b) : b in zb ] : a in zb ]));
        end for;
        assert Discriminant(S) eq Index(O,S)^2*Discriminant(O);
        assert Discriminant(O) eq &*[ Discriminant(MaximalOrder(K)) : K in Components(A) ];
        zb:=ZBasis(S);
        ReplaceZBasis(S,[ zb[1] ] cat [ zb[i]+(i+1)*zb[1] : i in [2..#zb] ] : Force:=true);
        zb:=ZBasis(S);
        assert Discriminant(S) eq Determinant(Matrix([ [ AbsoluteTrace(a*b) : b in zb ] : a in zb ]));
    end for;
    printf ".";
    // RepresentationMatrix with respect to the Z-basis of an order S: the i-th row contains the
    // coordinates of b times the i-th element of the Z-basis; the matrix is conjugate to the one in
    // the absolute basis, multiplicative, integral if and only if b is in S, and it refers to the
    // new Z-basis when the stored one is replaced
    _<x>:=PolynomialRing(Integers());
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2)*(x-1)), EtaleAlgebra(x^6+3*x^5+99*x^2+2997) ] do
        a:=PrimitiveElement(A);
        O:=MaximalOrder(A);
        for S in [ EquationOrder(A), O, Order([ 6*z : z in ZBasis(O) ]) ] do
            bs:=[ a, a^2-3*a+1, (a+1)/2, A!(1/3) ] cat ZBasis(O);
            for b in bs do
                M:=RepresentationMatrix(b,S);
                assert Type(M) eq AlgMatElt;
                assert [ Eltseq(r) : r in Rows(M) ] eq AbsoluteCoordinates([ b*z : z in ZBasis(S) ],S);
                assert CharacteristicPolynomial(M) eq CharacteristicPolynomial(RepresentationMatrix(b));
                assert CanChangeRing(M,Integers()) eq (b in S);
            end for;
            assert RepresentationMatrix(bs[1]*bs[2],S) eq RepresentationMatrix(bs[1],S)*RepresentationMatrix(bs[2],S);
            zb:=ZBasis(S);
            ReplaceZBasis(S,[ zb[1] ] cat [ zb[i]+(i+1)*zb[1] : i in [2..#zb] ] : Force:=true);
            assert [ Eltseq(r) : r in Rows(RepresentationMatrix(a,S)) ] eq AbsoluteCoordinates([ a*z : z in ZBasis(S) ],S);
        end for;
    end for;
    printf ".";
    // Order with Check > 0, whose closure is computed from integer matrices (see
    // closure_step_hnf), gives the order spanned by the closure computed with the products of
    // elements: for one or several components, components given by polynomials that are not monic
    // or not integral (then the representation matrices are not integral), generators with
    // denominators; and the errors for generators which are not integral, which do not span a
    // lattice of full rank, or which need more steps than Check.
    closure_zbasis:=function(gens)
    // the HNF Z-basis of the ring spanned by 1, gens and their products, which is assumed to be a
    // lattice of full rank
        A:=Universe(gens);
        B:=AbsoluteBasis(A);
        L:=[ One(A) ] cat gens;
        repeat
            L_old:=L;
            M:=Matrix([ AbsoluteCoordinates(z) : z in L cat [ a*b : a,b in L ] ]);
            d:=Denominator(M);
            H:=HermiteForm(ChangeRing(d*M,Integers()));
            L:=[ (1/d)*DotProduct(ChangeUniverse(Eltseq(H[i]),Rationals()),B) : i in [1..Rank(H)] ];
        until L eq L_old;
        assert #L eq #B;
        return L;
    end function;
    _<x>:=PolynomialRing(Integers());
    _<y>:=PolynomialRing(Rationals());
    for A in [ EtaleAlgebra((x^2+5)*(x^3-2)*(x-1)), EtaleAlgebra(x^6+3*x^5+99*x^2+2997),
               EtaleAlgebra(x^4+6*x^2+25), EtaleAlgebra([NumberField(2*y^2+1), NumberField(y^3-y/2+1/3)]),
               EtaleAlgebra([NumberField(4*y^2+1), NumberField(9*y^4-2), NumberField(y-1/2 : DoLinearExtension)]) ] do
        O:=MaximalOrder(A);
        zb:=ZBasis(O);
        n:=#zb;
        a:=&+[ i*zb[i] : i in [1..n] ]; // an element of O which generates A
        gs:=[ [a], [a,zb[n]], [3*a,2*zb[n]-zb[1]], [ 6*z : z in zb ], zb[2..n], [ a^2, 2*a ] ];
        if IsIntegral(PrimitiveElement(A)) then
            Append(~gs,[PrimitiveElement(A)]);
        end if;
        for gens in gs do
            S:=Order(gens);
            assert S eq Order(closure_zbasis(gens) : Check:=0);
            assert IsIdentical(S,Order(gens : Check:=10)); // the copy in A`KnownOrders
        end for;
        assert IsIdentical(Order(zb),O);
        // the errors: not integral, not a lattice of full rank (the idempotents of the components
        // span a lattice whose rank is the number of components), more steps than Check
        failed:=false; try _:=Order([a/2]); catch e failed:="must all be integral" in words(e); end try; assert failed;
        failed:=false; try _:=Order(OrthogonalIdempotents(A)); catch e failed:="not a full" in words(e); end try; assert failed;
        failed:=false; try _:=Order([a] : Check:=1); catch e failed:="increase the parameter Check" in words(e); end try; assert failed;
        // the integrality is tested after the first step of the closure, unless this step finds the
        // same lattice: the same error with Check 1, and with integral generators besides a/2
        failed:=false; try _:=Order([a/2] : Check:=1); catch e failed:="must all be integral" in words(e); end try; assert failed;
        failed:=false; try _:=Order(zb cat [a/2]); catch e failed:="must all be integral" in words(e); end try; assert failed;
    end for;
    printf ".";

    // Order(A,M,d) from an integer matrix, and the accessors ZBasisMatrix and InclusionMatrix
    // the integer matrix d*(coordinates of zb), for a d which makes it integral
    int_mat:=func< zb, d | Matrix(Integers(),[ [ Integers()!(d*c) : c in AbsoluteCoordinates(z) ] : z in zb ]) >;
    // whether f() fails with an error whose message contains msg
    fails:=function(f,msg)
        try
            _:=f();
        catch e
            return msg in words(e);
        end try;
        return false;
    end function;
    for f in [ x^4+6*x^2+25, (x^2+5)*(x^3-2), x^6+3*x^5+99*x^2+2997 ] do
        A:=EtaleAlgebra(f);
        dim:=AbsoluteDimension(A);
        E:=EquationOrder(A);
        O:=MaximalOrder(A);
        a:=PrimitiveElement(A);
        T:=Order([ One(A), 2*a ]); // a non-maximal overorder of E, often
        for S in [ E, O, T ] do
            M,d:=ZBasisMatrix(S);
            assert d eq Denominator(Matrix([ AbsoluteCoordinates(z) : z in ZBasis(S) ]));
            assert M eq int_mat(ZBasis(S),d);
            // the coordinates: the matrix of the Z-basis times the inclusion matrix is the
            // identity, and the coordinates of elements are read with it
            Minv:=InclusionMatrix(S);
            assert (1/d)*ChangeRing(M,Rationals())*Minv eq IdentityMatrix(Rationals(),dim);
            for x in [ Random(S,3), Random(O,3)/2 ] do
                c:=Eltseq(Vector(AbsoluteCoordinates(x))*Minv);
                assert c eq AbsoluteCoordinates(x,S) and (x in S) eq forall{ t : t in c | IsIntegral(t) };
            end for;
            // the round trip: the known order itself, or a new one with the LLL-reduced Z-basis
            assert IsIdentical(Order(A,M,d),S) and IsIdentical(Order(A,M,d : Check:=0),S);
            for k in [ 0, 100 ] do
                S1:=Order(A,M,d : Check:=k, CheckIsKnownOrder:=false);
                assert not IsIdentical(S1,S) and S1 eq S and S1`ZBasis`lll and S1`Hash eq myHash(S);
            end for;
            // the same Z-basis, when it is LLL-reduced, also with another denominator
            ZBasisLLL(S);
            M,d:=ZBasisMatrix(S);
            for k in [ 1, 3 ] do
                S1:=Order(A,k*M,k*d : LLL, Check:=0, CheckIsKnownOrder:=false);
                assert ZBasis(S1) eq ZBasis(S) and ZBasisMatrix(S1) eq M and S1`ZBasis`lll;
            end for;
            // HNF: the hash is read from it, and the working Z-basis is LLL-reduced
            H:=HermiteForm(M);
            S1:=Order(A,H,d : HNF, Check:=0, CheckIsKnownOrder:=false);
            assert S1`ZBasis`lll and S1 eq S and S1`Hash eq myHash(S);
            // a square matrix which is not LLL-reduced: reduced
            U:=Matrix(Integers(),dim,dim,[ i eq j select 1 else (j eq i+1 select 5 else 0) : i,j in [1..dim] ]);
            S1:=Order(A,U*M,d : Check:=0, CheckIsKnownOrder:=false); // the same lattice
            assert ZBasisMatrix(S1) ne U*M;
            assert S1`ZBasis`lll and S1 eq S;
            // LLL: kept, and not reduced again
            L:=LLL(M);
            S1:=Order(A,L,d : LLL, Check:=0, CheckIsKnownOrder:=false);
            assert S1`ZBasis`lll and not S1`ZBasis`hnf and ZBasisMatrix(S1) eq L;
            ZBasisLLL(S1);
            assert ZBasisMatrix(S1) eq L and S1 eq S;
            // HNF and LLL together
            S1:=Order(A,H,d : HNF, LLL, Check:=0, CheckIsKnownOrder:=false);
            assert S1`ZBasis`lll and S1`ZBasis`hnf and ZBasisMatrix(S1) eq H;
            // Canonical: also the canonical Z-basis
            zbc:=ZBasisLLLFromHNF(S);
            C:=int_mat(zbc,d);
            S1:=Order(A,C,d : Canonical, Check:=0, CheckIsKnownOrder:=false);
            assert assigned S1`CanonicalZBasis and S1`ZBasis`lll and ZBasisMatrix(S1) eq C;
            assert ZBasisLLLFromHNF(S1) eq zbc and ZBasis(S1) eq zbc and S1 eq S;
            // a longer matrix: the HNF is computed, and the working Z-basis is LLL-reduced
            S1:=Order(A,VerticalJoin(M,2*M),d : Check:=0, CheckIsKnownOrder:=false);
            assert S1 eq S and S1`ZBasis`lll;
            assert IsIdentical(Order(A,VerticalJoin(M,2*M),d),S);
        end for;
        // a lattice which is not an order: with Check > 0 the order it generates (with at most
        // Check+1 steps), with Check:=0 it is assumed to be an order, which fails at assertion
        // level 2. The lattice spanned by 1, a, 4a^2, 4a^3, ... needs 3 steps: the products with
        // a give 4a^3, 4a^4, ..., then a^2, and then a^3, ...
        gens:=[ One(A), a ] cat [ 4*a^i : i in [2..dim-1] ];
        M:=int_mat(gens,1);
        assert Order(A,M,1) eq E and Order(A,3*M,3) eq E;
        assert fails(func< | Order(A,M,1 : Check:=1) >,"increase the parameter Check");
        // the same number of steps as Order(gens)
        for k in [1..4] do
            assert fails(func< | Order(gens : Check:=k) >,"increase the parameter Check") eq
                   fails(func< | Order(A,M,1 : Check:=k) >,"increase the parameter Check");
            assert fails(func< | Order(gens : Check:=k) >,"increase the parameter Check") eq
                   fails(func< | Order(A,3*M,3 : Check:=k) >,"increase the parameter Check");
        end for;
        assert fails(func< | Order(A,M,1 : Check:=0) >,"Assertion failed");
        // the lattice of (1/2)E is not in an order
        M,d:=ZBasisMatrix(E);
        assert fails(func< | Order(A,M,2*d) >,"must all be integral");
        // the requires
        assert fails(func< | Order(A,ZeroMatrix(Integers(),dim,dim+1),1) >,"as many columns");
        assert fails(func< | Order(A,ChangeRing(M,Rationals()),d) >,"integer entries");
        assert fails(func< | Order(A,M,-d) >,"integer entries");
        assert fails(func< | Order(A,RowSubmatrix(M,dim-1),d) >,"full rank");
        M0:=M; M0[dim]:=M0[1];
        assert fails(func< | Order(A,M0,d) >,"full rank");
        assert fails(func< | Order(A,VerticalJoin(M0,M0),d) >,"full rank");
        assert fails(func< | Order(A,VerticalJoin(M,M),d : HNF) >,"square matrix");
        assert fails(func< | Order(A,VerticalJoin(M,M),d : Canonical) >,"square matrix");
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

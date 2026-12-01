/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////



freeze;

declare verbose ComplexConj, 1;

declare attributes AlgEtQ : HasComplexConjugate;
declare attributes AlgEtQOrd : IsConjugateStable;
declare attributes AlgEtQIdl : IsConjugateStable;

import "Lattices.m" : lattice_hnf, hash_from_hnf, MatrixQtoA, crZQ, zb_from_dM, is_closed;
import "Ord.m" : create_order;

///# Complex Conjugation and CM-étale algebras
/// Let $A$ be an étale algebra over $\mathbb{Q}$ with components $K_1\times\cdots\times K_n$.
/// We say that $A$ `has complex conjugation` if it has an involution $\overline{\cdot}$ such that $\varphi(\overline{a})=\overline{\varphi(a)}$ for every $a\in A$ and every homomorphism $\varphi:A\to\mathbb{C}$. This happens if and only if every component $K_i$ is a CM-field or a totally real field, on which the involution is the identity (see `HasComplexConjugate`). We say that $A$ is a `CM-étale algebra` if every component $K_i$ is a CM-field (see `IsCMEtaleAlgebra`).
///
/// Let $A$ be an étale algebra with complex conjugation. Given an element of $A$, an order or a fractional ideal in $A$, we say that it is `conjugate stable` if it equals its complex conjugate.
/// An element $a$ of $A$ is called `totally imaginary` if $a=-\overline{a}$. An element $a$ of $A$ is totally real, that is, $\varphi(a)$ is real for every homomorphism $\varphi:A\to\mathbb{C}$, if and only if $a=\overline{a}$. Totally real and totally positive elements are defined in every étale algebra, also when it has no complex conjugation: see the section on them below.

/// Returns whether $A$ has a complex conjugation, that is, whether every component is a CM-field or a totally real field (on which complex conjugation is the identity). The CM-étale algebras are the ones whose components are all CM-fields (see `IsCMEtaleAlgebra`).
intrinsic HasComplexConjugate(A::AlgEtQ) -> BoolElt
{Returns whether A has a complex conjugation, that is, whether every component is a CM-field or a totally real field (on which complex conjugation is the identity). The CM-étale algebras are the ones whose components are all CM-fields (see IsCMEtaleAlgebra).}
    if not assigned A`HasComplexConjugate then
        A`HasComplexConjugate:=forall{L : L in A`Components[1] | HasComplexConjugate(L)};
    end if;
    return A`HasComplexConjugate;
end intrinsic;

intrinsic ComplexConjugate(x::AlgEtQElt) -> AlgEtQElt
{Returns the complex conjugate of the argument.}
    A:=Parent(x);
    require HasComplexConjugate(A) : "the algebra must have a complex conjugation: every component must be a CM-field or totally real";
    return A!<ComplexConjugate(xi) : xi in Components(x)>;
end intrinsic;

/// Given an order $O$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $O$ is conjugate stable and the complex conjugate.
intrinsic IsConjugateStable(O::AlgEtQOrd) -> BoolElt,AlgEtQOrd
{Given an order O in an étale algebra with complex conjugation (see HasComplexConjugate), returns whether O is conjugate stable and the complex conjugate.}
    if not assigned O`IsConjugateStable then
        // Complex conjugation is a ring automorphism of the algebra: the conjugates of a Z-basis of
        // O are a Z-basis of the conjugate order Ob. So the closure under multiplication of Order
        // (the products of the generators and their HNFs) and its test that the generators are
        // integral (one minimal polynomial each) are not needed: one HNF gives the hash of Ob.
        conj:=[ ComplexConjugate(x) : x in ZBasis(O) ];
        H,d:=lattice_hnf(conj);
        hash:=hash_from_hnf(H,d);
        assert2 is_closed(conj,H,d); // the lattice is closed under multiplication
        if hash eq myHash(O) then
            // Ob is not created: O itself is returned, with its attributes
            O`IsConjugateStable:=<true,O>;
        else
            // Ob is created as Order(conj) creates it after the closure: the generators are the
            // conjugates (in the order of a set, as there) and the Z-basis is the LLL reduction of
            // the HNF. It is looked up among the known orders: a known order is returned as it is,
            // so that equal orders stay identical objects, which share their attributes (and some
            // caches compare orders with IsIdentical, e.g. the extensions of ideals in Idl.m).
            Ob:=create_order(Algebra(O),Setseq(Seqset(conj)),[],hash,true);
            Ob`IsConjugateStable:=<false,O>;
            O`IsConjugateStable:=<false,Ob>;
        end if;
    end if;
    return Explode(O`IsConjugateStable);
end intrinsic;

/// Given an order $O$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns the complex conjugate of $O$.
intrinsic ComplexConjugate(O::AlgEtQOrd) -> AlgEtQOrd
{Given an order O in an étale algebra with complex conjugation (see HasComplexConjugate), returns the complex conjugate of O.}
    _,Ob:=IsConjugateStable(O); //if stable Ob = O, to preserve attributes!
    return Ob;
end intrinsic;

/// Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $I$ is conjugate stable and the complex conjugate. If the order of $I$ is not conjugate stable, then the second output will be defined over the complex conjugate of the order.
intrinsic IsConjugateStable(I::AlgEtQIdl) -> BoolElt,AlgEtQIdl
{Given a fractional ideal I in an étale algebra with complex conjugation (see HasComplexConjugate), returns whether I is conjugate stable and the complex conjugate. If the order of I is not conjugate stable, then the second output will be defined over the complex conjugate of the order.}
    if not assigned I`IsConjugateStable then
        O:=Order(I);
        is_stableO,Ob:=IsConjugateStable(O);
        conj:=[ ComplexConjugate(x) : x in ZBasis(I) ];
        Ib:=Ideal(Ob,conj);
        // conj is a Z-basis of Ib: its HNF gives the ZBasis and the hash that ZBasis(Ib) would
        // compute from the dim^2 products of conj with ZBasis(Ob).
        H,d:=lattice_hnf(conj);
        Ib`ZBasis:=zb_from_dM(Algebra(I),d,H : hnf:=true);
        Ib`Hash:=hash_from_hnf(H,d);
        if not is_stableO then
            is_stable:=false; //can't compare I and Ib since they are defined over different orders
        else
            is_stable:=I eq Ib;
        end if;
        if is_stable then
            I`IsConjugateStable:=<true,I>;
        else
            I`IsConjugateStable:=<false,Ib>;
            // Complex conjugation is an involution: the conjugate of Ib is I, over the conjugate O
            // of Ob (see IsConjugateStable for orders), and Ib is not conjugate stable either: if
            // O is not stable, neither is Ob, the order of Ib; otherwise Ib ne I. So a second
            // conjugation returns I, with its attributes.
            Ib`IsConjugateStable:=<false,I>;
        end if;
    end if;
    return Explode(I`IsConjugateStable);
end intrinsic;

/// Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns the complex conjugate of $I$. If the order of $I$ is not conjugate stable, then the second output will be defined over the complex conjugate of the order.
intrinsic ComplexConjugate(I::AlgEtQIdl) -> AlgEtQIdl
{Given a fractional ideal I in an étale algebra with complex conjugation (see HasComplexConjugate), returns the complex conjugate of I. If the order of I is not conjugate stable, then the second output will be defined over the complex conjugate of the order.}
    _,Ib:=IsConjugateStable(I); //if stable Ib = I, to preserve attributes!
    return Ib;
end intrinsic;

/* TESTS

    printf "### Testing Complex Conjugation:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=x^4 + 6*x^2 + 25;
    K:=EtaleAlgebra(f);
    pi:=PrimitiveElement(K);
    pib:=ComplexConjugate(pi);
    assert pib eq 5/pi;
    R:=Order([pi,pib]);
    oo:=FindOverOrders(R);
    O:=MaximalOrder(K);
    S:=[ S : S in oo | Index(O,S) eq 8 ][1]; // there is only one order of index 8, so conjugate
                                             // stable
    assert IsConjugateStable(R);
    assert IsConjugateStable(TraceDualIdeal(R));
    assert IsConjugateStable(O);
    assert IsConjugateStable(TraceDualIdeal(O));
    assert IsConjugateStable(S);
    assert IsConjugateStable(TraceDualIdeal(S));
    assert not IsConjugateStable(EquationOrder(K));
    printf ".";
    // the ZBasis and the hash of the conjugate ideal, set from the conjugates of a Z-basis, are the
    // ones computed from its generators
    // (for a conjugate stable ideal the second output is the ideal itself)
    E:=EquationOrder(K);
    pi:=PrimitiveElement(K);
    checked:=0;
    for I in [ TraceDualIdeal(E), Ideal(E,[ K!2, pi+1 ]), Ideal(E,[ K!3, pi^2+pi+1 ]) ] do
        stable,Ib:=IsConjugateStable(I);
        if not stable then
            Ib2:=Ideal(Order(Ib),Generators(Ib));
            assert ZBasis(Ib) eq ZBasis(Ib2) and myHash(Ib) eq myHash(Ib2);
            checked+:=1;
        end if;
    end for;
    assert checked gt 0;
    printf ".";
    // the conjugate of an order, created from the HNF of the conjugates of a Z-basis, is the one
    // that Order creates with its closure under multiplication, and its conjugate is the order
    // itself. The overorders of R are conjugate stable. The conjugate of the equation order E2 of a
    // new algebra is not known: it is created; a copy of E2 gets it back as a known order.
    E2:=EquationOrder(EtaleAlgebra(f));
    nonstable:=0; created:=0;
    for T in oo cat [ E2, Order(ZBasis(E2) : Check:=0, CheckIsKnownOrder:=false) ] do
        _:=myHash(T); // the working Z-basis is not replaced below: the generators depend on it
        conj:=[ ComplexConjugate(x) : x in ZBasis(T) ];
        Tb2:=Order(conj : CheckIsKnownOrder:=false);
        known:=exists{ U : U in Algebra(T)`KnownOrders | U eq Tb2 };
        stable,Tb:=IsConjugateStable(T);
        assert myHash(Tb) eq myHash(Tb2) and stable eq (T eq Tb2);
        if stable then
            assert IsIdentical(Tb,T);
        else
            assert IsIdentical(ComplexConjugate(Tb),T) and IsIdentical(Tb,Order(conj));
            if not known then
                assert ZBasis(Tb) eq ZBasis(Tb2) and Generators(Tb) eq Generators(Tb2);
                created+:=1;
            end if;
            nonstable+:=1;
        end if;
    end for;
    assert nonstable eq 2 and created eq 1;
    printf ".";
    // the conjugate of the conjugate of an ideal which is not conjugate stable is the ideal itself:
    // over an order which is not conjugate stable (E) and over one which is (O); a fresh copy of
    // the conjugate gives an equal ideal over the same order
    for I in [ Ideal(E,[ K!2, pi+1 ]), pi*O ] do
        stable,Ib:=IsConjugateStable(I);
        assert not stable and IsIdentical(ComplexConjugate(Ib),I);
        stable2,I2:=IsConjugateStable(Ideal(Order(Ib),ZBasis(Ib)));
        assert not stable2 and IsIdentical(Order(I2),Order(I)) and I2 eq I;
    end for;
    assert ComplexConjugate(pi*O) eq pib*O;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/
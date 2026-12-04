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

declare verbose ComplexConj, 1;

declare attributes AlgEtQ : ComplexConjugationMatrix, // see conjugates
                           ComponentsRealOrCM; // for each component: "real" if it is a totally
                                               // real field, "CM" if it is a CM-field, "neither"
                                               // otherwise. Written only by component_types
declare attributes AlgEtQOrd : IsConjugateStable;
declare attributes AlgEtQIdl : IsConjugateStable;

import "Lattices.m" : MatrixAtoQ, MatrixQtoA;
import "Ord.m" : conjugate_order;
import "Idl.m" : conjugate_ideal;

component_types:=function(A)
// Returns, for each component L of the étale algebra A, "real" if L is totally real, "CM" if L is
// a CM-field and "neither" otherwise, computed once per algebra. In a totally real field every
// element is totally real; in a CM-field the totally real elements are the ones fixed by complex
// conjugation; in the other fields they are recognized by their minimal polynomials. Magma's
// HasComplexConjugate(L) is asked only for the fields without real embeddings; it is slow when
// the answer is no, and Magma does not remember it (x^24+2: 0.12 s the first time, 2.5 ms at
// every later call): this is why the types are stored. They answer HasComplexConjugate(A) and
// IsCMEtaleAlgebra(A), and the tests on elements in TotRealTotPos.m.
    if not assigned A`ComponentsRealOrCM then
        types:=[];
        for L in Components(A) do
            r1,r2:=Signature(L);
            if r2 eq 0 then
                Append(~types,"real");
            elif r1 eq 0 and HasComplexConjugate(L) then
                Append(~types,"CM");
            else
                Append(~types,"neither");
            end if;
        end for;
        A`ComponentsRealOrCM:=types;
    end if;
    return A`ComponentsRealOrCM;
end function;

conjugates:=function(seq)
// The complex conjugates of the elements of the sequence seq (not empty), in an étale algebra A
// with complex conjugation (see HasComplexConjugate).
// Complex conjugation is Q-linear: the coordinates of the conjugate of x in the absolute basis of A
// are the ones of x times the matrix C whose rows are the coordinates of the conjugates of the
// elements of the absolute basis. C is computed once, with ComplexConjugate, and stored in A: then
// the conjugates of a sequence cost one matrix product, and not one conjugation in a number field
// for each element (measured 2026-12-01, for a Z-basis in dimension 8, 16, 24, 40: 4, 8, 14, 30
// microseconds against 0.5, 1.9, 4.3, 40 milliseconds). This is what the conjugates of orders and
// ideals use (see conjugate_order in Ord.m and conjugate_ideal in Idl.m).
    A:=Universe(seq);
    if not assigned A`ComplexConjugationMatrix then
        A`ComplexConjugationMatrix:=MatrixAtoQ([ ComplexConjugate(b) : b in AbsoluteBasis(A) ]);
    end if;
    return MatrixQtoA(A,MatrixAtoQ(seq)*A`ComplexConjugationMatrix);
end function;

///# Totally real, CM and complex conjugation of étale algebras
/// Let $A$ be an étale algebra over $\mathbb{Q}$ with components $K_1\times\cdots\times K_n$.
/// We say that $A$ is `totally real` if $\varphi(A)\subseteq\mathbb{R}$ for every homomorphism $\varphi:A\to\mathbb{C}$, that is, if every component $K_i$ is a totally real field (see `IsTotallyReal`). A `CM-field` is a totally imaginary quadratic extension of a totally real field.
/// We say that $A$ `has complex conjugation` if it has an involution $\overline{\cdot}$ such that $\varphi(\overline{a})=\overline{\varphi(a)}$ for every $a\in A$ and every homomorphism $\varphi:A\to\mathbb{C}$. This happens if and only if every component $K_i$ is a CM-field or a totally real field, on which the involution is the identity (see `HasComplexConjugate`). We say that $A$ is a `CM-étale algebra` if every component $K_i$ is a CM-field (see `IsCMEtaleAlgebra`).
///
/// Let $A$ be an étale algebra with complex conjugation. Given an element of $A$, an order or a fractional ideal in $A$, we say that it is `conjugate stable` if it equals its complex conjugate. An ideal is considered as an ideal of its order: if this order is not conjugate stable, then the ideal is not conjugate stable, even if it equals its complex conjugate as a lattice.
/// An element $a$ of $A$ is called `totally imaginary` if $a=-\overline{a}$. An element $a$ of $A$ is totally real, that is, $\varphi(a)$ is real for every homomorphism $\varphi:A\to\mathbb{C}$, if and only if $a=\overline{a}$. Totally real and totally positive elements are defined in every étale algebra, also when it has no complex conjugation: see the section on them below.

/// Returns whether the étale algebra $A$ is totally real, that is, whether every component is a totally real field.
intrinsic IsTotallyReal(A::AlgEtQ) -> BoolElt
{Returns whether the étale algebra A is totally real, that is, whether every component is a totally real field.}
    if assigned A`ComponentsRealOrCM then
        return forall{ t : t in A`ComponentsRealOrCM | t eq "real" };
    end if;
    // The signatures decide it: the types (see component_types) would also ask Magma's
    // HasComplexConjugate for the fields without real embeddings, which costs up to a few tenths
    // of a second in degree 40 or 50.
    return forall{ L : L in Components(A) | IsTotallyReal(L) };
end intrinsic;

/// Returns whether $A$ has a complex conjugation, that is, whether every component is a CM-field or a totally real field (on which complex conjugation is the identity). The CM-étale algebras are the ones whose components are all CM-fields (see `IsCMEtaleAlgebra`).
intrinsic HasComplexConjugate(A::AlgEtQ) -> BoolElt
{Returns whether A has a complex conjugation, that is, whether every component is a CM-field or a totally real field (on which complex conjugation is the identity). The CM-étale algebras are the ones whose components are all CM-fields (see IsCMEtaleAlgebra).}
    // A field with real and non-real embeddings has no complex conjugation: the signatures answer
    // without the types, which ask Magma's HasComplexConjugate (slow) for the other components.
    if not assigned A`ComponentsRealOrCM and exists{ L : L in Components(A) | r1 gt 0 and r2 gt 0 where r1,r2:=Signature(L) } then
        return false;
    end if;
    return forall{ t : t in component_types(A) | t ne "neither" };
end intrinsic;

/// Returns whether $A$ is a CM-étale algebra, that is, whether every component is a CM-field.
intrinsic IsCMEtaleAlgebra(A::AlgEtQ) -> BoolElt
{Returns whether A is a CM-étale algebra, that is, whether every component is a CM-field.}
    // A CM-field has no real embeddings: as in HasComplexConjugate, the signatures answer first.
    if not assigned A`ComponentsRealOrCM and exists{ L : L in Components(A) | Signature(L) gt 0 } then
        return false;
    end if;
    return forall{ t : t in component_types(A) | t eq "CM" };
end intrinsic;

/// Returns the complex conjugate of the argument, an element of an étale algebra with complex conjugation (see `HasComplexConjugate`).
intrinsic ComplexConjugate(x::AlgEtQElt) -> AlgEtQElt
{Returns the complex conjugate of the argument, an element of an étale algebra with complex conjugation (see HasComplexConjugate).}
    A:=Parent(x);
    require HasComplexConjugate(A) : "The algebra must have a complex conjugation: every component must be a CM-field or totally real.";
    return A!<ComplexConjugate(xi) : xi in Components(x)>;
end intrinsic;

/// Given an order $O$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $O$ is conjugate stable and the complex conjugate.
intrinsic IsConjugateStable(O::AlgEtQOrd) -> BoolElt,AlgEtQOrd
{Given an order O in an étale algebra with complex conjugation (see HasComplexConjugate), returns whether O is conjugate stable and the complex conjugate.}
    if not assigned O`IsConjugateStable then
        require HasComplexConjugate(Algebra(O)) : "The algebra must have a complex conjugation: every component must be a CM-field or totally real.";
        Ob:=conjugate_order(O); // O itself, with its attributes, if O is conjugate stable
        if IsIdentical(Ob,O) then
            O`IsConjugateStable:=<true,O>;
        else
            // complex conjugation is an involution: the conjugate of Ob is O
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

/// Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns whether $I$ is conjugate stable, as an ideal of its order, and the complex conjugate. If the order of $I$ is not conjugate stable, then the answer is false, even if the lattice $I$ equals its complex conjugate, and the second output will be defined over the complex conjugate of the order.
intrinsic IsConjugateStable(I::AlgEtQIdl) -> BoolElt,AlgEtQIdl
{Given a fractional ideal I in an étale algebra with complex conjugation (see HasComplexConjugate), returns whether I is conjugate stable, as an ideal of its order, and the complex conjugate. If the order of I is not conjugate stable, then the answer is false, even if the lattice I equals its complex conjugate, and the second output will be defined over the complex conjugate of the order.}
    if not assigned I`IsConjugateStable then
        require HasComplexConjugate(Algebra(I)) : "The algebra must have a complex conjugation: every component must be a CM-field or totally real.";
        is_stableO,Ob:=IsConjugateStable(Order(I));
        Ib:=conjugate_ideal(I,Ob);
        // if the order is not conjugate stable, I and Ib are not compared: they are defined over
        // different orders
        if is_stableO and I eq Ib then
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

/// Given a fractional ideal $I$ in an étale algebra with complex conjugation (see `HasComplexConjugate`), returns the complex conjugate of $I$. If the order of $I$ is not conjugate stable, then the result will be defined over the complex conjugate of the order.
intrinsic ComplexConjugate(I::AlgEtQIdl) -> AlgEtQIdl
{Given a fractional ideal I in an étale algebra with complex conjugation (see HasComplexConjugate), returns the complex conjugate of I. If the order of I is not conjugate stable, then the result will be defined over the complex conjugate of the order.}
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
    // The conjugate of an ideal has the conjugates of what the ideal has: of its stored generators,
    // and of its working Z-basis if it is known, which is then not marked as LLL-reduced and comes
    // with the hash computed from scratch. An ideal given by generators (I1), by a Z-basis which is
    // then LLL-reduced (I2), created from an HNF, without stored generators (I3), with one
    // generator (I4). (For a conjugate stable ideal the second output is the ideal itself.)
    E:=EquationOrder(K);
    pi:=PrimitiveElement(K);
    cc:=func< seq | [ ComplexConjugate(z) : z in seq ] >;
    I1:=Ideal(E,[ K!2, pi+1 ]);
    I2:=Ideal(E,ZBasis(Ideal(E,[ K!5, pi+2 ]))); ZBasisLLL(I2);
    I3:=Ideal(E,[ K!2, pi+1 ]) meet Ideal(E,[ K!13, pi+4 ]);
    I4:=Ideal(E,[ pi+1 ]);
    assert not assigned I1`ZBasis and assigned I2`ZBasis and I2`ZBasis`lll and not assigned I3`Generators;
    checked:=0;
    for I in [ TraceDualIdeal(E), I1, I2, I3, I4 ] do
        had_gens:=assigned I`Generators;
        had_zb:=assigned I`ZBasis;
        if had_zb then
            zb:=ZBasis(I);
        end if;
        stable,Ib:=IsConjugateStable(I);
        if not stable then
            assert IsIdentical(Order(Ib),ComplexConjugate(E));
            assert assigned Ib`Generators eq had_gens and assigned Ib`ZBasis eq had_zb;
            if had_gens then
                assert Ib`Generators eq cc(I`Generators);
            end if;
            if had_zb then
                assert ZBasis(Ib) eq cc(zb) and assigned Ib`Hash and not Ib`ZBasis`lll;
            end if;
            // the conjugate ideal is the one generated by the conjugates of a Z-basis
            Ib2:=Ideal(Order(Ib),cc(ZBasis(I)));
            assert myHash(Ib) eq myHash(Ib2) and Index(Ib) eq Index(I);
            assert forall{ z : z in ZBasis(I) | ComplexConjugate(z) in Ib };
            checked+:=1;
        end if;
    end for;
    assert checked eq 5;
    assert IsInvertible(ComplexConjugate(I4)) and MultiplicatorRing(ComplexConjugate(I4)) eq ComplexConjugate(E);
    printf ".";
    // The conjugate of an order is the one that Order creates from the conjugates of a Z-basis
    // with its closure under multiplication, and its conjugate is the order itself. The overorders
    // of R are conjugate stable. The conjugate of the equation order E2 of a new algebra is not
    // known: it is created, with the conjugates of the stored generators of E2 (its primitive
    // element) and of its working Z-basis, which is not marked as LLL-reduced; a copy of E2
    // gets it back as a known order.
    E2:=EquationOrder(EtaleAlgebra(f));
    nonstable:=0; created:=0;
    for T in oo cat [ E2, Order(ZBasis(E2) : Check:=0, CheckIsKnownOrder:=false) ] do
        conj:=cc(ZBasis(T));
        Tb2:=Order(conj : CheckIsKnownOrder:=false);
        known:=exists{ U : U in Algebra(T)`KnownOrders | U eq Tb2 };
        stable,Tb:=IsConjugateStable(T);
        assert myHash(Tb) eq myHash(Tb2) and stable eq (T eq Tb2);
        if stable then
            assert IsIdentical(Tb,T);
        else
            assert IsIdentical(ComplexConjugate(Tb),T) and IsIdentical(Tb,Order(conj));
            if not known then
                assert ZBasis(Tb) eq conj and not Tb`ZBasis`lll;
                assert Generators(Tb) eq cc(Generators(T)) and #Generators(Tb) eq 1;
                assert One(Algebra(T)) in Tb and Index(Tb) eq Index(T);
                created+:=1;
            end if;
            nonstable+:=1;
        end if;
    end for;
    assert nonstable eq 2 and created eq 1;
    // an order without stored generators (created from more elements than the dimension): the
    // generators of its conjugate are the conjugate Z-basis
    A3:=EtaleAlgebra(f);
    E3:=EquationOrder(A3);
    T:=Order(ZBasis(E3) cat [ PrimitiveElement(A3)+1 ] : Check:=0, CheckIsKnownOrder:=false);
    assert not assigned T`Generators;
    Tb:=ComplexConjugate(T);
    assert not assigned Tb`Generators and ZBasis(Tb) eq cc(ZBasis(T)) and Generators(Tb) eq ZBasis(Tb);
    assert Tb eq Order(cc(Generators(E3)));
    printf ".";
    // The conjugates of orders and ideals are computed with the matrix of complex conjugation in
    // the absolute basis, stored in the algebra (see conjugates): they are the ones given by
    // ComplexConjugate, element by element. Algebras with one or several components, CM and totally
    // real ones, components given by polynomials which are not monic, and one of degree 1.
    _<y>:=PolynomialRing(Rationals());
    algs:=[* EtaleAlgebra(x^8+16), EtaleAlgebra((x^4+x^2+529)*(x^2+5)*(x^2-2)),
             EtaleAlgebra(x^6-3*x^5-3*x^4+65*x^3-48*x^2-768*x+4096),
             EtaleAlgebra([NumberField(2*y^2+1), NumberField(2*y^4+6*y^2+3), NumberField(y-1/2 : DoLinearExtension)]) *];
    nonstable:=0;
    for B in algs do
        assert HasComplexConjugate(B);
        zbO:=ZBasis(MaximalOrder(B));
        w:=&+[ i*zbO[i] : i in [1..#zbO] ];
        S:=Order([ w ] cat [ 6*z : z in zbO ]);
        zb:=ZBasis(S); gens:=Generators(S);
        stable,Sb:=IsConjugateStable(S);
        C:=B`ComplexConjugationMatrix;
        assert [ Eltseq(r) : r in Rows(C) ] eq [ AbsoluteCoordinates(ComplexConjugate(z)) : z in AbsoluteBasis(B) ];
        assert C^2 eq 1;
        assert Sb eq Order(cc(zb) : CheckIsKnownOrder:=false) and stable eq (Sb eq S);
        if not stable then
            assert ZBasis(Sb) eq cc(zb) and Generators(Sb) eq cc(gens);
            nonstable+:=1;
        end if;
        for I in [ Ideal(S,[ B!7, w+1 ]), Ideal(S,ZBasis(Ideal(S,[ B!5, w ]))), 3*TraceDualIdeal(S) ] do
            zbI:=ZBasis(I); gensI:=Generators(I);
            stableI,Ib:=IsConjugateStable(I);
            assert Ib eq Ideal(Sb,cc(zbI)) and stableI eq (stable and Ib eq I);
            if not stableI then
                assert ZBasis(Ib) eq cc(zbI) and Generators(Ib) eq cc(gensI);
                nonstable+:=1;
            end if;
        end for;
    end for;
    assert nonstable ge 8;
    printf ".";
    // IsConjugateStable and ComplexConjugate of orders and ideals require an algebra with complex
    // conjugation. In a totally real algebra the conjugation is the identity: every order and every
    // ideal is conjugate stable. In a product of a totally real field and a CM field, it is the
    // identity on the first component.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    B:=EtaleAlgebra(x^3-2);
    EB:=EquationOrder(B);
    for X in [* EB, OneIdeal(EB), Ideal(EB,[ B!2, PrimitiveElement(B) ]) *] do
        failed:=false; try _:=IsConjugateStable(X); catch e failed:="must have a complex conjugation" in words(e); end try; assert failed;
        failed:=false; try _:=ComplexConjugate(X); catch e failed:="must have a complex conjugation" in words(e); end try; assert failed;
    end for;
    B:=EtaleAlgebra((x^2-2)*(x^2-3));
    for S in FindOverOrders(EquationOrder(B)) do
        assert IsConjugateStable(S) and IsIdentical(ComplexConjugate(S),S);
        assert forall{ P : P in SingularPrimes(S) | IsConjugateStable(P) and IsIdentical(ComplexConjugate(P),P) };
    end for;
    B:=EtaleAlgebra((x^2-2)*(x^2+1));
    EB:=EquationOrder(B);
    b:=PrimitiveElement(B);
    assert Components(ComplexConjugate(b))[1] eq Components(b)[1] and ComplexConjugate(b) ne b;
    stable,EBb:=IsConjugateStable(EB);
    assert not stable and EBb eq Order([ ComplexConjugate(b) ]) and IsIdentical(ComplexConjugate(EBb),EB);
    assert IsConjugateStable(MaximalOrder(B)) and IsConjugateStable(EB*EBb) and IsConjugateStable(EB meet EBb);
    I:=Ideal(EB,[ B!3, b+1 ]);
    Ib:=ComplexConjugate(I);
    assert IsIdentical(Order(Ib),EBb) and Ib eq Ideal(EBb,[ B!3, ComplexConjugate(b)+1 ]) and IsIdentical(ComplexConjugate(Ib),I);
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
    // IsTotallyReal, HasComplexConjugate and IsCMEtaleAlgebra of algebras: totally real, CM, mixed
    // signature and totally imaginary non-CM components (x^6+108 is the Galois closure of x^3-2),
    // a component of degree 1 and non-monic polynomials. Each predicate is asked first on a fresh
    // algebra (where the signatures may answer without the types) and again once the types are
    // known, and agrees with Magma's predicates on the components. HasComplexConjugate holds also
    // for totally real components (conjugation is the identity).
    _<y>:=PolynomialRing(Rationals());
    tests:=[* <[y^2+1],true,true,false>, <[y^2-2],true,false,true>, <[y^2+1,y^2-2],true,false,false>,
              <[y^3-2],false,false,false>, <[y^4+2],false,false,false>, <[y^4+6*y^2+1,y^2+3],true,true,false>,
              <[y^6+108],false,false,false>, <[y^3-2,y^8+16],false,false,false>, <[y^8+16,y^6+108],false,false,false>,
              <[y^3-3*y+1,y-1/2],true,false,true>, <[2*y^2+1,3*y^4+1,y^2-5],false,false,false>,
              <[2*y^2+1,2*y^4+6*y^2+3,y-1/2],true,false,false>, <[2*y^2+1,2*y^4+6*y^2+3],true,true,false> *];
    preds:=[ HasComplexConjugate, IsCMEtaleAlgebra, IsTotallyReal ];
    for t in tests do
        comps:=[ NumberField(f : DoLinearExtension) : f in t[1] ];
        assert [ t[2], t[3], t[4] ] eq [ forall{ L : L in comps | HasComplexConjugate(L) },
                                        forall{ L : L in comps | HasComplexConjugate(L) and Signature(L) eq 0 },
                                        forall{ L : L in comps | IsTotallyReal(L) } ];
        for i in [1..3] do
            A:=EtaleAlgebra(comps);
            assert preds[i](A) eq t[i+1];
            assert [ p(A) : p in preds ] eq [ t[2], t[3], t[4] ];
            // the types are computed unless a component with real and non-real embeddings answers
            assert assigned A`ComponentsRealOrCM eq forall{ L : L in comps | r1 eq 0 or r2 eq 0 where r1,r2:=Signature(L) };
            _:=IsTotallyReal(One(A)); // computes the types
            assert [ p(A) : p in preds ] eq [ t[2], t[3], t[4] ];
        end for;
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/
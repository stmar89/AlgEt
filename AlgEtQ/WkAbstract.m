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
// References cited in this file:
// [ICM] S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101
//       (2020).
// [Loc] S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras",
//       J. Algebra 673 (2025).



freeze;

import "WkClasses.m" : local_orders;
import "Idl.m" : is_ideal_of;

declare verbose WkAbstract, 3;

declare attributes AlgEtQOrd: WKICMAbstractRep;

declare type AlgEtQWECM[AlgEtQWECMElt];

declare attributes AlgEtQWECM : Order,
                                Array,
                                Map,
                                One,
                                MultiplicationTable;

declare attributes AlgEtQWECMElt : Parent,
                                   Ideal,
                                   IsOne,
                                   IsIdempotent,
                                   HashValue; // the integer returned by Hash

///## Abstract representation of the weak equivalence class monoid.
/// The second method to compute $\mathcal{W}(R)$ returns an abstract representation of the monoid together with a map giving representatives. The monoid is of type `AlgEtQWECM` and each class is of type `AlgEtQWECMElt`. Classes can be created by feeding to the operator `!` an overorder $S$ of $R$, or a fractional $S$-ideal for an overorder $S$ of $R$.
/// Whenever a class is created a representative is stored in an attribute.
/// This representative can be changed using the intrinsic `SetRepresentative`.
/// Classes can be multiplied using the operator `*`. Whenever two classes are multiplied, the result is stored in the attribute `MultiplicationTable` of the monoid.


///////////////////
// AlgEtQWECMElt //
///////////////////

function CreateAlgEtQWECMElt(W,I)
// Given the weak equivalence class monoid W of an order R (of type AlgEtQWECM) and a fractional
// R-ideal I, creates an element of the monoid: to be used only when creating the weak equivalence
// class monoid.
    x:=New(AlgEtQWECMElt);
    x`Parent:=W;
    x`Ideal:=I;
    return x;
end function;

///hide-all
intrinsic Print(x::AlgEtQWECMElt)
{Print the element.}
    printf "weak equivalence class of the ideal %o", Ideal(x);
end intrinsic;

intrinsic IsCoercible(W::AlgEtQWECM, x::.) -> BoolElt, .
{Returns whether the element is coercible into W and the result of the coercion if so.}
    // the inclusions of the orders are tested by the conditions
    if Parent(x) cmpeq W then
        return true,x;
    elif Type(x) eq AlgEtQWECMElt and Order(W) subset Order(Parent(x)) then
        return true,RestrictToSuborder(Ideal(x),Order(W) : Check:=false)@@RepresentativeMap(W);
    elif Type(x) eq AlgEtQIdl and Order(W) subset Order(x) then
        return true,RestrictToSuborder(x,Order(W) : Check:=false)@@RepresentativeMap(W);
    elif Type(x) eq AlgEtQOrd and Order(W) subset x then
        return true,RestrictToSuborder(OneIdeal(x),Order(W) : Check:=false)@@RepresentativeMap(W);
    else
        return false,"";
    end if;
end intrinsic;
///hide-none

/// Given a weak equivalence class monoid $W$, coerces $x$ into $W$, when possible.
intrinsic '!'(W::AlgEtQWECM, x::.) -> AlgEtQWECMElt
{Given a weak equivalence class monoid W, coerces x into W, when possible.}
    bool,x:=IsCoercible(W,x);
    require bool : "The element must be coercible into the weak equivalence class monoid.";
    return x;
end intrinsic;

/// Returns whether the class $x$ is in the weak equivalence class monoid $W$.
intrinsic 'in'(x::AlgEtQWECMElt,W::AlgEtQWECM) -> BoolElt
{Returns whether the class x is in the weak equivalence class monoid W.}
    return Parent(x) cmpeq W;
end intrinsic;

/// Returns the parent of $x$, that is, the weak equivalence class monoid it belongs to.
intrinsic Parent(x::AlgEtQWECMElt)->AlgEtQWECM
{Returns the parent of x, that is, the weak equivalence class monoid it belongs to.}
    return x`Parent;
end intrinsic;

intrinsic Ideal(x::AlgEtQWECMElt)->AlgEtQIdl
{Returns the stored ideal representing the class.}
    return x`Ideal;
end intrinsic;

intrinsic MultiplicatorRing(x::AlgEtQWECMElt)->AlgEtQOrd
{Returns the multiplicator ring of the class.}
    return MultiplicatorRing(Ideal(x));
end intrinsic;

intrinsic 'eq'(x::AlgEtQWECMElt,y::AlgEtQWECMElt)->BoolElt
{Equality testing for classes.}
    I:=Ideal(x);
    J:=Ideal(y);
    if I eq J then
        return true;
    else
        assert3 not IsWeaklyEquivalent(I,J);
        return false;
    end if;
end intrinsic;

intrinsic Hash(x::AlgEtQWECMElt) -> RngIntElt
{Returns a hash value of the class, computed from the stored representative, so that equal classes have the same hash value. The value is stored in the attribute HashValue, and it does not change if the representative is changed with SetRepresentative. Magma uses it to build sets, indexed sets and associative arrays of classes, like the multiplication table of the monoid: only classes with the same hash value are compared with eq. Different classes might have the same hash value: this only costs an extra comparison.}
    // Each class is created only once, together with the monoid (see
    // WeakEquivalenceClassMonoidAbstract), and coercions and products return these objects: equal
    // classes are the same object. Hence the stored value stays valid when SetRepresentative
    // changes the representative, e.g. for the keys of the multiplication table.
    if not assigned x`HashValue then
        x`HashValue:=Hash(Ideal(x));
    end if;
    return x`HashValue;
end intrinsic;

/// Given a class $x$ and a fractional ideal $J$ weakly equivalent to the stored representative, changes the attribute `Ideal` of the class to $J$.
intrinsic SetRepresentative(x::AlgEtQWECMElt,J::AlgEtQIdl)
{Given a class x and a fractional ideal J weakly equivalent to the stored representative, changes the attribute Ideal of the class to J.}
    require IsWeaklyEquivalent(Ideal(x),J) : "The given ideal must define the same class.";
    x`Ideal:=J;
end intrinsic;

////////////////////////////////////////
// Operation and Multiplication Table //
///////////////////////////////////////

/// Computes the multiplication table of $W$. It is returned as an associative array where, given two classes $x$ and $y$ of $W$, the value at the key $\{x,y\}$ is $x*y$.
intrinsic MultiplicationTable(W::AlgEtQWECM)->Assoc
{Computes the multiplication table of W. It is returned as an associative array where, given two classes x and y of W, the value at the key \{x,y\} is x*y.}
    if not assigned W`MultiplicationTable then
        W`MultiplicationTable:=AssociativeArray();
    end if;
    cl:=Classes(W);
    // The key {x,y} does not depend on the order of x and y: the pairs with i le j are enough.
    // '*' fills the missing entries and only looks up the ones already computed.
    for i in [1..#cl] do
        x:=cl[i];
        for j in [i..#cl] do
            _:=x*cl[j];
        end for;
    end for;
    return W`MultiplicationTable;
end intrinsic;

intrinsic '*'(x::AlgEtQWECMElt,y::AlgEtQWECMElt)->AlgEtQWECMElt
{Returns the weak equivalence class corresponding to the product of the two given classes.}
    W:=Parent(x);
    require W eq Parent(y) : "The classes must belong to the same weak equivalence class monoid.";
    if not assigned W`MultiplicationTable then
        W`MultiplicationTable:=AssociativeArray();
    end if;
    test,z:= IsDefined(W`MultiplicationTable,{x,y});
    if test then
        return z;
    else
        if IsOne(x) then
            z:=y;
        elif IsOne(y) then
            z:=x;
        else
            z:=W!(Ideal(x)*Ideal(y));
        end if;
        W`MultiplicationTable[{x,y}]:=z;
    end if;
    return z;
end intrinsic;

/// Given a weak equivalence class $x$ and a non-negative integer $n$, returns the weak equivalence class $x^n$.
intrinsic '^'(x::AlgEtQWECMElt,n::RngIntElt)->AlgEtQWECMElt
{Given a weak equivalence class x and a non-negative integer n, returns the weak equivalence class x^n.}
    require n ge 0 : "The integer must be non-negative.";
    if n eq 0 then
        return One(Parent(x));
    elif n eq 1 then
        return x;
    elif assigned x`IsIdempotent and IsIdempotent(x) then
        return x;
    else
        // Repeated squaring through '*', which uses the multiplication table, instead of forming
        // Ideal(x)^n.
        y:=x^(n div 2);
        y:=y*y;
        return IsOdd(n) select y*x else y;
    end if;
end intrinsic;


/////////////////////////////////////
// AlgEtQWECMElt : special classes //
////////////////////////////////////

intrinsic IsOne(x::AlgEtQWECMElt)->BoolElt
{Returns whether the given class is the neutral element of the weak equivalence class monoid it belongs to.}
    if not assigned x`IsOne then
        x`IsOne:=x eq One(Parent(x));
    end if;
    return x`IsOne;
end intrinsic;

intrinsic IsIdempotent(x::AlgEtQWECMElt)->BoolElt
{Returns whether the given class is an idempotent of the weak equivalence class monoid it belongs to.}
    if not assigned x`IsIdempotent then
        x`IsIdempotent:=x*x eq x;
    end if;
    return x`IsIdempotent;
end intrinsic;

///////////////////////////////////////
// AlgEtQWECM : computation/creation //
///////////////////////////////////////

/// Given an order $R$, returns the weak equivalence class monoid $W$ of $R$ together with a map (with preimages) sending each class of $W$ to a representative (determined by WeakEquivalenceClassMonoid). See Proposition 4.1 and Definition 4.2 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic WeakEquivalenceClassMonoidAbstract(R::AlgEtQOrd) -> AlgEtQWECM,Map
{Given an order R, returns the weak equivalence class monoid W of R together with a map (with preimages) sending each class of W to a representative (determined by WeakEquivalenceClassMonoid). See Proposition 4.1 and Definition 4.2 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    if not assigned R`WKICMAbstractRep then
        if (not assigned R`OverOrders) or exists{T:T in R`OverOrders|not assigned T`WKICM_bar} then
            // Only OverOrders(R) and the WKICM_bar of the overorders are read below:
            // PopulateWKICM_bar computes them faster than separately, and does not build the
            // sequence of the classes of R
            PopulateWKICM_bar(R);
        end if;
        oo:=OverOrders(R);
        W:=New(AlgEtQWECM);
        W`Order:=R;

        arr:=AssociativeArray();
        // unit[T] is the position in arr[T] of the class of T itself, i.e. of the class whose
        // representative is an invertible T-ideal; recorded only when arr[T] has at least two
        // classes, for the cheap test in preimg below
        unit:=AssociativeArray();
        for T in oo do
            wk:=WKICM_bar(T);
            arr[T]:=[CreateAlgEtQWECMElt(W,RestrictToSuborder(I,R : Check:=false)) : I in wk];
            if #wk ge 2 then
                // the classes of WKICM_bar(T) are T-ideals
                found:=exists(k){ k : k in [1..#wk] | IsInvertible(wk[k]) };
                assert found;
                unit[T]:=k;
            end if;
        end for;
        W`Array:=arr;
        // we now defined the map
        preimg:=function(y)
            assert Order(y) eq R ;
            T:=MultiplicatorRing(y);
            // arr[T] contains exactly one representative of each weak equivalence class with
            // multiplicator ring T (the multiplicator ring is an invariant of the class [ICM,
            // Proposition 4.1]), and y is one such fractional ideal: y is weakly equivalent to
            // exactly one candidate. Hence once all the others have been excluded, the last
            // candidate matches without a test (checked at level 2).
            cands:=arr[T];
            if #cands eq 1 then
                assert2 IsWeaklyEquivalent(Ideal(cands[1]),y);
                return cands[1];
            end if;
            // The class of T first. Since T is the multiplicator ring of y, y is weakly equivalent
            // to T if and only if (T:y)(y:T)=(T:y)y equals T [ICM, Proposition 4.1], that is, iff
            // T!!y is an invertible T-ideal. IsInvertible needs one colon, IsWeaklyEquivalent two
            // colons and a product.
            k:=unit[T];
            if IsInvertible(ExtendToMultiplicatorRing(y)) then
                assert2 IsWeaklyEquivalent(Ideal(cands[k]),y);
                return cands[k];
            end if;
            others:=[ i : i in [1..#cands] | i ne k ];
            for i in others[1..#others-1] do
                if IsWeaklyEquivalent(Ideal(cands[i]),y) then
                    return cands[i];
                end if;
            end for;
            assert2 IsWeaklyEquivalent(Ideal(cands[others[#others]]),y);
            return cands[others[#others]];
        end function;

        w:=map<W->PowerStructure(AlgEtQIdl)|x:->Ideal(x),
                                            y:->preimg(y)>;
        W`Map:=w;
        R`WKICMAbstractRep:=W;
    end if;
    return R`WKICMAbstractRep,R`WKICMAbstractRep`Map;
end intrinsic;

//////////////////////////////////////////////////
// AlgEtQWECM : attributes and basic properties //
/////////////////////////////////////////////////

///hide-all
intrinsic Print(W::AlgEtQWECM)
{Print the weak equivalence class monoid.}
    printf "Weak equivalence class monoid of %o", Order(W);
end intrinsic;
///hide-none

/// Returns the order of $W$.
intrinsic Order(W::AlgEtQWECM)->AlgEtQOrd
{Returns the order of W.}
    return W`Order;
end intrinsic;

/// Returns the underlying associative array of $W$, which is indexed by the overorders of the order $R$ of $W$ and has values given by the weak equivalence classes with prescribed multiplicator ring.
intrinsic Array(W::AlgEtQWECM)->Assoc
{Returns the underlying associative array of W, which is indexed by the overorders of the order R of W and has values given by the weak equivalence classes with prescribed multiplicator ring.}
    return W`Array;
end intrinsic;

/// Returns the map from $W$ to the set of ideals which returns the representative of each class.
intrinsic RepresentativeMap(W::AlgEtQWECM)->Map
{Returns the map from W to the set of ideals which returns the representative of each class.}
    return W`Map;
end intrinsic;

intrinsic 'eq'(W::AlgEtQWECM,WW::AlgEtQWECM)->BoolElt
{Equality testing for weak equivalence class monoids, that is, if the underlying orders are equal.}
    if IsIdentical(W,WW) then
        return true;
    end if;
    return Order(W) eq Order(WW);
end intrinsic;

/// Returns the size of $W$.
intrinsic '#'(W::AlgEtQWECM)->RngIntElt
{Returns the size of W.}
    size:=0;
    for k->v in Array(W) do
        size +:= #v;
    end for;
    return size;
end intrinsic;

/// Returns the sequence of classes in $W$.
intrinsic Classes(W::AlgEtQWECM)->SeqEnum[AlgEtQWECMElt]
{Returns the sequence of classes in W.}
    // in the order of OverOrders(R), which is reproducible (the keys of the array are not)
    arr:=Array(W);
    return &cat[ arr[T] : T in OverOrders(Order(W)) ];
end intrinsic;

/// Returns the sequence of representatives of the classes in $W$.
intrinsic Representatives(W::AlgEtQWECM)->SeqEnum[AlgEtQIdl]
{Returns the sequence of representatives of the classes in W.}
    w:=RepresentativeMap(W);
    return [w(c):c in Classes(W)];
end intrinsic;

/// Returns the neutral element of $W$.
intrinsic One(W::AlgEtQWECM)->AlgEtQWECMElt
{Returns the neutral element of W.}
    if not assigned W`One then
        w:=RepresentativeMap(W);
        W`One:=OneIdeal(Order(W))@@w;
    end if;
    return W`One;
end intrinsic;

/// Returns a random element of $W$.
intrinsic Random(W::AlgEtQWECM)->AlgEtQWECMElt
{Returns a random element of W.}
    return Random(Classes(W));
end intrinsic;

/// Returns the sequence of idempotent classes of $W$.
intrinsic Idempotents(W::AlgEtQWECM)->SeqEnum[AlgEtQWECMElt]
{Returns the sequence of idempotent classes of W.}
    return [x:x in Classes(W)|IsIdempotent(x)];
end intrinsic;

////////////////////////////////
// AlgEtQWECM : localizations //
////////////////////////////////

/// Given the weak equivalence class monoid of an order $R$ in the étale algebra $K$ and a prime $P$ of $R$, returns the weak equivalence class monoid of the unique overorder of $R$ which is locally equal to $R$ at $P$ and locally maximal at every other prime. This order is $R+P^k O$, where $O$ is the maximal order of $K$ and $k$ is a non-negative big-enough integer. See Lemma 4.1, Proposition 4.3 and Theorem 4.4 of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025).
intrinsic Localization(W::AlgEtQWECM,P::AlgEtQIdl)->AlgEtQWECM
{Given the weak equivalence class monoid of an order R in the étale algebra K and a prime P of R, returns the weak equivalence class monoid of the unique overorder of R which is locally equal to R at P and locally maximal at every other prime. This order is R+P^kO, where O is the maximal order of K and k is a non-negative big-enough integer. See Lemma 4.1, Proposition 4.3 and Theorem 4.4 of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025).}
    R:=Order(W);
    require is_ideal_of(P,R) and IsPrime(P) : "P must be a maximal ideal of the underlying order of W.";
    // The order R+P^kO [Loc, Lemma 4.1]: its weak equivalence class monoid is isomorphic to the
    // monoid of the classes of fractional R-ideals up to isomorphism locally at P [Loc, Proposition
    // 4.3].
    RPs:=local_orders(R,[ P ]);
    return WeakEquivalenceClassMonoidAbstract(RPs[1]);
end intrinsic;

//////////////////////////////////
// AlgEtQWECM : generating sets //
/////////////////////////////////

/// Given a weak equivalence class monoid $W$ and a sequence of classes in $W$, returns whether the sequence is a generating set of $W$.
intrinsic IsGeneratingSet(W::AlgEtQWECM,seq::SeqEnum[AlgEtQWECMElt])->BoolElt
{Given a weak equivalence class monoid W and a sequence of classes in W, returns whether the sequence is a generating set of W.}
    require forall{w:w in seq|w in W} : "The sequence must consist of elements of W.";
    sub:={@ One(W) @};
    for w in seq do
        Include(~sub,w);
    end for;
    // The closure of sub under multiplication: each class sub[i] is multiplied once by sub[1..i],
    // and the new products are appended to sub, to be multiplied in turn. At the end the products
    // of all the pairs of classes of sub are in sub, each pair computed once (W is commutative).
    i:=0;
    while i lt #sub do
        i+:=1;
        x:=sub[i];
        for j in [1..i] do
            Include(~sub,x*sub[j]);
        end for;
    end while;
    return #sub eq #W;
end intrinsic;

/// Given the weak equivalence class monoid $W$ of $R$ and a sequence of fractional $R$-ideals, returns whether the sequence represents a generating set of $W$.
intrinsic IsGeneratingSet(W::AlgEtQWECM,seq::SeqEnum[AlgEtQIdl])->BoolElt
{Given the weak equivalence class monoid W of R and a sequence of fractional R-ideals, returns whether the sequence represents a generating set of W.}
    w:=RepresentativeMap(W);
    return IsGeneratingSet(W,[I@@w:I in Seqset(seq)]);
end intrinsic;

/* TESTS

    printf "### Testing WkAbstract:";
    //AttachSpec("../spec");
    SetAssertions(1);
    SetClassGroupBounds("GRH");
    _<x>:=PolynomialRing(Integers());
    f:=x^4-1000*x^3-1000*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    x:=Random(W);
    xx:=x;
    SetRepresentative(x,RandomUnit(K)*Ideal(x));
    assert x eq xx;
    wk:=WKICM(E);
    wk1:=[w*RandomUnit(K):w in wk];
    assert #W eq 25;
    assert forall{a:a,b in Classes(W)|a*b eq (a@w*b@w)@@w};
    assert forall{a:a in Classes(W)|a^2 eq ((a@w)^2)@@w};
    assert Seqset(Classes(W)) eq {x@@w : x in wk1};
    assert One(W) eq W!OneIdeal(E);
    assert IsOne(W!(RandomUnit(K)*OneIdeal(E)));
    assert IsIdempotent(W!MaximalOrder(K));
    assert #WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq 1;
    assert Random(W) in W;
    assert Seqset(Idempotents(W)) eq {W!T:T in OverOrders(E)};
    assert #W eq &*[#Localization(W,P) : P in SingularPrimes(E)];
    // 11 is regular
    assert WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq Localization(W,PrimesAbove(11*E)[1]);
    // the order of the localization at P is E+P^kO, for the maximal order O and k the valuation of
    // [O:E] at the rational prime below P: an order with at most one singular prime, above P
    O:=MaximalOrder(K);
    for P in SingularPrimes(E) cat [ PrimesAbove(11*E)[1] ] do
        k:=Valuation(Index(O,E),MinimalInteger(P));
        EP:=Order(Localization(W,P));
        assert EP eq Order(ZBasis(E) cat ZBasis(ExtendToMaximalOrder(P)^k) : CheckIsKnownOrder:=false);
        assert [ OneIdeal(E) meet RestrictToSuborder(Q,E) : Q in SingularPrimes(EP) ] eq [ Q : Q in [ P ] | not IsInvertible(Q) ];
    end for;
    _:=Random(W)*Random(W);
    assert assigned W`MultiplicationTable;
    assert not IsGeneratingSet(W,Idempotents(W));
    assert Max([CohenMacaulayType(T):T in OverOrders(E)]) eq 2; //this implies the following line
    assert IsGeneratingSet(W,Idempotents(W) cat [W!TraceDualIdeal(T):T in OverOrders(E)]);
    _:=MultiplicationTable(W);

    _<x>:=PolynomialRing(Integers());
    f:=x^4+291*x^3-988*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    wk:=WKICM(E);
    P,p:=PicardGroup(E);
    inv:=[p(x):x in P];
    wk1:=[w*Random(inv):w in wk];
    assert #W eq 20;
    assert forall{a:a,b in Classes(W)|a*b eq (a@w*b@w)@@w};
    assert forall{a:a in Classes(W)|a^2 eq ((a@w)^2)@@w};
    assert Seqset(Classes(W)) eq {x@@w : x in wk1};
    assert One(W) eq W!OneIdeal(E);
    assert IsOne(W!(RandomUnit(K)*OneIdeal(E)));
    assert IsIdempotent(W!MaximalOrder(K));
    assert #WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq 1;
    assert Random(W) in W;
    assert Seqset(Idempotents(W)) eq {W!T:T in OverOrders(E)};
    assert #W eq &*[#Localization(W,P) : P in SingularPrimes(E)];
    // 11 is regular
    assert WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq Localization(W,PrimesAbove(11*E)[1]);
    _:=Random(W)*Random(W);
    assert assigned W`MultiplicationTable;
    assert not IsGeneratingSet(W,Idempotents(W));
    assert Max([CohenMacaulayType(T):T in OverOrders(E)]) eq 2; //this implies the following line
    assert IsGeneratingSet(W,Idempotents(W) cat [W!TraceDualIdeal(T):T in OverOrders(E)]);
    _:=MultiplicationTable(W);

    _<x>:=PolynomialRing(Integers());
    f:=x^3+31*x^2+43*x+77;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    wk:=WKICM(E);
    P,p:=PicardGroup(E);
    inv:=[p(x):x in P];
    wk1:=[w*Random(inv):w in wk];
    assert #W eq 23;
    assert forall{a:a,b in Classes(W)|a*b eq (a@w*b@w)@@w};
    assert forall{a:a in Classes(W)|a^2 eq ((a@w)^2)@@w};
    assert Seqset(Classes(W)) eq {x@@w : x in wk1};
    assert One(W) eq W!OneIdeal(E);
    assert IsOne(W!(RandomUnit(K)*OneIdeal(E)));
    assert IsIdempotent(W!MaximalOrder(K));
    assert #WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq 1;
    assert Random(W) in W;
    assert Seqset(Idempotents(W)) eq {W!T:T in OverOrders(E)};
    assert #W eq &*[#Localization(W,P) : P in SingularPrimes(E)];
    // 11 is regular
    assert WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq Localization(W,PrimesAbove(11*E)[1]);
    _:=Random(W)*Random(W);
    assert assigned W`MultiplicationTable;
    assert not IsGeneratingSet(W,Idempotents(W));
    assert Max([CohenMacaulayType(T):T in OverOrders(E)]) eq 2; //this implies the following line
    assert IsGeneratingSet(W,Idempotents(W) cat [W!TraceDualIdeal(T):T in OverOrders(E)]);
    _:=MultiplicationTable(W);

    L:=RationalsAsNumberField();
    K:=EtaleAlgebra([L,L,L]);
    a:=PrimitiveElement(K);
    E:=Order([a]);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    O:=MaximalOrder(K);
    assert #WeakEquivalenceClassMonoidAbstract(O) eq 1;
    assert forall{a:a,b in Classes(W)|a*b eq (a@w*b@w)@@w};
    assert forall{a:a in Classes(W)|a^2 eq ((a@w)^2)@@w};
    assert not IsMaximal(E);
    assert One(W) eq W!OneIdeal(E);
    assert IsOne(W!(RandomUnit(K)*OneIdeal(E)));
    assert IsIdempotent(W!MaximalOrder(K));
    assert #WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq 1;
    assert Random(W) in W;
    assert Seqset(Idempotents(W)) eq {W!T:T in OverOrders(E)};
    assert #W eq &*[#Localization(W,P) : P in SingularPrimes(E)];
    // 11 is regular
    assert WeakEquivalenceClassMonoidAbstract(MaximalOrder(K)) eq Localization(W,PrimesAbove(11*E)[1]);
    _:=Random(W)*Random(W);
    assert assigned W`MultiplicationTable;
    assert IsBass(E);
    assert IsGeneratingSet(W,Idempotents(W));
    _:=MultiplicationTable(W);

    // testing Hash: sets, indexed sets and associative arrays of classes, also when the hash values
    // collide
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    cl:=Classes(W);
    assert #W eq 17;
    assert #Seqset(cl cat cl) eq #W and #{@ c : c in cl @} eq #W;
    // the same classes, reached from other representatives
    X:={@ c : c in cl @};
    others:=[ W!(RandomUnit(A)*Ideal(c)) : c in cl ];
    assert forall{ i : i in [1..#cl] | Index(X,others[i]) eq i and Hash(others[i]) eq Hash(cl[i]) };
    AA:=AssociativeArray();
    for i in [1..#cl] do AA[cl[i]]:=i; end for;
    assert #Keys(AA) eq #W and forall{ i : i in [1..#cl] | AA[others[i]] eq i };
    // the multiplication table has a key {a,b} for each unordered pair of classes
    T:=MultiplicationTable(W);
    assert #Keys(T) eq #W*(#W+1) div 2;
    assert forall{ a : a,b in cl | IsDefined(T,{a,b}) };
    // a new representative does not change the hash value, so the table is still consistent
    c:=cl[#cl];
    h:=Hash(c);
    SetRepresentative(c,RandomUnit(A)*Ideal(c));
    assert Hash(c) eq h;
    assert forall{ a : a in cl | IsDefined(T,{a,c}) };
    printf ".";
    // forced collisions: all the classes of a new monoid get the same hash value
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    cl:=Classes(W);
    for c in cl do y:=c; y`HashValue:=0; end for; // y and c are the same object
    assert #{ Hash(c) : c in cl } eq 1;
    assert #Seqset(cl cat cl) eq #W;
    X:={@ c : c in cl @};
    assert forall{ i : i in [1..#cl] | Index(X,cl[i]) eq i and Index(X,W!Ideal(cl[i])) eq i };
    T:=MultiplicationTable(W);
    assert #Keys(T) eq #W*(#W+1) div 2;
    assert forall{ a : a,b in cl | a*b eq (w(a)*w(b))@@w };
    printf ".";

    // the preimages of the map also with assertions off: they were found inside an assert
    SetAssertions(0);
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    assert forall{ I : I in WKICM(E) | IsWeakEquivalent(w(I@@w),I) };
    printf ".";

    // powers of weak classes, against the powers of the ideals
    SetAssertions(1);
    for a in Classes(W) do
        for n in [0,1,2,3,5,6] do
            assert a^n eq (n eq 0 select One(W) else W!(w(a)^n));
        end for;
    end for;
    printf ".";

    // the classes come in the order of OverOrders
    _<x>:=PolynomialRing(Integers());
    E:=EquationOrder(EtaleAlgebra(x^4+16)); oo:=OverOrders(E);
    W,w:=WeakEquivalenceClassMonoidAbstract(E);
    pos:=[ Index(oo,MultiplicatorRing(w(c))) : c in Classes(W) ];
    assert pos eq Sort(pos);
    printf ".";

    // the lookup of a class (preimage of the representative map) in an order with overorders
    // having 1, 2 and more weak classes: the class of T (tested with IsInvertible), the last
    // candidate (returned without a test) and the others, checked at level 2 and against a scan
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    // the sizes of the arrays: {* 1^^5, 2^^3 *} and {* 1^^21, 2^^10, 4, 5^^4, 6^^2, 8 *}
    for data in [ <x^3-2,9,2>, <x^4+x^2+4,4,8> ] do
        A:=EtaleAlgebra(data[1]);
        R:=Order([data[2]*b : b in ZBasis(MaximalOrder(A))]);
        W,w:=WeakEquivalenceClassMonoidAbstract(R);
        assert Max([ #Array(W)[T] : T in OverOrders(R) ]) eq data[3];
        for c in Classes(W) do
            I:=RandomUnit(A)*w(c);
            assert I@@w eq c;
            assert #[ d : d in Classes(W) | IsWeaklyEquivalent(w(d),I) ] eq 1;
        end for;
    end for;
    printf ".";

    // WeakEquivalenceClassMonoidAbstract reads only the overorders and their WKICM_bar: in a fresh
    // algebra (PopulateWKICM_bar, which does not build WKICM with one singular prime), after WKICM,
    // and after LoadWKICM; with 1 and 2 singular primes.
    for f in [ x^3+31*x^2+43*x+77, x^4-1000*x^3-1000*x^2-1000*x-1000 ] do
        E1:=EquationOrder(EtaleAlgebra(f));
        W1,w1:=WeakEquivalenceClassMonoidAbstract(E1);
        assert assigned E1`WKICM_barPopulated;
        assert #SingularPrimes(E1) gt 1 or not assigned E1`WKICM;
        E2:=EquationOrder(EtaleAlgebra(f));
        wk2:=WKICM(E2);
        W2,w2:=WeakEquivalenceClassMonoidAbstract(E2);
        E3:=LoadWKICM(PrintWKICM(E2));
        W3,w3:=WeakEquivalenceClassMonoidAbstract(E3);
        assert #W1 eq #wk2 and #W2 eq #wk2 and #W3 eq #wk2 and #WKICM(E1) eq #wk2;
        for t in [ <W1,w1,E1>, <W2,w2,E2>, <W3,w3,E3> ] do
            W,w,E:=Explode(t);
            assert forall{ c : c in Classes(W) | Order(w(c)) eq E and w(c)@@w eq c };
            assert #{ MultiplicatorRing(w(c)) : c in Classes(W) } eq #OverOrders(E);
        end for;
    end for;
    printf ".";
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    W:=WeakEquivalenceClassMonoidAbstract(EquationOrder(A)); P:=PrimesAbove(2*OneIdeal(EquationOrder(B)))[1];
    failed:=false; try _:=Localization(W,P); catch e failed:="P must be a maximal ideal of the underlying order of W." in words(e); end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

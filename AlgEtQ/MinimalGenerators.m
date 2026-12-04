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

//------------
// TwoGeneratingSet
//------------
import "ShortEltSmallRep.m" : next_short_non_zero_divisor;
import "Lattices.m" : int_matrix, MatrixAtoQ;

///## Two-generating set

/// A procedure that given an invertible fractional ideal $I$, stores in the attribute `Generators` of $I$ one or two elements of $I$ generating $I$. If $I$ has at most two generators, they are kept as they are (they might be zero-divisors), unless the vararg `Short` is set to true. Otherwise, the first one is `ShortElement(I)`, a non-zero-divisor, and the second one is chosen by a deterministic process, short modulo the first one: the output does not depend on the random state. With `Short`, the generators are computed in this way also when $I$ has at most two generators, which can be big also when $I$ is small (for example $x a$ and $x b$ for $I = x(a,b)$).
intrinsic TwoGeneratingSet(I::AlgEtQIdl : Short:=false)
{A procedure that given an invertible fractional ideal I, stores in the attribute Generators of I one or two elements of I generating I. If I has at most two generators, they are kept as they are (they might be zero-divisors), unless the vararg Short is set to true. Otherwise, the first one is ShortElement(I), a non-zero-divisor, and the second one is chosen by a deterministic process, short modulo the first one: the output does not depend on the random state. With Short, the generators are computed in this way also when I has at most two generators, which can be big also when I is small (for example x*a and x*b for I = x*(a,b)).}
    require IsInvertible(I) : "The ideal I must be invertible.";
    if #Generators(I) gt 2 or Short then
        a:=ShortElement(I);
        S:=Order(I);
        zbaS:=[a*z : z in ZBasis(S)];
        Q,q:=Quotient(I,zbaS);
        if IsTrivial(Q) then
            I`Generators:=[a]; //the ideal is principal
        else
            d,M:=int_matrix(MatrixAtoQ(zbaS));
            aS:=Ideal(S,M,d : ZSpan); // a*S, with the Z-basis a*ZBasis(S)
            // a and b generate I if and only if the images of b*ZBasis(S) generate Q
            generates:=func< b | Q eq sub<Q|[q(b*z):z in ZBasis(S)]> >;
            // We try elements of I in a fixed order: the LLL-reduced ZBasis of I (computed by
            // ShortElement) and small combinations of it, see short_non_zero_divisors. We take b
            // short modulo aS: the generators are used to multiply ideals, which is faster with
            // small generators. The candidates are generated one at a time: usually the first one
            // works, and the others are not computed.
            found:=false;
            zb:=ZBasis(I);
            more,c,state:=next_short_non_zero_divisor(zb,30,<0,1,0>);
            while more do
                b:=ShortElementModulo(c,aS);
                if generates(b) then
                    found:=true;
                    break;
                end if;
                more,c,state:=next_short_non_zero_divisor(zb,30,state);
            end while;
            if not found then
                // This can happen when Q has many local components with small residue fields. Then
                // b is built with CoprimeRepresentative: since I is invertible, b*S+a*S=I if and
                // only if b*I^-1+a*I^-1=S, that is, if and only if b*I^-1 is coprime to the
                // integral ideal a*I^-1. CoprimeRepresentative(I^-1,a*I^-1) returns such b, in
                // (I^-1)^-1=I.
                vprintf AlgEtQIdl,2: "TwoGeneratingSet: no candidate works, we use CoprimeRepresentative\n";
                Iinv:=Inverse(I);
                b:=ShortElementModulo(CoprimeRepresentative(Iinv,a*Iinv),aS);
                assert2 generates(b);
            end if;
            // b+t*a has the same class modulo aS; it is a zero-divisor for at most one t per
            // component
            t:=0;
            while IsZeroDivisor(b+t*a) do
                t+:=1;
            end while;
            b:=b+t*a;
            I`Generators:=[a,b];
        end if;
    end if;
end intrinsic;

/* TESTS

    printf "### Testing MinimalGenerators:";
    //AttachSpec("../spec");
    SetAssertions(2);
    SetClassGroupBounds("GRH");
    _<x>:=PolynomialRing(Integers());
    f:=x^4-1000*x^3-1000*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    SetAssertions(1); // with SetAssertions(2), PicardGroup takes ~100 secs for this order: here we
                      // test MinimalGenerators
    P,p:=PicardGroup(E : GRH:=true);
    SetAssertions(2);

    for g in Generators(P) do
        I:=p(g);
        TwoGeneratingSet(I);
        assert #Generators(I) le 2;
        printf ".";
    end for;

    // The second generator is short modulo a*E, where a is the first one.
    for g in Generators(P) do
        I:=Ideal(E,ZBasis(p(g))); // with 4 generators, so that TwoGeneratingSet computes new ones
        TwoGeneratingSet(I);
        if #Generators(I) eq 2 then
            a,b:=Explode(Generators(I));
            zbaE:=[ a*z : z in ZBasis(E) ];
            aE:=Ideal(E,zbaE);
            ReplaceZBasis(aE,zbaE : Force:=true);
            assert ShortElementModulo(b,aE) eq b;
            assert I eq Ideal(E,[a,b]);
        end if;
        printf ".";
    end for;


    // TwoGeneratingSet is deterministic: the same generators with another seed, also when no
    // candidate works and CoprimeRepresentative is used (in a product of four imaginary quadratic
    // fields where 2 splits, Q = I/aS has eight local components with residue field F_2 for I =
    // 2O*P).
    A2:=EtaleAlgebra([ NumberField(x^2-x+k) : k in [2,4,6,8] ]);
    O2:=MaximalOrder(A2);
    pp2:=PrimesAbove(2*O2);
    ids:=[ Ideal(E,ZBasis(p(g))) : g in Generators(P) ] cat [ Ideal(O2,ZBasis(2*Q)) : Q in pp2[1..3] ];
    for I in ids do
        S:=Order(I);
        I1:=Ideal(S,ZBasis(I));
        SetSeed(1);
        TwoGeneratingSet(I1);
        I2:=Ideal(S,ZBasis(I));
        SetSeed(2);
        TwoGeneratingSet(I2);
        assert Generators(I1) eq Generators(I2);
        assert I eq Ideal(S,Generators(I1)) and forall{ g : g in Generators(I1) | not IsZeroDivisor(g) };
        printf ".";
    end for;
    SetSeed(1);

    // Short: a small ideal J = (a,b) given with a big generator, as (a, b+c*a) with c big, gets
    // short generators of the same ideal; without Short the two generators are kept
    c:=(1+PrimitiveElement(K))^40; // in E, which is an equation order
    size:=func< ys | Max([ Max([ Abs(t) : t in AbsoluteCoordinates(y) ]) : y in ys ]) >;
    for g in Generators(P) do
        J:=p(g);
        TwoGeneratingSet(J);
        if #Generators(J) ne 2 then
            continue;
        end if;
        a,b:=Explode(Generators(J));
        I:=Ideal(E,[ a, b+c*a ]);
        assert I eq J;
        old:=Generators(I);
        TwoGeneratingSet(I);
        assert Generators(I) eq old;
        TwoGeneratingSet(I : Short:=true);
        assert J eq Ideal(E,Generators(I)) and forall{ y : y in Generators(I) | not IsZeroDivisor(y) };
        assert size(Generators(I)) lt size(old);
        printf ".";
    end for;

    // test if TwoGeneratingSet makes the power faster
    // Conclusion: yes. By quite a bit!
    f:=x^4-100*x^3-100*x^2-100*x-100;
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    P,p:=PicardGroup(E : GRH:=true);
    repeat
        Ii:=Random(P);
    until Ii ne Zero(P);
    I:=p(Ii);

    delete I`IsInvertible;
    exp:=[ Random(2,30) : i in [1..100]];
    l1:=[ I^i : i in exp ];
    printf ".";

    assert IsInvertible(I);
    TwoGeneratingSet(I);
    assert #Generators(I) eq 2;
    l2:=[ I^i : i in exp ];
    assert l1 eq l2;
    printf ".";

    I:=SmallRepresentative(I);
    delete I`IsInvertible;
    l1:=[ I^i : i in exp ];

    assert IsInvertible(I);
    TwoGeneratingSet(I);
    l2:=[ I^i : i in exp ];
    assert l1 eq l2;
    SetAssertions(1);
    printf " all good!";
*/
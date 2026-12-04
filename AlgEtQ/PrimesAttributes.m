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

declare attributes AlgEtQIdl : InertiaDegree,
                               RamificationIndex;

declare verbose Uniformizers, 3;

import "Lattices.m" : all_in;
import "Idl.m" : is_ideal_of;

// we continue the doc of FactPrimes.m

///## Valuations, inertia degree, ramification index and uniformizers

valuation_at_invertible_prime:=function(J,P)
// Given an integral ideal J and an invertible prime P of the same order S, returns the valuation of
// J at P. The localization S_P is a discrete valuation ring, so J_P = P^v S_P. For k >= v, J+P^k is
// P^v at P and S at every other prime Q (P^k is not contained in Q), so [S : J+P^k] = p^(f*v),
// where [S:P] = p^f. An upper bound for v: [S:J] >= [S_P:J_P] = p^(f*v).
    if not J subset P then
        return 0;
    end if;
    S:=Order(P);
    p:=MinimalInteger(P); // P meet Z = pZ
    f:=InertiaDegree(P);
    k:=Valuation(Integers()!Index(S,J),p) div f;
    v:=Valuation(Integers()!Index(S,J+P^k),p) div f;
    assert2 (J+P^(k+1)) eq (J+P^k); // v < k+1: the bound holds
    return v;
end function;

/// Given an element $x$ and an invertible prime $P$ of an order $S$ (for example, any prime of the maximal order), returns the valuation of $x$ at $P$. The localization of $S$ at $P$ is a discrete valuation ring whose field of fractions is one of the number fields of the algebra, and the valuation of $x$ is the one of its component in that number field: it is Infinity if this component is $0$, for example if $x$ is $0$. The maximal order is not computed.
intrinsic Valuation(x::AlgEtQElt,P::AlgEtQIdl) -> RngIntElt
{Given an element x and an invertible prime P of an order S (for example, any prime of the maximal order), returns the valuation of x at P. The localization of S at P is a discrete valuation ring whose field of fractions is one of the number fields of the algebra, and the valuation of x is the one of its component in that number field: it is Infinity if this component is 0, for example if x is 0. The maximal order is not computed.}
    S:=Order(P);
    require IsPrime(P): "P must be a prime.";
    if (assigned S`IsMaximal and S`IsMaximal) or (assigned Algebra(S)`MaximalOrder and IsMaximal(S)) then
        _,comp:=IsProductOfIdeals(P);
        ind:=[ i : i in [1..#comp] | not One(NumberField(Order(comp[i]))) in comp[i] ];
        assert #ind eq 1;
        ind:=ind[1];
        return Valuation(Components(x)[ind],comp[ind]); // Infinity if the component is 0
    end if;
    require IsInvertible(P): "P must be an invertible prime.";
    if IsZeroDivisor(x) then
        // Let K be the number field of A which is the field of fractions of the discrete valuation
        // ring S_P (the localization at P kills the other components of A), and x_K the component
        // of x in K. Ann_S(x) = { s in S : s*x = 0 } is not contained in P if and only if x is 0 in
        // S_P, that is, x_K = 0: then the valuation is Infinity. Otherwise every z in Ann_S(x) has
        // z_K = 0, so x+z has the same valuation as x. Ann_S(x) is a lattice of full rank in the
        // product of the number fields in which x is 0, so some z in it is non-zero in each of
        // them, and then x+z is not a zero-divisor. We take z = sum of t^(i-1)*ann[i] for
        // t = 1, 2, ...: for each of these number fields, the component of z is a polynomial in t
        // of degree less than #ann which is not identically 0, so at most #ann-1 values of t fail.
        zb:=ZBasis(S);
        M:=RepresentationMatrix(x,S); // row k: the coordinates of x*zb[k] in zb
        ker:=KernelMatrix(Matrix(Integers(),Denominator(M)*M)); // rows c with sum c[k]*zb[k]*x = 0
        ann:=[ DotProduct(Eltseq(c),zb) : c in Rows(ker) ]; // a Z-basis of Ann_S(x)
        if not all_in(ann,P) then
            return Infinity();
        end if;
        t:=1;
        y:=x+&+ann;
        while IsZeroDivisor(y) do
            t+:=1;
            assert t le (#ann-1)*#Components(Algebra(S))+1;
            y:=x+&+[ t^(i-1)*ann[i] : i in [1..#ann] ];
        end while;
        x:=y;
    end if;
    return Valuation(x*OneIdeal(S),P);
end intrinsic;

/// Given a fractional ideal $I$ and an invertible prime $P$ of the same order $S$ (for example, any prime of the maximal order), returns the valuation of $I$ at $P$, which is well defined since the localization of $S$ at $P$ is a discrete valuation ring. The maximal order is not computed.
intrinsic Valuation(I::AlgEtQIdl,P::AlgEtQIdl) -> RngIntElt
{Given a fractional ideal I and an invertible prime P of the same order S (for example, any prime of the maximal order), returns the valuation of I at P, which is well defined since the localization of S at P is a discrete valuation ring. The maximal order is not computed.}
    S:=Order(P);
    require is_ideal_of(I,S) and IsPrime(P): "P must be a prime of the order of I.";
    if (assigned S`IsMaximal and S`IsMaximal) or (assigned Algebra(S)`MaximalOrder and IsMaximal(S)) then
        _,compI:=IsProductOfIdeals(I);
        _,compP:=IsProductOfIdeals(P);
        ind:=[ i : i in [1..#compP] | not One(NumberField(Order(compP[i]))) in compP[i] ];
        assert #ind eq 1;
        ind:=ind[1];
        return Valuation(compI[ind],compP[ind]);
    end if;
    require IsInvertible(P): "P must be an invertible prime.";
    // d*I is integral: v_P(I) = v_P(d*I) - v_P(d), with v_P(d) = v_p(d)*v_P(p) and v_P(p) the
    // ramification index of P (stored in P)
    J,d:=MakeIntegral(I);
    v:=valuation_at_invertible_prime(J,P);
    p:=MinimalInteger(P);
    if d mod p eq 0 then
        v -:= Valuation(d,p)*RamificationIndex(P);
    end if;
    return v;
end intrinsic;

/// Given a prime $P$ of an order $S$ above the rational prime $p$, returns the inertia degree of $P$, that is, the degree of the finite field extension $\mathbb{F}_p \to S/P$. If $P$ is invertible, then it is the inertia degree of the unique prime of the maximal order above $P$. The maximal order is not computed.
intrinsic InertiaDegree(P::AlgEtQIdl) -> RngIntElt
{Given a prime P of an order S above the rational prime p, returns the inertia degree of P, that is, the degree of the finite field extension GF(p)->S/P. If P is invertible, then it is the inertia degree of the unique prime of the maximal order above P. The maximal order is not computed.}
    if not assigned P`InertiaDegree then
        S:=Order(P);
        require IsPrime(P): "P must be a prime.";
        q:=Integers()!Index(S,P);
        p:=MinimalInteger(P); // P meet Z = pZ
        f:=Ilog(p,q);
        assert p^f eq q;
        P`InertiaDegree:= f;
    end if;
    return P`InertiaDegree;
end intrinsic;

/// Given an invertible prime $P$ of an order $S$ (for example, any prime of the maximal order) above the rational prime $p$, returns the ramification index of $P$, that is, the valuation of $p$ at $P$. The localization of $S$ at $P$ is the localization of the maximal order at the unique prime above $P$, so this is also the ramification index of that prime. The maximal order is not computed.
intrinsic RamificationIndex(P::AlgEtQIdl) -> RngIntElt
{Given an invertible prime P of an order S (for example, any prime of the maximal order) above the rational prime p, returns the ramification index of P, that is, the valuation of p at P. The localization of S at P is the localization of the maximal order at the unique prime above P, so this is also the ramification index of that prime. The maximal order is not computed.}
    if not assigned P`RamificationIndex then
        require IsPrime(P) and IsInvertible(P): "P must be an invertible prime.";
        p:=MinimalInteger(P); // P meet Z = pZ
        P`RamificationIndex:=Valuation(Algebra(P)!p,P);
    end if;
    return P`RamificationIndex;
end intrinsic;

/// Given a sequence of primes $P$ of the maximal order, it returns a sequence of elements $t_P$ such that $t_P$ is a uniformizer at $P$ and a unit at every other prime in the sequence. The output does not depend on the random state.
intrinsic Uniformizers(PPs::SeqEnum[AlgEtQIdl]) -> SeqEnum
{Given a sequence of primes P of the maximal order, it returns a sequence of elements t_P such that t_P is a uniformizer at P and a unit at every other prime in the sequence. The output does not depend on the random state.}
    require #PPs gt 0 : "The sequence must not be empty.";
    OO:=Order(PPs[1]);
    require IsMaximal(OO) and forall{P : P in PPs | is_ideal_of(P,OO) and IsPrime(P)} : "The input must be a sequence of primes of the maximal order.";
    require #Seqset(PPs) eq #PPs : "The primes must be distinct.";
    vprintf Uniformizers,2 : "Uniformizers: %o primes\n",#PPs;
    one:=One(Algebra(PPs[1]));
    nice_unifs:=[];
    PPs2:=[ P^2 : P in PPs];
    // Only the classes of t_P modulo the P_i^2 matter, so t_P is replaced at the end by a short
    // element of its class modulo L, the product of the P_i^2 (their intersection, since they are
    // coprime): the LLL reduction of the HNF of L, so that the output depends only on the primes.
    L:=&meet PPs2;
    mL:=MinimalInteger(L);
    for iP->P in PPs do
        vprintf Uniformizers,2 : "Uniformizers: %o-th prime...",iP;
        P2:=PPs2[iP];
        // An element of P not in P^2 has valuation 1 at P. We take the first one in the LLL-reduced
        // Z-basis of P obtained from its HNF, which depends only on P: some element of a Z-basis of
        // P is not in P^2, since P ne P^2.
        tP:=[ z : z in ZBasisLLLFromHNF(P) | not z in P2 ][1];
        vprintf Uniformizers,2 : "got an element of valuation 1...";
        assert2 tP in P and not tP in P2;
        elts:=[ i eq iP select tP else one : i in [1..#PPs] ];
        tP:=CRT(PPs2,elts);
        tP:=ShortElementModulo(tP,L : Canonical:=true);
        // Adding a multiple of the smallest positive integer mL in L does not change the classes
        // modulo the P_i^2, and tP+k*mL is a zero-divisor for at most one k per component.
        k:=0;
        while IsZeroDivisor(tP+k*mL) do
            k+:=1;
        end while;
        tP:=tP+k*mL;
        vprintf Uniformizers,2 : "got a short non-zerodivisor...";
        vprintf Uniformizers,2 : "asserts";
        assert2 tP in P and not tP in P2;
        vprintf Uniformizers,2 : ".";
        assert2 tP in MaximalOrder(Algebra(tP));
        vprintf Uniformizers,2 : ".";
        assert2 forall{ Q : Q in [ Q : Q in PPs | Q ne P ] | not tP in Q };
        vprintf Uniformizers,2 : ".";
        // for some reason this is very time consuming
        assert3 Seqset(PrimesAbove(tP*MaximalOrder(Algebra(tP)))) meet Seqset(PPs) eq {P};
        vprintf Uniformizers,2 : ".";
        assert not IsZeroDivisor(tP);
        vprintf Uniformizers,2 : "all passed\n";
        Append(~nice_unifs,tP);
    end for;
    return nice_unifs;
end intrinsic;

/* TESTS

    printf "### Testing PrimesAttributes:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    // For the primes P of the maximal order above p: sum of e_P*f_P is the dimension, [O:P] =
    // p^f_P, the valuation of p at P is e_P, valuations are additive, and the uniformizers have
    // valuation 1 at their prime and 0 at the others.
    for f in [ x^4-1000*x^3-1000*x^2-1000*x-1000, (x^2+5)*(x^3-2000), (x-1)*(x^2+7) ] do
        A:=EtaleAlgebra(f);
        O:=MaximalOrder(A);
        F:=PrimitiveElement(A);
        elts:=[ F+1, F^2-3, 2*F+5 ];
        elts:=[ y : y in elts | not IsZeroDivisor(y) ];
        for p in [2,3,5,7] do
            pp:=PrimesAbove(p*O);
            assert &+[ RamificationIndex(P)*InertiaDegree(P) : P in pp ] eq AbsoluteDimension(A);
            for P in pp do
                assert Index(O,P) eq p^InertiaDegree(P);
                assert Valuation(A!p,P) eq RamificationIndex(P);
                assert Valuation(p*O,P) eq RamificationIndex(P);
                assert forall{ 0 : y,z in elts | Valuation(y*z,P) eq Valuation(y,P)+Valuation(z,P) };
                assert forall{ y : y in elts | Valuation(y*OneIdeal(O),P) eq Valuation(y,P) };
            end for;
            ts:=Uniformizers(pp);
            // short: the reduction modulo L, the product of the P^2, plus k times the smallest
            // integer of L, with k at most the number of components
            L:=&meet[ P^2 : P in pp ];
            assert forall{ t : t in ts | exists{ k : k in [0..#Components(A)] |
                                            t-ShortElementModulo(t,L : Canonical:=true) eq k*MinimalInteger(L) } };
            assert forall{ 0 : i,j in [1..#pp] | Valuation(ts[i],pp[j]) eq (i eq j select 1 else 0) };
            // not random: the same uniformizers with another seed, for equal primes created again
            SetSeed(2);
            assert Uniformizers([ Ideal(O,ZBasis(P)) : P in pp ]) eq ts;
            SetSeed(1);
        end for;
        printf ".";
    end for;
    // the primes must be distinct
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A);
    P:=PrimesAbove(2*OneIdeal(O))[1];
    failed:=false; try _:=Uniformizers([P,P]); catch e failed:=true; end try; assert failed;
    printf ".";
    // the primes must be of the same maximal order
    _<x>:=PolynomialRing(Integers());
    O1:=MaximalOrder(EtaleAlgebra(x^2+1)); O2:=MaximalOrder(EtaleAlgebra(x^2+1));
    // (with the message of the intrinsic, not with the error of eq of orders of different algebras)
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    msg:="The input must be a sequence of primes of the maximal order.";
    failed:=false; try _:=Uniformizers([PrimesAbove(2*OneIdeal(O1))[1],PrimesAbove(5*OneIdeal(O2))[1]]); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=Uniformizers([Universe([PrimesAbove(2*OneIdeal(O1))[1]])|]); catch e failed:=true; end try; assert failed;
    // the ideal must be of the order of P: an ideal of another algebra is refused with the message
    // of the intrinsic
    failed:=false; try _:=Valuation(OneIdeal(O2),PrimesAbove(2*OneIdeal(O1))[1]); catch e failed:="P must be a prime of the order of I." in words(e); end try; assert failed;
    printf ".";
    // Valuation at an invertible prime P of a non-maximal order, without the maximal order: the
    // same as the valuation at the prime P*O of the maximal order, for fractional ideals (also not
    // coprime with the conductor) and elements, also zero-divisors and 0 (Infinity when the
    // component of the element in the number field of P is 0); a singular prime is refused
    _<x>:=PolynomialRing(Integers());
    for f in [ (x^2+5)*(x^2+7), x^6+3*x^5+99*x^2+2997, (x-1)*(x^2+5)*(x^2+7) ] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A); a:=PrimitiveElement(A);
        pp:=&cat[ PrimesAbove(q*OneIdeal(E)) : q in [2,3,5,7] ];
        reg:=[ P : P in pp | IsInvertible(P) ];
        sing:=[ P : P in pp | not IsInvertible(P) ];
        ids:=[ (1/6)*reg[1]^2*reg[#reg], reg[2]^3*(2*a+1)*OneIdeal(E), (1/35)*OneIdeal(E) ] cat [ P*Q : P in sing, Q in reg[1..2] ];
        es:=OrthogonalIdempotents(A);
        zds:=#es eq 1 select [] else [ es[1], (2*a+1)*es[#es], (a^2-3)/10*es[1], 6*es[#es], 7*(1-es[1]) ];
        elts:=[ a, 2*a+1, (a^2-3)/10, A!12 ] cat zds cat [ A!0 ];
        vals:=[ [ Valuation(I,P) : P in reg ] : I in ids ];
        evals:=[ [ Valuation(y,P) : P in reg ] : y in elts ];
        efs:=[ <RamificationIndex(P),InertiaDegree(P)> : P in reg ];
        fsing:=[ InertiaDegree(P) : P in sing ]; // also for the non-invertible primes
        assert not assigned A`MaximalOrder;
        O:=MaximalOrder(A);
        regO:=[ ExtendToMaximalOrder(P) : P in reg ]; // the primes of O above the regular primes
        assert forall{ P : P in regO | IsPrime(P) };
        assert vals eq [ [ Valuation(ExtendToMaximalOrder(I),P) : P in regO ] : I in ids ];
        assert evals eq [ [ Valuation(y,P) : P in regO ] : y in elts ];
        // e and f of an invertible prime are those of the prime of O above it
        assert efs eq [ <RamificationIndex(P),InertiaDegree(P)> : P in regO ];
        assert forall{ i : i in [1..#sing] | MinimalInteger(sing[i])^fsing[i] eq Index(E,sing[i]) };
        if #sing gt 0 then
            try _:=Valuation(ids[1],sing[1]); ok:=false; catch e ok:=true; end try;
            assert ok;
            try _:=RamificationIndex(sing[1]); ok:=false; catch e ok:=true; end try;
            assert ok;
        end if;
    end for;
    printf ".";
    // Z[x]/(x^3+x) = Z x Z[i] (the resultant of x and x^2+1 is 1) is maximal, but this is not known
    // when the valuations are computed: at each prime above 2 and 5, one of the two idempotents has
    // valuation 0 and the other Infinity, and p times the first has the valuation of p
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^3+x); E:=EquationOrder(A); es:=OrthogonalIdempotents(A);
    for p in [2,5] do
        for P in PrimesAbove(p*OneIdeal(E)) do
            vs:=[ Valuation(e,P) : e in es ];
            assert Sort(vs) eq [ 0, Infinity() ];
            e:=es[Index(vs,0)];
            assert Valuation(p*e,P) eq Valuation(A!p,P) and Valuation(A!p,P) ge 1;
            assert Valuation(A!0,P) eq Infinity();
        end for;
    end for;
    assert not assigned E`IsMaximal and not assigned A`MaximalOrder;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/

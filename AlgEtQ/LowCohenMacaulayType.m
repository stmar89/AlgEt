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
// [CM] S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658
//      (2024).
// [HS] T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020).
// [KP] J. Klüners, S. Pauli, "Computing residue class rings and Picard groups of orders", J.
//      Algebra 292 (2005).



freeze;

declare attributes AlgEtQOrd:NonGorensteinPrimes, CohenMacaulayType;

import "Idl.m" : all_but_one, is_ideal_of;

///# Gorenstein, Bass and Cohen-Macaulay
/// Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$.
/// The `(Cohen-Macaulay) type` of $R$ `at a prime` $\mathfrak{p}$ is defined as the minimal number of generators at $\mathfrak{p}$ of the trace dual ideal $R^t$, that is, the dimension $\dim_{R/\mathfrak{p}}(R^t/\mathfrak{p}R^t)$.
/// The `(Cohen-Macaulay) type` of $R$ is the maximum of all the local types.
///
/// If the type of $R$ at $\mathfrak{p}$ is one, we say that $R$ is `Gorenstein at the prime` $\mathfrak{p}$.
/// It follows that if $\mathfrak{p}$ is invertible then $R$ is Gorenstein at $\mathfrak{p}$.
/// Moreover, $R$ is Gorenstein at $\mathfrak{p}$ if and only if every ideal with multiplicator ring $R$ is locally principal at $\mathfrak{p}$.
/// The order $R$ is said to be `Gorenstein` if it is so at all its (singular) primes.
/// This is equivalent to every fractional $R$-ideal $I$ with $(I:I)=R$ being invertible.
///
/// The order $R$ is `Bass at the prime` $\mathfrak{p}$ if every overorder $S$ of $R$ is Gorenstein at the finitely many primes above $\mathfrak{p}$. The order $R$ is `Bass` if it is so at all (singular) primes.
/// One can show that $R$ is Bass at $\mathfrak{p}$ if and only if $\dim_{R/\mathfrak{p}}(\mathcal{O}_A/\mathfrak{p}\mathcal{O}_A)\leq 2$, where $\mathcal{O}_A$ is the maximal order of $A$.
///
/// For the type and the Gorenstein orders, see Definition 3.2 and Propositions 3.1, 3.3 and 3.4 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024). For the Bass orders, see Corollary 4.4 and Proposition 4.6 of the same paper, and Definition 5.23 of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020), where the orders which are Bass at $\mathfrak{p}$ are defined by the dimension of $\mathcal{O}_A/\mathfrak{p}\mathcal{O}_A$.

//------------
// CohenMacaulayType
//------------

/// Given an order $S$ and a prime $P$, returns the Cohen-Macaulay type of $S$ at $P$. This integer equals the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$. See Definition 3.2 and Proposition 3.1 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
intrinsic CohenMacaulayTypeAtPrime(S::AlgEtQOrd,P::AlgEtQIdl)->RngIntElt
{Given an order S and a prime P, returns the Cohen-Macaulay type of S at P. This integer equals the dimension of S^t/P*S^t over S/P, where S^t is the trace dual of S. See Definition 3.2 and Proposition 3.1 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).}
    // free for the primes computed by the package
    require is_ideal_of(P,S) and IsPrime(P) : "P must be a prime of S.";
    // An invertible prime P is regular: S_P is a discrete valuation ring, so the S_P-ideal S^t_P is
    // principal and S^t/P*S^t has dimension 1 over S/P [CM, Proposition 3.3]. The attribute is free
    // for most primes computed by the package (see primes_above_p_fp and SingularPrimes in
    // FactPrimes.m), while IsGorenstein(S) below needs the trace dual of S and a test of its
    // invertibility, and the computation at the end the product P*S^t.
    if assigned P`IsInvertible and P`IsInvertible then
        return 1;
    end if;
    if IsGorenstein(S) then
        return 1;
    end if;
    if assigned S`NonGorensteinPrimes then
        pp,dPs:=NonGorensteinPrimes(S);
        i:=Index(pp,P);
        if i eq 0 then // S is Gorenstein at P
            return 1;
        else
            return dPs[i];
        end if;
    end if;
    // No early exit occurred. We compute it: the type of S at P is the dimension of S^t/P*S^t over
    // S/P [CM, Definition 3.2 and Proposition 3.1].
    St:=TraceDualIdeal(S);
    k:=Integers() ! Index(S,P);
    v:=Integers() ! Index(St,P*St);
    dP:=Ilog(k,v);
    return dP;
end intrinsic;

/// Given an order $S$, returns its Cohen-Macaulay type. This integer equals the maximum dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$ and $P$ runs over all (non-Gorenstein) primes of $S$. See Definition 3.2 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
intrinsic CohenMacaulayType(S::AlgEtQOrd)->RngIntElt
{Given an order S, returns its Cohen-Macaulay type. This integer equals the maximum dimension of S^t/P*S^t over S/P, where S^t is the trace dual of S and P runs over all (non-Gorenstein) primes of S. See Definition 3.2 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).}
    if not assigned S`CohenMacaulayType then
        pp,dps:=NonGorensteinPrimes(S);
        if #pp eq 0 then
            S`CohenMacaulayType:=1; //S is Gorenstein
        else
            S`CohenMacaulayType:=Max(dps);
        end if;
    end if;
    return S`CohenMacaulayType;
end intrinsic;

//------------
// Gorenstein
//------------

/// Given an order $S$ and a prime $P$, returns whether $S$ is Gorenstein at $P$, that is, if every fractional ideal $I$ with $(I:I)=S$ is locally principal at $P$. This happens if and only if the Cohen-Macaulay type of $S$ at $P$ is 1, which is the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the trace dual of $S$: see Proposition 3.1 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
intrinsic IsGorensteinAtPrime(S::AlgEtQOrd,P::AlgEtQIdl) -> BoolElt
{Given an order S and a prime P, returns whether S is Gorenstein at P, that is, if every fractional ideal I with (I:I)=S is locally principal at P. This happens if and only if the Cohen-Macaulay type of S at P is 1, which is the dimension of S^t/P*S^t over S/P, where S^t is the trace dual of S: see Proposition 3.1 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).}
// Let St be the trace dual ideal of S. We check if St/PSt is one dimensional over S/P, that is, if
// the type of S at P is 1 [CM, Proposition 3.1].
    // free for the primes computed by the package
    require is_ideal_of(P,S) and IsPrime(P) : "P must be a prime of S.";
    if assigned S`IsGorenstein and S`IsGorenstein then
        return true;
    end if;
    // An invertible prime P is regular: S_P is a discrete valuation ring, so S is Gorenstein at P
    // (see CohenMacaulayTypeAtPrime). The attribute is free for most primes computed by the
    // package, while the test below needs the trace dual of S, and P*S^t.
    if assigned P`IsInvertible and P`IsInvertible then
        return true;
    end if;
    // When the non-Gorenstein primes of S are known, S is Gorenstein at P if and only if P is not
    // one of them (as in CohenMacaulayTypeAtPrime): no trace dual and no P*S^t.
    if assigned S`NonGorensteinPrimes then
        return not P in NonGorensteinPrimes(S);
    end if;
    // Only the stored attribute is read: IsMaximal(S) would have to test the primes above the p
    // with p^2 dividing the discriminant, which costs more than the test below.
    if assigned S`IsMaximal and S`IsMaximal then
        return true;
    else
        k:=Integers() ! Index(S,P);
        St:=TraceDualIdeal(S);
        N:=Integers() ! Index(St,P*St);
        //N = k^(dim_P)
        assert N mod k eq 0;
        dim_P:=Ilog(k,N);
        return dim_P eq 1;
    end if;
end intrinsic;

/// Checks if the order $O$ is Gorenstein, that is if the TraceDualIdeal of $O$ is invertible, or equivalently, if all fractional ideals $I$ with $(I:I)=O$ are invertible. See Proposition 3.4 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
intrinsic IsGorenstein(O::AlgEtQOrd)->BoolElt
{Checks if the order O is Gorenstein, that is if the TraceDualIdeal of O is invertible, or equivalently, if all fractional ideals I with (I:I)=O are invertible. See Proposition 3.4 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).}
    if not assigned O`IsGorenstein then
        if assigned O`IsMaximal and O`IsMaximal then
            O`IsGorenstein:=true;
        else
            // O is Gorenstein if and only if its trace dual is invertible [CM, Proposition 3.4]
            T:=TraceDualIdeal(O);
            O`IsGorenstein:=IsInvertible(T);
        end if;
    end if;
    return O`IsGorenstein;
end intrinsic;

//------------
// Bass
//------------

/// Check if the order $S$ is Bass at the prime ideal $P$, that is, if every overorder of $S$ is Gorenstein at the primes lying over $P$. The test is whether $\mathcal{O}/P\mathcal{O}$ has dimension at most 2 over $S/P$, where $\mathcal{O}$ is the maximal order: see Definition 5.23 of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020).
intrinsic IsBassAtPrime(S::AlgEtQOrd,P::AlgEtQIdl) -> BoolElt
{Check if the order S is Bass at the prime ideal P, that is, if every overorder of S is Gorenstein at the primes lying over P. The test is whether O/PO has dimension at most 2 over S/P, where O is the maximal order: see Definition 5.23 of T. Hofmann, C. Sircana, "On the computation of overorders", Int. J. Number Theory 16 (2020).}
// We check if O/PO is at most 2-dimensional over S/P, where O is the maximal order [HS, Definition
// 5.23].
    // free for the primes computed by the package
    require is_ideal_of(P,S) and IsPrime(P) : "P must be a prime of S.";
    if assigned S`IsBass and S`IsBass then
        return true;
    end if;
    // An invertible prime P is regular: S_P is a discrete valuation ring, hence integrally closed,
    // so S_P = O_P for the maximal order O. Then T_P = O_P for every overorder T of S, and T is
    // maximal, hence Gorenstein, at the primes above P; equivalently O/P*O = S/P has dimension 1
    // [CM, Lemma 2.14 (i)].
    // The attribute is free for most primes computed by the package, and this exit avoids the
    // maximal order.
    if assigned P`IsInvertible and P`IsInvertible then
        return true;
    end if;
    // The maximal order is needed below: computed first, so that IsMaximal(S) is only a comparison
    // (see IsMaximal).
    O:=MaximalOrder(Algebra(S));
    if IsMaximal(S) then
        return true;
    else
        k:=Integers() ! Index(S,P);
        OS:=RestrictToSuborder(OneIdeal(O),S : Check:=false);
        N:=Integers() ! Index(OS,P*OS);
        //N = k^(dim_P)
        assert N mod k eq 0;
        dim_P:=Ilog(k,N);
        return dim_P le 2;
    end if;
end intrinsic;

/// Check if the order $S$ is Bass, that is, if every overorder of $S$ is Gorenstein. This happens if and only if $\mathcal{O}/P\mathcal{O}$ has dimension at most 2 over $S/P$ for every prime $P$ of $S$, where $\mathcal{O}$ is the maximal order: see Corollary 4.4 and Proposition 4.6 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).
intrinsic IsBass(S::AlgEtQOrd) -> BoolElt
{Check if the order S is Bass, that is, if every overorder of S is Gorenstein. This happens if and only if O/PO has dimension at most 2 over S/P for every prime P of S, where O is the maximal order: see Corollary 4.4 and Proposition 4.6 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024).}
// S is Bass iff O/PO is at most 2-dimensional over S/P for every singular prime P, where O is
// the maximal order (see IsBassAtPrime). This coincides with the usual definition since O has the
// maximal number of generators as a fractional S-ideal [CM, Corollary 4.4] and S is Bass iff every
// ideal can be generated by at most 2 elements [CM, Proposition 4.6]. See also [HS, Definition
// 5.23].
    if not assigned S`IsBass then
        if assigned S`IsMaximal and S`IsMaximal then
            S`IsBass:=true;
        elif assigned S`SingularPrimes then
            S`IsBass:=forall{P:P in S`SingularPrimes | IsBassAtPrime(S,P)};
        else
            // As IsMaximal does: one singular prime at which S is not Bass suffices, so we stop at
            // the first one. The candidates are the primes above the p with p^2 | Discriminant(S),
            // and a prime is singular if and only if it is not invertible (see SingularPrimes). The
            // primes above p and their invertibility are stored, and Magma remembers the
            // factorization of the discriminant: a later SingularPrimes(S) reuses this work.
            bass:=true;
            for pe in Factorization(Discriminant(S)) do
                if pe[2] ge 2 and exists{ P : P in PrimesAboveRationalPrime(S,pe[1]) | not IsInvertible(P) and not IsBassAtPrime(S,P) } then
                    bass:=false;
                    break;
                end if;
            end for;
            S`IsBass:=bass;
        end if;
    end if;
    return S`IsBass;
end intrinsic;


//------------
// NonGorensteinPrimes
//------------

/// Given an order $S$, returns two sequences: the first contains the primes at which $S$ is locally not Gorenstein; the second contains the Cohen-Macaulay types of $S$ at these primes, that is, the dimension of $S^t/PS^t$ over $S/P$, where $S^t$ is the TraceDualIdeal of $S$.
intrinsic NonGorensteinPrimes(S::AlgEtQOrd)->SeqEnum,SeqEnum
{Given an order S, returns two sequences: the first contains the primes at which S is locally not Gorenstein; the second contains the Cohen-Macaulay types of S at these primes, that is, the dimension of S^t/PS^t over S/P, where S^t is the TraceDualIdeal of S.}
    if not assigned S`NonGorensteinPrimes then
        if IsGorenstein(S) then
            S`NonGorensteinPrimes:=<[],[]>;
        else
            St:=TraceDualIdeal(S);
            pp0:=PrimesAbove(St*ColonIdeal(S,St));
            pp:=[];
            dPs:=[];
            for P in pp0 do
                k:=Integers() ! Index(S,P);
                v:=Integers() ! Index(St,P*St);
                dP:=Ilog(k,v);
                assert dP gt 1; // don't want P such that S_P is Gorenstein
                Append(~pp,P);
                Append(~dPs,dP);
            end for;
            assert Min(dPs) ne 1;
            S`NonGorensteinPrimes:=< pp,dPs >;
        end if;
    end if;
    return Explode(S`NonGorensteinPrimes);
end intrinsic;

///# Example 6
/// ```
/// // Given an étale algebra A of dimension n over Q, the maximum Cohen-Macaulay type that an order can have is n-1 (see Proposition 4.9 of S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658 (2024)).
/// // An order with such maximal Cohen-Macaulay type can be found among the overorders of the order Z+p*O_A where p is an arbitrary rational prime. We verify this statement in an example.
/// _<x>:=PolynomialRing(Integers());
/// f:=x^4+8;
/// A:=EtaleAlgebra(f);
/// O:=MaximalOrder(A);
/// p:=7;
/// E:=Order([p*z:z in ZBasis(O)]);
/// n:=Dimension(A);
/// oo:=OverOrders(E);
/// exists{S:S in oo|CohenMacaulayType(S) eq n-1};
/// ```


/////////////////////////////////////////////////////
// functions for orders that locally have CM-type \leq 2
/////////////////////////////////////////////////////
// if S^t/P*S^t has dimension 2 over S/P then,
// locally at P, the only fractional ideals with
// multiplicator ring S are S and S^t, up to
// isomorphism [CM, Theorem 6.2].

wkicm_bar_CM_type2:=function(S,pp)
// Input:
//  S is an order such that for all primes P we have d(P) le 2.
//  pp is the list of primes P at which d(P)=2.
// Output: a sequence of ideals of S containing all weak equivalence
//  classes of fractional ideals with multiplicator ring S.
    St:=TraceDualIdeal(S);
    if #pp eq 1 then
        return [OneIdeal(S),St];
    else
        I:=MakeIntegral(St);
        pows:=[];
        for P in pp do
            p:=MinimalInteger(P); // P meet Z = pZ
            e:=Ilog(p,Integers()!Index(S,P)); // [S:P] = p^e
            // By [KP, Proposition 4.2 (ii)], with this m we have P^m \subseteq I locally at P. The
            // exponent uses the valuation at p of the global index [S:I], which is at least the
            // local one at P [KP, Proposition 4.2 (i)]: m may be larger than needed, which is
            // harmless. The local valuation is e times the length of S_P/I_P, a multiple of e, so
            // the rounding down of div keeps m large enough.
            m:=Valuation(Index(S,I),p) div e;
            Append(~pows,P^m);
        end for;
        // pows_hat[i] is the intersection of the pows[j] with j ne i (coprime ideals, so we can use
        // meet instead of *, which is faster), from the prefixes and the suffixes: see all_but_one
        pows_hat:=all_but_one(pows,func< I,J | I meet J >,OneIdeal(S));
        // For each choice of S or I at each P in pp, the ideal L below is equal to the chosen one
        // locally at each P in pp [CM, Lemma 6.4], and to S at the other primes. Hence the
        // 2^#pp ideals L represent the weak equivalence classes with multiplicator ring S [CM,
        // Theorem 6.2 and Corollary 6.5].
        Is:=[ seq : seq in CartesianProduct([[OneIdeal(S),I] : i in [1..#pp]]) ];
        out:=[];
        for I in Is do
            L:=&+[ (I[i]+pows[i]) * pows_hat[i] : i in [1..#pows_hat]];
            Append(~out,L);
        end for;
        return out;
     end if;
end function;

/* TESTS

    printf "### Testing LowCohenMacaulayType:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=x^4-10000*x^3-10000*x^2-10000*x-10000;
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    oo:=FindOverOrders(E);
    assert #oo eq 297;
    for S in oo do
        pp:=SingularPrimes(S);
        for P in pp do
            _:=CohenMacaulayTypeAtPrime(S,P);
        end for;
        pp_ng:=NonGorensteinPrimes(S);
        assert pp_ng subset pp;
        _:=CohenMacaulayType(S);
        printf ".";
    end for;
    // the ...AtPrime intrinsics need a prime of the order
    _<x>:=PolynomialRing(Integers());
    E:=EquationOrder(EtaleAlgebra((x^2+5)*(x^2+7)));
    P:=SingularPrimes(E)[1]; P2:=P*P;
    failed:=false; try _:=IsMaximalAtPrime(E,P2); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=CohenMacaulayTypeAtPrime(E,P2); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=IsGorensteinAtPrime(E,P2); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=IsBassAtPrime(E,P2); catch e failed:=true; end try; assert failed;
    assert not IsMaximalAtPrime(E,P);
    printf ".";
    // the ...AtPrime intrinsics at the primes known to be invertible (early exits) agree with the
    // computation at fresh copies of the primes, which do not know it; S is neither Gorenstein nor
    // Bass at the prime above 2
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+5)*(x^3-2));
    O:=MaximalOrder(A);
    S:=Order([ 2*z : z in ZBasis(O) ]);
    for p in [2,3,5,7] do
        for P in PrimesAboveRationalPrime(S,p) do
            inv:=IsInvertible(P);
            assert inv eq (p ne 2);
            Q:=Ideal(S,ZBasis(P));
            assert not assigned Q`IsInvertible;
            cm:=CohenMacaulayTypeAtPrime(S,Q);
            gor:=IsGorensteinAtPrime(S,Q);
            bass:=IsBassAtPrime(S,Q);
            if inv then
                assert cm eq 1 and gor and bass;
            else
                assert cm eq 4 and not gor and not bass; // the type of Z+2*O is 5-1
            end if;
            assert cm eq CohenMacaulayTypeAtPrime(S,P);
            assert gor eq IsGorensteinAtPrime(S,P);
            assert bass eq IsBassAtPrime(S,P);
        end for;
    end for;
    printf ".";
    // IsGorensteinAtPrime with the non-Gorenstein primes stored: the same answers as for a copy of
    // the order which does not know them, at the primes of the copy (fresh, without IsInvertible)
    E:=EquationOrder(EtaleAlgebra((x^2+5)*(x^2+20)*(x^3-2)));
    for S in [ E, Order([ 2*z : z in ZBasis(MaximalOrder(Algebra(E))) ]) ] do
        _:=NonGorensteinPrimes(S);
        assert assigned S`NonGorensteinPrimes;
        S2:=Order(ZBasis(S) : Check:=0, CheckIsKnownOrder:=false);
        for p in [2,3,5] do
            for P in PrimesAboveRationalPrime(S,p) do
                P2:=Ideal(S2,ZBasis(P));
                assert IsGorensteinAtPrime(S,P) eq IsGorensteinAtPrime(S2,P2);
            end for;
        end for;
    end for;
    printf ".";
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    S:=EquationOrder(A); P:=PrimesAbove(2*OneIdeal(EquationOrder(B)))[1];
    msg:="P must be a prime of S.";
    failed:=false; try _:=CohenMacaulayTypeAtPrime(S,P); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=IsGorensteinAtPrime(S,P); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=IsBassAtPrime(S,P); catch e failed:=msg in words(e); end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

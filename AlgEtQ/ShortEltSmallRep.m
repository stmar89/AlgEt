/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////



freeze;

declare verbose ShortEltSmallRep, 2;

declare attributes AlgEtQIdl : ShortElement, SmallRepresentative;

declare attributes AlgEtQ : AbsoluteBasisRepresentationMatrices; // see abs_basis_rep_matrices

import "Ord.m" : crQZ, crZQ, hnf, inclusion_matrix, zb_dM, zb_from_dM;
import "Idl.m" : num_gens, copy_of_stored_ideal;

///# Short Elements
/// Let $I$ be a fractional ideal in an étale algebra $A$ over $\mathbb{Q}$.
/// By LLL-reducing a $\mathbb{Z}$-basis of $I$, written in the coordinates of the absolute basis of $A$, and then picking an element with small coefficients with respect to that basis allows producing elements with small coefficients with respect to the absolute basis of $A$.

//------------
// ShortElement
//------------

next_short_non_zero_divisor:=function(zb,N,state)
// The elements returned by short_non_zero_divisors(zb,N), one at a time and in the same order, so
// that a caller which stops at the first one passing its own test does not compute the others
// (CoprimeRepresentative in Idl.m and TwoGeneratingSet in MinimalGenerators.m: there the first one
// usually passes, and building all of them took most of the time of the two intrinsics). The state
// is a tuple <i,s,k>: zb[1..i] and the first k combinations have been looked at, and s is the state
// of the Lehmer generator. The initial state is <0,1,0>. Returns true, the next element and the new
// state, or false when there is none left.
    i,s,k:=Explode(state);
    while i lt #zb do
        i+:=1;
        if not IsZeroDivisor(zb[i]) then
            return true,zb[i],<i,s,k>;
        end if;
    end while;
    while k lt N do
        k+:=1;
        cs:=[];
        for j in [1..#zb] do
            s:=(48271*s) mod (2^31-1);
            Append(~cs,(s mod 7)-3);
        end for;
        z:=DotProduct(cs,zb);
        if not IsZeroDivisor(z) then
            return true,z,<i,s,k>;
        end if;
    end while;
    return false,_,_;
end function;

short_non_zero_divisors:=function(zb,N : First:=false)
// Given a short Z-basis zb of a fractional ideal, returns short elements of the ideal which are not
// zero-divisors, in a fixed order: the elements of zb which are not zero-divisors, then the ones
// among N combinations of the elements of zb with coefficients in [-3..3] from a Lehmer generator
// with a fixed initial state. The combinations are needed in products of number fields, where the
// elements of zb can all be zero-divisors (for example for an ideal of the maximal order). The
// output depends only on zb: it is not random. With First, only the first of these elements is
// returned (a sequence with at most one element), and no other element is computed. The elements
// are produced by next_short_non_zero_divisor.
    cands:=[ Universe(zb) | ];
    more,z,state:=next_short_non_zero_divisor(zb,N,<0,1,0>);
    while more do
        Append(~cands,z);
        if First then
            break;
        end if;
        more,z,state:=next_short_non_zero_divisor(zb,N,state);
    end while;
    return cands;
end function;

/// Given a fractional ideal $I$, returns a non-zerodivisor in $I$ with small coefficients (in the LLL sense). This is achieved by picking, among the non-zerodivisors in an LLL-reduced $\mathbb{Z}$-basis of $I$ (in the absolute coordinates), one whose norm has the smallest absolute value. If all the elements of this basis are zerodivisors, then the first combination of them with small coefficients, in a fixed order, which is not a zerodivisor is returned: the output is not random. If the stored ZBasis is not LLL-reduced, it will be changed to an LLL-reduced one.
intrinsic ShortElement(I::AlgEtQIdl) ->AlgEtQElt
{Given a fractional ideal I, returns a non-zerodivisor in I with small coefficients (in the LLL sense). This is achieved by picking, among the non-zerodivisors in an LLL-reduced Z-basis of I (in the absolute coordinates), one whose norm has the smallest absolute value. If all the elements of this basis are zerodivisors, then the first combination of them with small coefficients, in a fixed order, which is not a zerodivisor is returned: the output is not random. If the stored ZBasis is not LLL-reduced, it will be changed to an LLL-reduced one.}
    if not assigned I`ShortElement then
        ZBasisLLL(I);
        B := ZBasis(I);
        elts:=[ x : x in B | not IsZeroDivisor(x) ];
        if #elts gt 0 then
            _,i:=Min([Abs(Norm(x)) : x in elts]);
            elt:=elts[i];
        else
            // All the elements of B are zero-divisors, which happens in products of number fields
            // (for example for ideals of the maximal order): we take the first combination of
            // them which is not a zero-divisor (see short_non_zero_divisors). Until 2026-11-29 the
            // one of smallest norm among 30 combinations was taken, which cost 30 combinations and
            // norms at every call (in the timing test IsPrincipal_6.3, 100 of 584 s with the
            // profiler).
            N:=30;
            repeat
                elts:=short_non_zero_divisors(B,N : First:=true);
                N*:=2;
            until #elts gt 0;
            elt:=elts[1];
        end if;
        I`ShortElement:= elt;
    end if;
    return I`ShortElement;
end intrinsic;

//------------
// SmallRepresentative
//------------

abs_basis_rep_matrices:=function(A)
// Returns dT and the integer matrix T whose j-th row contains the entries, row by row, of dT times
// RepresentationMatrix(A.j), for the j-th element A.j of the absolute basis of A, where dT is a
// common denominator. RepresentationMatrix is linear: for x with absolute coordinates c, it is the
// sum of the c[j]*RepresentationMatrix(A.j). So the representation matrices of the elements given
// by the rows of an integer matrix M are, row by row, the rows of M*T divided by dT. Stored in A.
    if not assigned A`AbsoluteBasisRepresentationMatrices then
        Q:=Matrix(Rationals(),[ Eltseq(RepresentationMatrix(b)) : b in AbsoluteBasis(A) ]);
        dT:=Integers()!Denominator(Q);
        A`AbsoluteBasisRepresentationMatrices:=<dT,crQZ(dT*Q)>;
    end if;
    return Explode(A`AbsoluteBasisRepresentationMatrices);
end function;

colon_of_order:=function(J)
// ColonIdeal(O,J) for the order O of J: the same output, and the same ideal (O:J) stored in J (see
// ColonIdeal(O,J) in Idl.m), computed from integer matrices when J has more than one generator and
// (O:J) is not stored yet. ColonIdeal computes the HNF of the matrix M of the conditions x*g in O,
// for the generators g of J, from their representation matrices: it creates the generators (the
// elements of the Z-basis of J, for an ideal created from an HNF), their representation matrices
// and the denominators of these (Denominator of a rational matrix loops over its entries), and
// creates the elements of the Z-basis of (O:J). Here the representation matrices of all the
// generators are one product of integer matrices (see abs_basis_rep_matrices), and the Z-basis of
// (O:J) is kept as an integer matrix: its elements are created only when they are asked for, as
// for the ideals created from an HNF. M is the same matrix as in ColonIdeal, with the same rows in
// the same order: the same HNF, and the same random numbers drawn by HermiteForm (they depend on
// its input).
    O:=Order(J);
    if num_gens(J) eq 1 or (assigned J`ColonIdealOfOrder and IsIdentical(Order(J`ColonIdealOfOrder),O)) then
        return ColonIdeal(O,J);
    end if;
    A:=Algebra(O);
    N:=AbsoluteDimension(A);
    // the generators of J, the rows of (1/dG)*MG: its working Z-basis if they are not stored (see
    // num_gens in Idl.m)
    if assigned J`Generators then
        Q:=Matrix(Rationals(),[ AbsoluteCoordinates(g) : g in J`Generators ]);
        dG:=Integers()!Denominator(Q);
        MG:=crQZ(dG*Q);
    else
        dG,MG:=zb_dM(J);
    end if;
    ng:=Nrows(MG);
    dT,T:=abs_basis_rep_matrices(A);
    D:=dG*dT;
    G:=MG*T; // the k-th row: the entries of D*RepresentationMatrix(g_k), row by row
    // ColonIdeal multiplies RepresentationMatrix(g_k) by l, the lcm of their denominators, which
    // divides D: l*RepresentationMatrix(g_k) is the k-th block of G divided by e = D/l. GCD of a
    // sequence starting with D: the gcds of huge entries with each other (e.g. in the timing test
    // SmallRepresentative_2.4) would cost much more.
    l:=LCM([ D div GCD([ D ] cat Eltseq(G[k])) : k in [1..ng] ]);
    e:=D div l;
    mIinv:=inclusion_matrix(OneIdeal(O));
    dI:=Integers()!Denominator(mIinv);
    ZIinv:=crQZ(dI*mIinv);
    // the products l*RepresentationMatrix(g_k)*ZIinv, one below the other
    X:=Matrix(Integers(),ng*N,N,Eltseq(G))*ZIinv;
    if e ne 1 then
        X:=crQZ((1/e)*crZQ(X));
    end if;
    M:=VerticalJoin([ Transpose(RowSubmatrix(X,(k-1)*N+1,N)) : k in [1..ng] ]);
    d:=dI*l;
    H:=hnf(M); // N x N and upper triangular: M has rank N
    assert Nrows(H) eq N;
    // as in ColonIdeal: the rows of (d/det)*Transpose(Adjoint(H)) are a Z-basis of (O:J), for det
    // the product of the diagonal entries of H (zb_from_dM divides by the gcd)
    det:=&*[ H[i,i] : i in [1..N] ];
    C:=New(AlgEtQIdl);
    C`Algebra:=A;
    C`Order:=O;
    C`ZBasis:=zb_from_dM(A,det,d*Transpose(Adjoint(H)));
    // the attributes set by CreateAlgEtQIdl in ColonIdeal
    if assigned O`IsMaximal and IsMaximal(O) then
        C`IsInvertible:=true;
        C`MultiplicatorRing:=O;
    end if;
    C`KnownPowers:=AssociativeArray();
    assert2 C*J subset OneIdeal(O);
    J`ColonIdealOfOrder:=C;
    return copy_of_stored_ideal(C);
end function;

lll_multiple:=function(I,a)
// Given a fractional ideal I and a non-zero-divisor a, returns a*I with an LLL-reduced Z-basis: the
// same ideal, with the same attributes and the same Z-basis, as a*I followed by ZBasisLLL (see
// '*' in Idl.m). When the Z-basis of I is known, a*ZBasis(I) is a Z-basis of a*I: '*' computes
// the products of a with the generators and with the Z-basis of I, and ZBasisLLL the coordinates
// of the latter and their denominator. Here the integer matrix of a*ZBasis(I) is the one of
// ZBasis(I) times the representation matrix of a: the same matrix, from which ZBasisLLL computes
// the HNF and the LLL reduction; the elements of the reduced basis are created only when they are
// asked for (see the generators below).
    if not assigned I`ZBasis then
        aI:=a*I;
        ZBasisLLL(aI);
        return aI;
    end if;
    A:=Algebra(I);
    N:=AbsoluteDimension(A);
    S:=Order(I);
    aI:=New(AlgEtQIdl);
    aI`Algebra:=A;
    aI`Order:=S;
    // a*I has the generators a*g of I. With dim of them, ZBasisLLL replaces them with the reduced
    // Z-basis (see replace_zbasis_if_smaller in Ord.m): they are not stored, and Generators
    // returns the working Z-basis (see num_gens in Idl.m), the reduced one.
    if num_gens(I) lt N then
        aI`Generators:=IndexedSetToSequence({@ g*a : g in Generators(I) @});
    end if;
    // the attributes set by CreateAlgEtQIdl and '*'
    if (assigned S`IsMaximal and IsMaximal(S)) or num_gens(aI) eq 1 then
        aI`IsInvertible:=true;
        aI`MultiplicatorRing:=S;
    end if;
    if assigned I`MultiplicatorRing then
        aI`MultiplicatorRing:=I`MultiplicatorRing;
    end if;
    if assigned I`IsInvertible then
        aI`IsInvertible:=I`IsInvertible;
    end if;
    aI`KnownPowers:=AssociativeArray();
    dI,MI:=zb_dM(I);
    // Za = dT*da*RepresentationMatrix(a), from the coordinates of a (see abs_basis_rep_matrices),
    // with da their denominator: for a with huge coordinates (e.g. in the timing test
    // SmallRepresentative_2.4) RepresentationMatrix costs much more
    ca:=AbsoluteCoordinates(a);
    da:=LCM([ Denominator(q) : q in ca ]);
    dT,T:=abs_basis_rep_matrices(A);
    Za:=Matrix(Integers(),N,N,Eltseq(Matrix(Integers(),1,N,[ Integers()!(da*q) : q in ca ])*T));
    // the k-th row of MI*Za is dI*da*dT times the coordinates of a*ZBasis(I)[k]
    aI`ZBasis:=zb_from_dM(A,dI*da*dT,MI*Za);
    ZBasisLLL(aI);
    return aI;
end function;

/// Given a fractional $R$-ideal $I$, returns the fractional $R$-ideal $a*I$, and the element $a$, where $a$ is a non-zero divisor chosen such that $a\cdot I \subseteq  R$, and the cardinality of $R/aI$ is small. More precisely, $a$ is the output of `ShortElement` when applied to $(R:I)$. Note that if $I$ is invertible then $R/aI$ is isomorphic to $(R:I)/aR$.
intrinsic SmallRepresentative(I::AlgEtQIdl) ->AlgEtQIdl,AlgEtQElt
{Given a fractional R-ideal I, returns the fractional R-ideal a*I, and the element a, where a is chosen so that a*I is a subset of R, and the cardinality of R/aI is small. More precisely, a is the output of ShortElement when applied to (R:I). Note that if I is invertible R/aI is isomorphic to (R:I)/aR.}
    if not assigned I`SmallRepresentative then
        R:=Order(I);
        // if I is invertible and its inverse is known, then the inverse is (R:I)
        cRI:=assigned I`Inverse select I`Inverse else colon_of_order(I); // = ColonIdeal(R,I)
        a:=ShortElement(cRI);
        // The ZBasis of aI might be very big. We make it smaller.
        // Since aI is contained in R with small index, its HNF has small entries even if ZBasis(I)
        // is huge, and ZBasisLLL will use it: this is much faster than the LLL of a*ZBasis(I).
        aI:=lll_multiple(I,a); // = a*I, followed by ZBasisLLL
        // If I is known to be invertible, then the inverse of aI is free: (aI)^-1 = a^-1*I^-1, and
        // I^-1 = (R:I). We store a and (R:I), and Inverse(aI) forms a^-1*(R:I) only when it is
        // asked for (see the attribute InverseData in Idl.m): a can be huge, and computing a^-1
        // then costs more than the rest of SmallRepresentative (the TR1 slowdown of dd7dac8,
        // where the inverse was formed at once: SmallRepresentative_2.4 +40%, ICM_5.7 +13%),
        // while the inverse of a small representative is used only in some computations (the
        // discrete logarithm and the negative powers in PicardGroup.m).
        if assigned I`IsInvertible and I`IsInvertible then
            aI`IsInvertible:=true;
            aI`MultiplicatorRing:=R;
            aI`InverseData:=<a,cRI>;
        end if;
        vprintf ShortEltSmallRep,2: "SmallRepresentative:\n
                                I = %o\n,aI = %o\n",PrintSeqAlgEtQElt(ZBasis(I)),PrintSeqAlgEtQElt(ZBasis(aI));
        I`SmallRepresentative:=<aI,a>;
    end if;
    return Explode(I`SmallRepresentative);
end intrinsic;


/* TESTS

    printf "### Testing ShortEltSmallRep:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=(x^2+5)*(x^2+7)*(x^2+11);
    assert IsSquarefree(f);
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    ff:=Conductor(E);
    _:=ShortElement(ff);
    oo:=FindOverOrders(E);
    for S in oo do
        printf ".";
        ff:=Conductor(S);
        _:=ShortElement(ff);
    end for;
    // SmallRepresentative: aI = a*I is integral, a is a non-zero-divisor in (R:I), the output is
    // stored, and for invertible I the index of aI in R is the index of a*R in (R:I) = I^-1.
    for R in [ E ] cat oo[1..Min(5,#oo)] do
        cR:=Conductor(R);
        for I in [ cR, OneIdeal(R), 7*cR, (1/3)*cR, cR^2 ] do
            aI,a:=SmallRepresentative(I);
            assert aI eq a*I and IsIntegral(aI) and not IsZeroDivisor(a) and a in ColonIdeal(R,I);
            aI2,a2:=SmallRepresentative(I);
            assert IsIdentical(aI2,aI) and a2 eq a;
            if IsInvertible(I) then
                assert Index(OneIdeal(R),aI) eq Index(ColonIdeal(R,I),a*OneIdeal(R));
            end if;
        end for;
        printf ".";
    end for;

    // SmallRepresentative of an ideal known to be invertible: the data for the inverse of aI is
    // stored, but not the inverse itself; Inverse(aI) forms it: it is (R:aI), it is stored, and its
    // stored inverse is aI.
    s:=1;
    for R in [ E ] cat oo[1..Min(5,#oo)] do
        AR:=Algebra(R);
        for k in [1..4] do
            gs:=[];
            for j in [1..2] do
                cs:=[];
                for i in [1..AbsoluteDimension(AR)] do
                    s:=(48271*s) mod (2^31-1);
                    Append(~cs,(s mod 7)-3);
                end for;
                Append(~gs,DotProduct(cs,ZBasis(R)));
            end for;
            if IsZeroDivisor(gs[1]) then
                continue;
            end if;
            I:=Ideal(R,gs);
            if IsInvertible(I) then
                // if I is equal to an ideal met before (e.g. to R), 'eq' has given it the small
                // representative of that ideal, whose inverse may have been formed already
                fresh:=not assigned I`SmallRepresentative;
                aI,a:=SmallRepresentative(I);
                assert assigned aI`InverseData and (not fresh or not assigned aI`Inverse);
                aIinv:=Inverse(aI);
                assert IsIdentical(aI`Inverse,aIinv) and IsIdentical(Inverse(aI),aIinv);
                assert aIinv eq ColonIdeal(R,aI) and IsInvertible(aIinv);
                assert aI*aIinv eq OneIdeal(R) and IsIdentical(aIinv`Inverse,aI);
            end if;
        end for;
        printf ".";
    end for;

    // ShortElement is not random: in a product of number fields, the LLL-reduced Z-basis of an
    // ideal of the maximal order consists of zero-divisors, and combinations of it are used: the
    // output is the first of them which is not a zero-divisor, the same for another seed.
    A:=EtaleAlgebra([ NumberField(x^2+1), NumberField(x^2-2), NumberField(x^3-5) ]);
    O:=MaximalOrder(A);
    n_comb:=0; // the number of ideals whose LLL-reduced Z-basis consists of zero-divisors
    for I in [ OneIdeal(O), 3*OneIdeal(O), &*PrimesAbove(6*O) ] do
        ZBasisLLL(I);
        SetSeed(1);
        I1:=Ideal(O,ZBasis(I));
        a:=ShortElement(I1);
        assert a in I and not IsZeroDivisor(a);
        zb:=ZBasis(I1); // LLL-reduced by ShortElement
        if forall{ z : z in zb | IsZeroDivisor(z) } then
            n_comb+:=1;
            s:=1;
            repeat
                cs:=[];
                for i in [1..#zb] do
                    s:=(48271*s) mod (2^31-1);
                    Append(~cs,(s mod 7)-3);
                end for;
                b:=DotProduct(cs,zb);
            until not IsZeroDivisor(b);
            assert a eq b;
        end if;
        SetSeed(2);
        I2:=Ideal(O,ZBasis(I));
        assert ShortElement(I2) eq a;
        printf ".";
    end for;
    assert n_comb gt 0;

    // SmallRepresentative computes (R:I) and a*I with an LLL-reduced Z-basis from integer matrices:
    // the same element a and the same Z-bases, hashes and generators as ColonIdeal, ShortElement,
    // '*' and ZBasisLLL on an equal ideal. For ideals created from an HNF (whose generators are
    // their Z-basis) and with dim or fewer generators, fractional ones, ideals with a known
    // inverse, and in an algebra where the representation matrices of the absolute basis have
    // denominators (a non-monic defining polynomial).
    lehmer_elts:=function(R,n,s)
    // n non-zero-divisors of R, combinations of ZBasis(R) from a Lehmer generator with state s
        zb:=ZBasis(R); gs:=[];
        while #gs lt n do
            cs:=[];
            for i in [1..#zb] do
                s:=(48271*s) mod (2^31-1);
                Append(~cs,(s mod 7)-3);
            end for;
            g:=DotProduct(cs,zb);
            if not IsZeroDivisor(g) then
                Append(~gs,g);
            end if;
        end while;
        return gs,s;
    end function;
    n_hnf:=0; // the number of ideals created from an HNF
    A2:=EtaleAlgebra([ NumberField(3*x^2-2), NumberField(x^3-5) ]);
    O2:=MaximalOrder(A2);
    S2:=Order([ One(A2) ] cat [ 6*z : z in ZBasis(O2) ]);
    s:=1;
    for R in [ E, O2, S2 ] do
        for k in [1..6] do
            gs,s:=lehmer_elts(R,6,s);
            c:=k mod 3 eq 0 select 1/3 else 1;
            // three equal ideals, built in the same way: from an HNF (k odd) or with the Z-basis of
            // a product as generators (k even)
            mk:=func< | k mod 2 eq 1 select Ideal(R,[ c*g : g in gs[1..2] ])*Ideal(R,gs[3..4])*Ideal(R,gs[5..6])
                                       else Ideal(R,ZBasis(Ideal(R,[ c*g : g in gs[1..2] ])*Ideal(R,gs[3..4]))) >;
            I1:=mk(); I2:=mk(); I3:=mk();
            _:=ZBasis(I1); _:=ZBasis(I3);
            if not assigned I1`Generators then
                n_hnf+:=1;
            end if;
            if k mod 4 eq 0 then
                _:=IsInvertible(I1); _:=IsInvertible(I2); _:=IsInvertible(I3);
            end if;
            aI,a:=SmallRepresentative(I1);
            C:=ColonIdeal(R,I2);
            assert ZBasis(ColonIdeal(R,I1)) eq ZBasis(C); // a copy of (R:I1), stored in I1
            if assigned I1`Inverse then
                assert ZBasis(I1`Inverse) eq ZBasis(I2`Inverse);
                C:=I2`Inverse;
            end if;
            assert ShortElement(C) eq a;
            if assigned aI`InverseData then
                assert aI`InverseData[1] eq a and ZBasis(aI`InverseData[2]) eq ZBasis(C);
            end if;
            bI:=a*I3;
            ZBasisLLL(bI);
            assert ZBasis(bI) eq ZBasis(aI) and myHash(bI) eq myHash(aI) and Generators(bI) eq Generators(aI);
            for att in [ "IsInvertible", "MultiplicatorRing" ] do
                assert assigned aI``att eq assigned bI``att;
                assert not assigned aI``att or aI``att eq bI``att;
            end for;
        end for;
        printf ".";
    end for;
    assert n_hnf gt 0;
    SetSeed(1);
    SetAssertions(1);
    printf " all good!";
*/

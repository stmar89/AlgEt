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



freeze;

// Both are stored as <list, GRH>, where GRH says whether some Picard group was computed under GRH:
// see valid_for in PicardGroup.m.
declare attributes AlgEtQOrd:   ICM,
                                ICM_bar;

import "PicardGroup.m" : valid_for;

///# Ideal class monoid
/// Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$. Ideal multiplication induces the structure of commutative monoid on the set of ideal classes of $R$, which we then call `ideal class monoid` of $R$.
/// We denote it by $\mathcal{I}(R)$.
/// The unit element of $\mathcal{I}(R)$ is the class of any principal fractional $R$-ideal.
/// See Definition 3.1 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), where $\mathcal{I}(R)$ is denoted by $\mathrm{ICM}(R)$.
///
/// In MAGMA there are two ways of computing the ideal class monoid, which are described in the next subsections.

///## Representatives of the ideal class monoid
/// The first method to compute the ideal class monoid returns a sequence of representatives of the ideal classes.
/// We have a partitioning $\mathcal{I}(R) = \bigsqcup_S \mathcal{I}_S(R)$ where the disjoint union is taken over the overorders $S$ of $R$ and $\mathcal{I}_S(R)$ is the subset of $\mathcal{I}(R)$ consisting of ideal classes with multiplicator ring $S$.
/// The computation is then performed by first computing $\mathcal{W}(R)$ and then observing that for each overorder $S$ of $R$, the Picard group $\mathrm{Pic}(S)$ acts freely on $\mathcal{I}_S(R)$ with quotient space $\mathcal{W}_S(R)$: see Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).

/// Given an order $S$, returns a sequence of fractional $S$-ideals representing the ideal classes. The parameter `GRH` (default false) can be set to true to assume GRH in the computation of the Picard groups of the overorders of $S$. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes and the Picard groups of the overorders of $S$, using Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IdealClassMonoid(S::AlgEtQOrd : GRH:=false ) -> SeqEnum
{Given an order S, returns a sequence of fractional S-ideals representing the ideal classes. The parameter GRH (default false) can be set to true to assume GRH in the computation of the Picard groups of the overorders of S. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes and the Picard groups of the overorders of S, using Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    return ICM(S : GRH:=GRH);
end intrinsic;

///ditto
intrinsic ICM(S::AlgEtQOrd : GRH:=false ) -> SeqEnum
{ " } // "
    if not assigned S`ICM or not valid_for(S`ICM[2],GRH) then
        // the overorders T of S and their WKICM_bar(T); the classes of S are not needed. The ideal
        // classes of S are the disjoint union over T of the classes with multiplicator ring T, that
        // is, of ICM_bar(T), computed from WKICM_bar(T) and Pic(T) [ICM, Theorem 4.6].
        PopulateWKICM_bar(S);
        seqOO:=OverOrders(S);
        seqICM:=[];
        used_GRH:=false; // whether some Picard group was computed under GRH
        for T in seqOO do
            ICM_barT := [RestrictToSuborder(I,S : Check:=false) : I in ICM_bar(T: GRH:=GRH )];
            used_GRH:=used_GRH or T`ICM_bar[2];
            seqICM:=seqICM cat ICM_barT;
        end for;
        assert forall{I: I in seqICM | Order(I) eq S};
        for I in seqICM do
            ZBasisLLL(I);
        end for;
        S`ICM:=<seqICM,used_GRH>;
    end if;
    return S`ICM[1];
end intrinsic;

/// Given an order $S$, returns a sequence containing all representatives of the ideal classes of fractional $S$-ideals with multiplicator ring $S$. The parameter `GRH` (default false) can be set to true to assume GRH in the computation of the Picard group of $S$. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes with multiplicator ring $S$ and the Picard group of $S$, using Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IdealClassesWithPrescribedMultiplicatorRing(S::AlgEtQOrd : GRH:=false ) -> SeqEnum
{Given an order S, returns a sequence containing all representatives of the ideal classes of fractional S-ideals with multiplicator ring S. The parameter GRH (default false) can be set to true to assume GRH in the computation of the Picard group of S. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. The ideal classes are computed from the weak equivalence classes with multiplicator ring S and the Picard group of S, using Theorem 4.6 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    return ICM_bar(S : GRH:=GRH);
end intrinsic;

///ditto
intrinsic ICM_bar(S::AlgEtQOrd : GRH:=false ) -> SeqEnum
{ " } // "
    if not assigned S`ICM_bar or not valid_for(S`ICM_bar[2],GRH) then
        seqWKS_bar:=WKICM_bar(S);
        GS,gS:=PicardGroup(S : GRH:=GRH );
        used_GRH:=S`PicardGroup[3]; // the stored Picard group can be one computed without GRH
        repS:=[gS(x) : x in GS];
        // the products are pairwise non-isomorphic and represent all the ideal classes with
        // multiplicator ring S [ICM, Theorem 4.6]
        ICM_barS := &cat[[I*J : I in seqWKS_bar] : J in repS];
        // the multiplicator rings computed on fresh copies, before the attribute is set below
        assert2 forall{J : J in ICM_barS | MultiplicatorRing(Ideal(S,ZBasis(J))) eq S};
        for iI in [1..#ICM_barS] do
            I:=ICM_barS[iI];
            I`MultiplicatorRing:=S;
            ZBasisLLL(I);
        end for;
        assert forall{J : J in ICM_barS | Order(J) eq S};
        S`ICM_bar:=<ICM_barS,used_GRH>;
    end if;
    return S`ICM_bar[1];
end intrinsic;

/* TESTS

    printf "### Testing ICM:";
    //AttachSpec("../spec");
    SetAssertions(2);
    SetClassGroupBounds("GRH");
    _<x>:=PolynomialRing(Integers());
    polys:=[
        x^3-100*x^2-100*x-100,
        x^4+291*x^3-988*x^2-1000*x-1000,
        x^3+31*x^2+43*x+77
        ];
    for f in polys do
        K:=EtaleAlgebra(f);
        E:=EquationOrder(K);
        _:=ICM(E);
        printf ".";
    end for;
    // a result computed under GRH is not returned when it is asked without GRH
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+5)*(x^2+7)); E:=EquationOrder(A);
    L1:=ICM_bar(E : GRH:=true); assert E`ICM_bar[2];
    L2:=ICM_bar(E); assert not E`ICM_bar[2] and not E`PicardGroup[3] and #L1 eq #L2;
    // an unconditional result is valid under GRH
    L3:=ICM_bar(E : GRH:=true); assert IsIdentical(L2,L3);
    printf ".";
    // ICM reads only the overorders and their weak equivalence classes with prescribed
    // multiplicator ring (PopulateWKICM_bar): ICM after WKICM, and WKICM after ICM, in two fresh
    // algebras, with 1 and 3 singular primes. The numbers of classes: #ICM is the sum over the
    // overorders T of #Pic(T) times #WKICM_bar(T).
    for f in [ x^3+31*x^2+43*x+77, x^4+291*x^3-988*x^2-1000*x-1000 ] do
        E1:=EquationOrder(EtaleAlgebra(f));
        wk1:=WKICM(E1);
        icm1:=ICM(E1);
        E2:=EquationOrder(EtaleAlgebra(f));
        icm2:=ICM(E2);
        assert #SingularPrimes(E2) gt 1 or not assigned E2`WKICM; // not built by ICM
        wk2:=WKICM(E2);
        assert #wk1 eq #wk2 and #icm1 eq #icm2;
        assert #icm2 eq &+[ #PicardGroup(T)*#WKICM_bar(T) : T in OverOrders(E2) ];
        assert forall{ I : I in icm1 cat wk1 | Order(I) eq E1 };
        assert forall{ I : I in icm2 cat wk2 | Order(I) eq E2 };
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/
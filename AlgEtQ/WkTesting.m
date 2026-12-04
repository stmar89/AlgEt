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

declare verbose AlgEtQIdlWkClasses,3;

///# Weak equivalence classes
/// Let $R$ be an order, and $I$ and $J$ be fractional $R$-ideals in an étale algebra $A$ over $\mathbb{Q}$. Then the following statements are equivalent:
/// - $I_{\mathfrak{p}} \simeq J_{\mathfrak{p}}$ as $R_{\mathfrak{p}}$-modules for every maximal ideal $\mathfrak{p}$ of $R$.
/// - $I_p \simeq J_p$ as $R_p$-modules for every rational prime $p$.
/// - $1 \in (I:J)(J:I)$.
/// - $I$ and $J$ have the same multiplicator ring, say $S$, and there exists an invertible fractional $S$-ideal $L$ such that $I = LJ$.
/// If the previous conditions hold, one says that $I$ and $J$ are `weakly equivalent`; then $L = (I:J)$.
/// This is an equivalence relation.
///
/// Note that if $I$ is an order, then $J$ is weakly equivalent to $I$ if and only if $J$ is an invertible $I$-ideal. If both $I$ and $J$ are orders then they are weakly equivalent if and only if they are equal.
///
/// In the literature, the same notion sometimes goes under the name `local isomorphism`.
/// See Proposition 4.1 and Remark 4.3 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), and Definition 3.5, Remark 3.7 and Proposition 3.8 of S. Marseglia, "Local isomorphism classes of fractional ideals of orders in étale algebras", J. Algebra 673 (2025).

/// Given fractional ideals $I$ and $J$, returns whether they are weakly equivalent, that is, if $1 \in (I:J)\cdot(J:I)$. If $I$ and $J$ are weakly equivalent then also the colon ideals $(I:J)$ and $(J:I)$ are returned as ideals over the multiplicator ring of $I$ and $J$. The fractional ideals are not required to be defined over the same order. See Proposition 4.1 and Corollary 4.5 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IsWeakEquivalent(I::AlgEtQIdl,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Given fractional ideals I and J, returns whether they are weakly equivalent, that is, if 1 \in (I:J)*(J:I). If I and J are weakly equivalent then also the colon ideals (I:J) and (J:I) are returned as ideals over the multiplicator ring of I and J. The fractional ideals are not required to be defined over the same order. See Proposition 4.1 and Corollary 4.5 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    S := MultiplicatorRing(I);
    if MultiplicatorRing(J) ne S then
        return false,_,_;
    else
        IS:=ExtendToMultiplicatorRing(I);
        JS:=ExtendToMultiplicatorRing(J); // over the multiplicator ring of J, equal to S
        CIJ:=ColonIdeal(IS,JS);
        CJI:=ColonIdeal(JS,IS);
        id:=(CIJ*CJI);
        // I and J are weakly equivalent if and only if 1 is in (I:J)(J:I) [ICM, Proposition 4.1],
        // [Loc, Proposition 3.8]. Then (I:J) and (J:I) are invertible S-ideals, inverse to each
        // other, and I = (I:J)J [ICM, Corollary 4.5].
        // faster than OneIdeal(S) eq CIJ*CJI. The test does not depend on the order of
        // definition of the ideals.
        test:=One(Algebra(I)) in id;
        if not test then
            return false,_,_;
        else
            return true,CIJ,CJI;
        end if;
    end if;
end intrinsic;

/// Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of $O_1$ is also returned, twice.
intrinsic IsWeakEquivalent(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of O1 is also returned, twice.}
    if O1 eq O2 then
        return true,OneIdeal(O1),OneIdeal(O1);
    else
        return false,_,_;
    end if;
end intrinsic;

/// Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, the inverse $(O:J)$ and $J$ are also returned.
intrinsic IsWeakEquivalent(O::AlgEtQOrd,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the ideal J is weakly equivalent to order O, that is, if J is invertible in O. If so, the inverse (O:J) and J are also returned.}
    return IsWeakEquivalent(OneIdeal(O), J);
end intrinsic;

/// Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, $J$ and its inverse $(O:J)$ are also returned.
intrinsic IsWeakEquivalent(J::AlgEtQIdl,O::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the ideal J is weakly equivalent to order O, that is, if J is invertible in O. If so, J and its inverse (O:J) are also returned.}
    return IsWeakEquivalent(J,OneIdeal(O));
end intrinsic;

/// Checks if $I$ and $J$ are weakly equivalent, that is, if $1 \in (I:J)\cdot(J:I)$, or equivalently, if $I$ and $J$ are locally equivalent at all primes of their common multiplicator ring. If $I$ and $J$ are weakly equivalent then also the colon ideals $(I:J)$ and $(J:I)$ are returned as ideals over the multiplicator ring of $I$ and $J$. This function does not require that the ideals are defined over the same order. See Proposition 4.1 and Corollary 4.5 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IsWeaklyEquivalent(I::AlgEtQIdl,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if I and J are weakly equivalent, that is, if 1 \in (I:J)*(J:I), or equivalently, if I and J are locally equivalent at all primes of their common multiplicator ring. If I and J are weakly equivalent then also the colon ideals (I:J) and (J:I) are returned as ideals over the multiplicator ring of I and J. This function does not require that the ideals are defined over the same order. See Proposition 4.1 and Corollary 4.5 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    return IsWeakEquivalent(I,J);
end intrinsic;

/// Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of $O_1$ is also returned, twice.
intrinsic IsWeaklyEquivalent(O1::AlgEtQOrd,O2::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the two orders are weakly equivalent, that is, equal. If so, the unit ideal of O1 is also returned, twice.}
    if O1 eq O2 then
        return true,OneIdeal(O1),OneIdeal(O1);
    else
        return false,_,_;
    end if;
end intrinsic;

/// Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, the inverse $(O:J)$ and $J$ are also returned.
intrinsic IsWeaklyEquivalent(O::AlgEtQOrd,J::AlgEtQIdl)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the ideal J is weakly equivalent to order O, that is, if J is invertible in O. If so, the inverse (O:J) and J are also returned.}
    return IsWeakEquivalent(OneIdeal(O), J);
end intrinsic;

/// Checks if the ideal $J$ is weakly equivalent to order $O$, that is, if $J$ is invertible in $O$. If so, $J$ and its inverse $(O:J)$ are also returned.
intrinsic IsWeaklyEquivalent(J::AlgEtQIdl,O::AlgEtQOrd)->BoolElt,AlgEtQIdl,AlgEtQIdl
{Checks if the ideal J is weakly equivalent to order O, that is, if J is invertible in O. If so, J and its inverse (O:J) are also returned.}
    return IsWeakEquivalent(J,OneIdeal(O));
end intrinsic;

/* TESTS

    printf "### Testing WKEq:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=x^4-100*x^3-100*x^2-100*x-100;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    O:=MaximalOrder(K);
    ff:=Conductor(E);
    t,C1,C2:=IsWeakEquivalent(E,ff);
    assert not t;
    assert not IsWeakEquivalent(OneIdeal(E),ff);
    assert not IsWeakEquivalent(E,O);
    assert t and C1*ExtendToMaximalOrder(ff) eq OneIdeal(O) and C2 eq ExtendToMaximalOrder(ff) where t,C1,C2:=IsWeakEquivalent(O,ff);
    SetAssertions(1);
    printf " all good!";
*/

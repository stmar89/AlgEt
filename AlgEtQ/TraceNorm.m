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

declare verbose AlgEtQTraceNorm, 3;

declare attributes AlgEtQ : InverseTraceForm; // the inverse of the matrix (Tr(b_i*b_j))_{i,j} of
                                              // the trace form on the absolute basis b_1,...,b_n
                                              // of the algebra: its rows are the absolute
                                              // coordinates of the trace dual basis of
                                              // b_1,...,b_n. Written by inverse_trace_form, for
                                              // TraceDualIdeal.

import "Lattices.m" : inclusion_matrix, int_matrix, copy_attributes;

///# Trace and norm
/// Let $A$ be an étale algebra over $\mathbb{Q}$, with components $K_1,\ldots,K_n$.
/// We define the `(absolute) trace` on $A$ as the additive map $\mathrm{Tr}_{A/\mathbb{Q}}\colon A\to \mathbb{Q}$ that sends an element $a=(a_1,\ldots,a_n)\in A$ to $\sum_{i=1}^n \mathrm{Tr}_{K_i/\mathbb{Q}}(a_i)$.
/// Let $m_a$ be the matrix representing the multiplication-by-$a$ on $A$ with respect to any basis of $A$ over $\mathbb{Q}$. Then $\mathrm{Tr}_{A/\mathbb{Q}}(a)$ equals the trace of $m_a$.
///
/// We define the `(absolute) norm` on $A$ as the multiplicative map $\mathrm{N}_{A/\mathbb{Q}}\colon A \to \mathbb{Q}$ that sends a unit $a=(a_1,\ldots,a_n) \in A$ to $\prod_{i=1}^n \mathrm{N}_{K_i/\mathbb{Q}}(a_i)$ and every zero-divisor to $0$.
/// Then $\mathrm{N}_{A/\mathbb{Q}}(a)$ equals the determinant of the matrix $m_a$.

//------------
// Trace and Norm
//------------

/// Returns the (absolute) trace of the element.
intrinsic Trace(x::AlgEtQElt) -> FldRatElt
{Returns the (absolute) trace of the element.}
    return AbsoluteTrace(x);
end intrinsic;

///ditto
intrinsic AbsoluteTrace(x::AlgEtQElt) -> FldRatElt
{ " } // "
    return &+[AbsoluteTrace(y) : y in Components(x)];
end intrinsic;

/// Returns the (absolute) norm of the element.
intrinsic Norm(x::AlgEtQElt) -> FldRatElt
{Returns the (absolute) norm of the element.}
    return AbsoluteNorm(x);
end intrinsic;

///ditto
intrinsic AbsoluteNorm(x::AlgEtQElt) -> FldRatElt
{ " } // "
    return &*[AbsoluteNorm(y) : y in Components(x)];
end intrinsic;


///## Trace dual ideals
/// Let $I$ be an order or a fractional ideal in an étale algebra $A$ over $\mathbb{Q}$.
/// We define the `trace dual ideal` of $I$ as $I^t=\{ a\in A : \mathrm{Tr}_{A/\mathbb{Q}}(a\cdot I) \subseteq \mathbb{Z} \}$.
/// For fractional ideals $I$ and $J$ and a unit $a\in A$, we have:
/// - if $I \subseteq J$ then $J^t \subseteq I^t$ and $\#(J/I) = \#(I^t/J^t)$;
/// - $(aI)^t = \frac{1}{a}I^t$;
/// - $(I+J)^t = I^t \cap J^t$;
/// - $(I\cap J)^t = I^t + J^t$;
/// - $(I:J)^t = I^t\cdot J$.

//------------
// Trace dual ideal
//------------

inverse_trace_form:=function(A)
// The inverse of the matrix T of the trace form on the absolute basis of A, for an algebra A over
// the prime field, computed once and stored in A`InverseTraceForm. The absolute basis of A is the
// concatenation of the absolute bases of the components (see AbsoluteBasis), and the product of
// elements of different components is zero: T is block diagonal, with blocks the trace forms of the
// components.
    if not assigned A`InverseTraceForm then
        nf:=Components(A);
        // the trace form of a component K, on its absolute basis
        trace_form:=func< K | Matrix(Rationals(),[ [ AbsoluteTrace(b*c) : c in AbsoluteBasis(K) ] :
                                                                         b in AbsoluteBasis(K) ]) >;
        // DiagonalJoin accepts a sequence of matrices only if they have the same size (see
        // AbsoluteRepresentationMatrix): the blocks are joined one at a time
        T:=trace_form(nf[1]);
        for k in [2..#nf] do
            T:=DiagonalJoin(T,trace_form(nf[k]));
        end for;
        assert2 T eq Matrix(Rationals(),[ [ AbsoluteTrace(b*c) : c in AbsoluteBasis(A) ] :
                                                                  b in AbsoluteBasis(A) ]);
        A`InverseTraceForm:=T^-1;
    end if;
    return A`InverseTraceForm;
end function;

/// Returns the trace dual ideal of the given fractional ideal.
intrinsic TraceDualIdeal(I::AlgEtQIdl) -> AlgEtQIdl
{Returns the trace dual ideal of the given fractional ideal.}
    if not assigned I`TraceDualIdeal then
        A:=Algebra(I);
        require PrimeField(A) eq BaseField(A) : "The algebra of I must be defined over the prime field.";
        S:=Order(I);
        // Let M be the matrix of the absolute coordinates of the Z-basis of I (one row for each
        // element) and T the trace form on the absolute basis of A. The traces of the products of
        // the elements of the Z-basis are the entries of Q = M*T*M^t, and the dual basis is the one
        // with coordinates Q^-1*M = (M^-1)^t*T^-1, where M^-1 is the inclusion matrix of I (stored)
        // and T^-1 is computed once for A: one matrix product, instead of the n^2 products of
        // elements and their traces needed for Q.
        Minv:=inclusion_matrix(I); // it computes the Z-basis of I, if needed
        d,M:=int_matrix(Transpose(Minv)*inverse_trace_form(A));
        It:=Ideal(S,M,d : ZSpan); // the rows of (1/d)*M are a Z-basis of It
        assert2 Matrix(Rationals(),[ [ AbsoluteTrace(b*c) : c in ZBasis(It) ] : b in ZBasis(I) ]) eq
                IdentityMatrix(Rationals(),Nrows(M));
        // the multiplicator ring of I is the same as the one of its trace dual
        copy_attributes(It,I,[ "MultiplicatorRing" ]);
        ZBasisLLL(It);
        I`TraceDualIdeal:=It;
        It`TraceDualIdeal:=I; // (I^t)^t = I
    end if;
    return I`TraceDualIdeal;
end intrinsic;

/// Returns the trace dual ideal of the given order.
intrinsic TraceDualIdeal(O::AlgEtQOrd) -> AlgEtQIdl
{Returns the trace dual ideal of the given order.}
    if not assigned O`TraceDualIdeal then
        Ot:=TraceDualIdeal(OneIdeal(O));
        O`TraceDualIdeal := Ot;
    end if;
    return O`TraceDualIdeal;
end intrinsic;

/* TESTS

    printf "### Testing Trace and Norm:";
    //AttachSpec("../spec");
    SetAssertions(2);
    SetVerbose("AlgEtQTraceNorm",1);

    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    for i in [1..100] do
        a:=Random(A);
        b:=Random(A);
        assert Trace(a)+Trace(b) eq Trace(a+b);
        assert Norm(a)*Norm(b) eq Norm(a*b);
    end for;

    // TraceDualIdeal, on ideals of non-maximal orders: the identities listed in the documentation,
    // and the definition (the traces of the products of the Z-bases are integers)
    lehmer_ideals:=function(S,n)
    // n ideals of S, each generated by two elements from a Lehmer generator with fixed initial
    // state
        A:=Algebra(S); s:=1; ids:=[];
        while #ids lt n do
            gs:=[];
            for k in [1..2] do
                cs:=[];
                for i in [1..AbsoluteDimension(A)] do
                    s:=(48271*s) mod (2^31-1);
                    Append(~cs,(s mod 7)-3);
                end for;
                Append(~gs,DotProduct(cs,ZBasis(S)));
            end for;
            if not IsZeroDivisor(gs[1]) then
                Append(~ids,Ideal(S,gs));
            end if;
        end while;
        return ids;
    end function;
    for f in [ x^4-1000*x^3-1000*x^2-1000*x-1000, (x^2+5)*(x^3-2000) ] do
        A:=EtaleAlgebra(f);
        E:=EquationOrder(A);
        ids:=lehmer_ideals(E,4) cat [ Conductor(E), OneIdeal(E) ];
        a:=ids[1]`Generators[1]; // not a zero-divisor
        for I in ids do
            It:=TraceDualIdeal(I);
            assert forall{ 0 : x,y in [1..#ZBasis(I)] |
                                IsIntegral(AbsoluteTrace(ZBasis(I)[x]*ZBasis(It)[y])) };
            assert TraceDualIdeal(It) eq I;
            assert TraceDualIdeal(a*I) eq (1/a)*It;
            for J in ids do
                Jt:=TraceDualIdeal(J);
                assert TraceDualIdeal(I+J) eq It meet Jt;
                assert TraceDualIdeal(I meet J) eq It+Jt;
                assert TraceDualIdeal(ColonIdeal(I,J)) eq It*J;
                if I subset J then
                    assert Index(J,I) eq Index(It,Jt);
                end if;
            end for;
        end for;
        assert TraceDualIdeal(E) eq TraceDualIdeal(OneIdeal(E));
        printf ".";
    end for;
    // (I^t)^t is I itself, in a fresh algebra (eq copies attributes between equal ideals)
    A:=EtaleAlgebra((x^2+5)*(x^3-2));
    E:=EquationOrder(A);
    pi:=PrimitiveElement(A);
    I:=Ideal(E,[ A!3, pi^2+1 ]);
    It:=TraceDualIdeal(I);
    assert IsIdentical(TraceDualIdeal(It),I);
    assert TraceDualIdeal(Ideal(E,ZBasis(It))) eq I;
    printf ".";
    // TraceDualIdeal from the trace form of the algebra, block diagonal: components of degree one
    // (also A = Q), and an algebra given by number fields. J = I^t if and only if the matrix of the
    // traces of the products of the Z-bases of I and J is integral of determinant 1 or -1.
    K1:=NumberField(x^3-2); K2:=NumberField(x^2+3); KQ:=NumberField(x-1 : DoLinearExtension);
    for A in [ EtaleAlgebra((x-1)*(x^2+5)*(x^3-2)), EtaleAlgebra(x-1), EtaleAlgebra([K1,K2,KQ]) ] do
        E:=EquationOrder(A);
        O:=MaximalOrder(A);
        for I in [ OneIdeal(E), 2*OneIdeal(E), Conductor(E), OneIdeal(O), (1/3)*OneIdeal(O) ] do
            It:=TraceDualIdeal(I);
            Tr:=Matrix([ [ AbsoluteTrace(b*c) : c in ZBasis(It) ] : b in ZBasis(I) ]);
            assert IsCoercible(MatrixRing(Integers(),AbsoluteDimension(A)),Tr) and
                   Abs(Determinant(Tr)) eq 1;
        end for;
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/
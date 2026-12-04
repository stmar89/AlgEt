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

declare verbose AlgEtQ, 1;

declare type AlgEtQ[AlgEtQElt];

declare attributes AlgEtQ : DefiningPolynomial,
                           Dimension,
                           AbsoluteDimension,
                           BaseField, // a tup : <F,m> where F is the Base field and m is the
                                      // diagonal embedding into A
                           HasBaseField, //a boolean
                           PrimeField,
                           Components; //a tup of 3 sequences: the first are the NF,
                                         //the second are embeddings and the third are projections


///# Étale algebras
/// An `étale algebra` $A$ over a field $K$ is a finite product of finite separable extensions $K_1,\ldots,K_n$ of $K$.
/// Typical examples are:
/// - $A = K\times K$ where $K$ is a number field.
/// - $A = \dfrac{K[x]}{f(x)}$ where $f(x)$ is a polynomial in $K[x]$ with no repeated roots over $\overline{K}$.
/// We will refer to the field $K$ as the `prime field` of $A$ and to the fields $K_1,\ldots,K_n$ as the `components` of $A$.
/// If $F$ is a finite extension of $K$ such that $K_1,\ldots,K_n$ are all defined as relative extensions of $F$, we call $F$ the `base field` of $A$.
/// If $A$ is created from a polynomial $f(x)$, that is, $A = F[x]/(f(x))$, then $f(x)$ is the `defining polynomial` of $A$. The components of $A$ are then the fields defined by the irreducible factors of $f(x)$, so the product of their defining polynomials can differ from $f(x)$ by a non-zero constant factor, for example when $f(x)$ is not monic.
/// If $A$ is created from components $K_1,\ldots,K_n$ whose defining polynomials $f_1(x),\ldots,f_n(x) \in F[x]$ are pairwise coprime, then $A$ is isomorphic to the étale algebra $F[x]/(f(x))$ where $f(x) = f_1(x)\cdot \cdots \cdot f_n(x)$, and $f(x)$ is the defining polynomial of $A$.

///# Étale algebras over $\mathbb{Q}$
/// Currently we have implemented in MAGMA the type `AlgEtQ` which corresponds to étale algebras over the rational field $\mathbb{Q}$.
/// An étale algebra over $\mathbb{Q}$ of type `AlgEtQ` can be created using either a sequence of number fields, given as absolute extensions of $\mathbb{Q}$, or a polynomial in $\mathbb{Z}[x]$ or $\mathbb{Q}[x]$ with no repeated complex roots.
/// For such an algebra, the base field coincides with the prime field $\mathbb{Q}$.

/// Given a sequence of number fields which are absolute extensions of the rational field, returns the étale algebra corresponding to the direct product. The number fields with DefiningPolynomial of degree one need to be created with DoLinearExtension set to true. A number field defined by more than one polynomial, such as `NumberField([x^2-2,x^2-3] : Abs)`, is replaced by an isomorphic field defined by one polynomial, computed by `SimpleExtension`: this field is the component of the algebra, and the elements of the given field can still be coerced into the algebra.
intrinsic EtaleAlgebra(seq::SeqEnum[FldNum]) -> AlgEtQ
{Given a sequence of number fields which are absolute extensions of the rational field, returns the étale algebra corresponding to the direct product. The number fields with DefiningPolynomial of degree one need to be created with DoLinearExtension set to true. A number field defined by more than one polynomial, such as NumberField([x^2-2,x^2-3] : Abs), is replaced by an isomorphic field defined by one polynomial, computed by SimpleExtension: this field is the component of the algebra, and the elements of the given field can still be coerced into the algebra.}
// funny stuff: ExtendedType([NumberField(g[1]) : g in Factorization(f)]); for
// f:=(x^8+16)*(x^8+81); returns SeqEnum[FldNum] and not SeqEnum[FldNum[FldRat]]
    require #seq gt 0 : "At least one number field must be given.";
    require forall{ K : K in seq | ISA(ExtendedType(K),FldNum[FldRat])} : "The number fields must be absolute extensions of Q.";
    // The package needs a primitive element of each component (DefiningPolynomial as one
    // polynomial, e.g. in IsIntegral), and so do Magma's Subfields and HasComplexConjugate. Magma
    // coerces elements between a field and its SimpleExtension, in both directions.
    seq:=[ IsSimple(K) select K else SimpleExtension(K) : K in seq ];
    A:=New(AlgEtQ);
    embs:=[ map< seq[i]->A | x:-> A! (<seq[j]!0 : j in [1..i-1]> cat <x> cat <seq[j]!0 : j in [i+1..#seq]>)  > : i in [1..#seq] ];
    projs:=[ map< A->seq[i] | y:-> Components(y)[i] > : i in [1..#seq] ];
    A`Components:=<seq,embs,projs>;
    return A;
end intrinsic;


/// Given a polynomial $f$ with integer or rational coefficients, which is squarefree, that is, with no repeated complex roots, returns the étale algebra $\mathbb{Q}[x]/(f)$, which is the product of the number fields defined by the irreducible factors of $f$. A constant factor of $f$ is ignored: for example, $2x^2+2$ and $x^2+1$ give the same components. The defining polynomial of the output is $f$.
intrinsic EtaleAlgebra(f::RngUPolElt[RngQZ]) -> AlgEtQ
{Given a polynomial f with integer or rational coefficients, which is squarefree, that is, with no repeated complex roots, returns the étale algebra Q[x]/(f), which is the product of the number fields defined by the irreducible factors of f. A constant factor of f is ignored: for example, 2x^2+2 and x^2+1 give the same components. The defining polynomial of the output is f.}
    // Over Z, IsSquarefree and Factorization see the content of f (2x^2+2 has the factor 2, which
    // is not a number field, and 4x^2+4 is not squarefree), while Q[x]/(f) does not depend on it:
    // we use the primitive part of f, which is f itself when f is primitive. Over Q the leading
    // coefficient plays no role (the factors are monic).
    f0:=Type(CoefficientRing(f)) eq RngInt select PrimitivePart(f) else f;
    require IsSquarefree(f0) : "The polynomial must be squarefree.";
    A:=EtaleAlgebra([NumberField(g[1]: DoLinearExtension) : g in Factorization(f0)]);
    // DoLinearExtension is to avoid issues with g's of degree 1.
    // This can occur while computing TotallyRealSubAlgebra's, for example
    A`DefiningPolynomial:=f;
    return A;
end intrinsic;

/* TESTS

    printf "### Testing Creation of Algebra:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    printf ".";
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    assert #Basis(A) eq Dimension(A);

    seq:=[x^2-5,x^2-7];
    seq:=[NumberField(f) : f in seq];
    A:=EtaleAlgebra(seq);
    printf ".";

    seq:=[x-1,x-20];
    A:=EtaleAlgebra(&*seq);
    printf ".";

    // the content of a polynomial in Z[x] is ignored: 2x^2+2 failed in NumberField (the factor 2)
    // and 4x^2+4 was refused as not squarefree
    for f in [2*x^2+2, 4*x^2+4, -6*x^2-6] do
        A:=EtaleAlgebra(f);
        assert Dimension(A) eq 2;
        assert [ DefiningPolynomial(K) : K in Components(A) ] eq [ x^2+1 ];
        assert DefiningPolynomial(A) eq f;
    end for;
    A:=EtaleAlgebra(6*(2*x+1)*(x^2+1));
    assert Dimension(A) eq 3;
    assert [ DefiningPolynomial(K) : K in Components(A) ] eq [ 2*x+1, x^2+1 ];
    // the components of a primitive polynomial are its irreducible factors over Z
    A:=EtaleAlgebra(-(2*x+1)*(x^2+1));
    assert [ DefiningPolynomial(K) : K in Components(A) ] eq [ 2*x+1, x^2+1 ];
    // a polynomial which is not squarefree is still refused, also with a content
    for f in [(x^2+1)^2, 2*(x^2+1)^2, 4*(x-1)^2] do
        test:=false;
        try
            _:=EtaleAlgebra(f);
        catch err
            test:="squarefree" in err`Object;
        end try;
        assert test;
    end for;
    // a non-zero constant polynomial gives no number field
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    test:=false;
    try
        _:=EtaleAlgebra(3+0*x);
    catch err
        test:="At least one" in Join(Split(err`Object," \n")," ");
    end try;
    assert test;
    printf ".";

    // at least one component is needed
    test:=false;
    try
        _:=EtaleAlgebra([]);
    catch err
        test:="At least one" in Join(Split(err`Object," \n")," ");
    end try;
    assert test;
    printf ".";

    // A field defined by several polynomials is replaced by its SimpleExtension. Before, it was
    // kept: IsIntegral(One(A)) failed ('IsMonic: Bad argument types'), hence MaximalOrder at
    // assertion level 2, and Magma's HasComplexConjugate and Subfields failed on it.
    K:=NumberField([x^2-2,x^2-3] : Abs);
    L:=NumberField([x^3-2,x^2+3] : Abs); // Q(2^(1/3),zeta_3): neither CM nor totally real
    M:=NumberField([x^2+1,x^2+2] : Abs); // Q(i,sqrt(-2)): a CM-field
    A:=EtaleAlgebra([K,NumberField(x^2+5),L,M]);
    assert forall{ F : F in Components(A) | IsSimple(F) };
    assert [ Degree(F) : F in Components(A) ] eq [4,2,6,4];
    assert IsIntegral(One(A));
    a:=A!<K.1,0,L.2,M.1+M.2>; // elements of the given fields are coerced into the components
    assert a^2 eq A!<2,0,-3,-3+2*M.1*M.2>;
    O:=MaximalOrder(A); // at assertion level 2: IsIntegral of its Z-basis
    assert IsIntegral(a) and a in O;
    assert not HasComplexConjugate(A); // the component L
    B:=EtaleAlgebra([M,K]);
    assert HasComplexConjugate(B) and not IsCMEtaleAlgebra(B);
    b:=B!<M.1,0>;
    assert ComplexConjugate(b) eq -b;
    F:=TotallyRealSubAlgebra(EtaleAlgebra([L]));
    assert Dimension(F) eq 1; // the largest totally real subfield of Q(2^(1/3),zeta_3) is Q
    assert #PicardGroup(EquationOrder(EtaleAlgebra([K]))) ge 1;
    printf ".";

    SetAssertions(1);
    printf " all good!";

*/
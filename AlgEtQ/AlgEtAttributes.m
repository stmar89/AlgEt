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
// Printing
//------------

///hide-all
intrinsic Print(A::AlgEtQ)
{Prints the defining polynomial or the components defining A.}
    if assigned A`DefiningPolynomial then
        f:=DefiningPolynomial(A);
        printf "Etale Algebra over (%o) defined by %o", FieldOfFractions(CoefficientRing(f)),f;
    else
        printf "Etale Algebra product of %o", Components(A);
    end if;
end intrinsic;
///hide-none

//------------
// Access attributes
//------------

///## Attributes

///### Components, equality testing and defining polynomial
/// Two étale algebras are equal if and only if they are the same object: two algebras created separately, even from the same number fields, are different, and their elements cannot be coerced into each other.

/// Returns the number fields of which $A$ is a product, together with embeddings and projections.
intrinsic Components(A::AlgEtQ) -> SeqEnum,SeqEnum,SeqEnum
{Returns the sequence of number fields of which A is a product, together with embeddings and projections.}
    return Explode(A`Components);
end intrinsic;

/// Two étale algebras are equal if and only if they are the same object.
intrinsic 'eq'(A1::AlgEtQ,A2::AlgEtQ) -> BoolElt
{Two étale algebras are equal if and only if they are the same object.}
   // Elements, orders, ideals and the data cached on an algebra (for example its known orders and
   // its maximal order) belong to one algebra object: two different objects built from the same
   // number fields are different algebras, and their elements cannot be coerced into each other.
   // This is also a pointer comparison, while comparing the components, the embeddings and the
   // projections was costly (and the embeddings and projections are new maps for each algebra, so
   // two different objects were never equal anyway).
   return IsIdentical(A1,A2);
end intrinsic;

/// Returns the defining polynomial of $A$: the polynomial given to `EtaleAlgebra`, or, if $A$ was created from number fields with distinct defining polynomials, their product.
intrinsic DefiningPolynomial(A::AlgEtQ) -> RngUPolElt
{Returns the defining polynomial of A: the polynomial given to EtaleAlgebra, or, if A was created from number fields with distinct defining polynomials, their product.}
    if not assigned A`DefiningPolynomial then
        polys:=[DefiningPolynomial(L) : L in Components(A)];
        require #polys eq #Seqset(polys) : "The number fields defining A must be distinct.";
        A`DefiningPolynomial:=&*(polys);
    end if;
    return A`DefiningPolynomial;
end intrinsic;

///### Base field and prime field

/// Returns whether the components of $A$ all have the same base field.
intrinsic HasBaseField(A::AlgEtQ) -> BoolElt
{Returns whether the components of A all have the same base field.}
    if not assigned A`HasBaseField then
        nf:=Components(A);
        F:=BaseRing(nf[1]);
        A`HasBaseField:=forall{ E : E in nf[2..#nf] | BaseRing(E) eq F };
        if A`HasBaseField then
            diag:=map< F->A | x:-> A!<nf[i]!x : i in [1..#nf]> >;
            A`BaseField:=<F,diag>;
        end if;
    end if;
    return A`HasBaseField;
end intrinsic;

/// Returns the common base field of the components of $A$, if it exists, together with the diagonal embedding.
intrinsic BaseField(A::AlgEtQ) -> FldRat,Map
{Returns the common base field of the components of the étale algebra, if it exists, together with the diagonal embedding.}
    if not assigned A`BaseField then
        require HasBaseField(A) : "The number fields must all be defined over the same base ring/field.";
        // if HasBaseField is true, then it is assigned
    end if;
    return Explode(A`BaseField);
end intrinsic;

/// Returns the prime field of the étale algebra.
intrinsic PrimeField(A::AlgEtQ) -> FldRat
{Returns the prime field of the étale algebra.}
    if not assigned A`PrimeField then
        nf:=Components(A);
        F:=PrimeField(nf[1]); //this should always be Rationals()
        A`PrimeField:=F;
    end if;
    return A`PrimeField;
end intrinsic;

///### Dimension

/// Returns the dimension of $A$ over the base field, which in this case is $\mathbb{Q}$.
intrinsic Dimension(A::AlgEtQ)->RngIntElt
{Returns the dimension of A over the base field, which in this case is the rational field.}
    if not assigned A`Dimension then
        nf:=Components(A);
        require HasBaseField(A) : "The number fields of A must all be defined over the same base ring.";
        A`Dimension:=&+[Degree(E) : E in nf];
    end if;
    return A`Dimension;
end intrinsic;

/// Returns the dimension of $A$ over the prime field.
intrinsic AbsoluteDimension(A::AlgEtQ)->RngIntElt
{Returns the dimension of A over the prime field, which in this case is the rational field.}
    if not assigned A`AbsoluteDimension then
        A`AbsoluteDimension:=&+[AbsoluteDegree(E) : E in Components(A)];
    end if;
    return A`AbsoluteDimension;
end intrinsic;

/* TESTS

    printf "### Testing Attributes and Equality:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    B:=EtaleAlgebra(f);
    assert not A eq B;
    assert A ne B;
    assert A eq A;
    assert A cmpeq A;
    assert not A cmpeq B;
    // two algebras built from the same number fields are different algebras too
    K1:=NumberField(x^2+5); K2:=NumberField(x^3-2);
    A:=EtaleAlgebra([K1,K2]);
    B:=EtaleAlgebra([K1,K2]);
    assert Components(A) eq Components(B) and A ne B and not IsCoercible(A,B!<K1.1,K2.1>);
    SetAssertions(1);
    printf " all good!";

*/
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

declare verbose AlgEtQElt, 3;

declare attributes AlgEtQElt : Algebra, // AlgEtQ
                              AbsoluteCoordinates,
                              Components, // Tup
                              HashValue; // RngIntElt, the integer returned by Hash (as for orders
                                         // and ideals)

declare attributes AlgEtQ : Basis,
                           AbsoluteBasis,
                           PrimitiveElement,
                           PowerBasis,
                           OrthogonalIdempotents,
                           Idempotents;

///hide-all
intrinsic Print(x::AlgEtQElt)
{Print the components of the element.}
    printf "%o", Components(x);
end intrinsic;
///hide-none


///# Elements of étale algebras over $\mathbb{Q}$
/// An element $x$ of an étale algebra $A$ over $\mathbb{Q}$ with components $K_1,\ldots,K_n$ is stored as a tuple of elements of the number fields. Such a tuple is referred to as the `components` of the element.
/// Note that $x$ is a `unit` of $A$, that is, an invertible element, if all its components are non-zero. Otherwise, it is a `zero-divisor` of $A$.
/// Elements of étale algebras of type `AlgEtQ` have type `AlgEtQElt`.

///## Creation

function CreateAlgEtQElt(A,comp)
// given an AlgEtQ A and a Tup comp containing the components in the number fields of A, returns the
// corresponding element
    x1:=New(AlgEtQElt);
    x1`Algebra:=A;
    x1`Components:=comp;
    return x1;
end function;

///hide-all
intrinsic IsCoercible(A::AlgEtQ, x::.) -> BoolElt, .
{Return whether the element is coercible into A and, if so, the result of the coercion.}
    if Parent(x) cmpeq A then
        return true,x;
    elif Type(x) in {List,Tup,SeqEnum} then
        if #x ne #Components(A) then
            return false,"";
        end if;
        comp:=<>;
        for i in [1..#x] do
            t,xi:=IsCoercible(Components(A)[i],x[i]);
            if not t then
                return false,""; // early exit if not coercible
            else
                Append(~comp,xi);
            end if;
        end for;
        // now we know the elt is coercible in A
        x1:=CreateAlgEtQElt(A,comp);
        return true,x1;
    elif Type(x) eq RngIntElt or Type(x) eq FldRatElt then
        nf:=Components(A);
        comp:=<nf[i]!x : i in [1..#nf]>; //diagonal embedding
        x1:=CreateAlgEtQElt(A,comp);
        return true,x1;
    else
        return false,"";
    end if;
end intrinsic;
///hide-none

/// Let $A$ be an étale algebra over $\mathbb{Q}$ with components $K_1,\ldots,K_n$.
/// Elements of $A$ are created using the operator `!` by giving either
/// - a sequence, a tuple, or a list containing $n$ elements $x_1,\ldots,x_n$ with each $x_i$ coercible in $K_i$, or
/// - an integer or a rational number.
intrinsic '!'(A::AlgEtQ, x::.) -> AlgEtQElt
{Coerce x into A.}
    bool,x:=IsCoercible(A,x);
    require bool : "The element must be coercible into the algebra.";
    return x;
end intrinsic;

///## Attributes

intrinsic Parent(x::AlgEtQElt) -> AlgEtQ
{Returns the algebra to which the element belongs.}
  return x`Algebra;
end intrinsic;

///ditto
intrinsic Algebra(x::AlgEtQElt) -> AlgEtQ
{ " } // "
  return Parent(x);
end intrinsic;

intrinsic Components(x::AlgEtQElt) -> Tup
{Returns the components of the element.}
  return x`Components;
end intrinsic;

///## Basis and coordinates

intrinsic Basis(A::AlgEtQ) -> SeqEnum
{Returns a basis of the algebra over the base field.}
    if not assigned A`Basis then
        nf,embs:=Components(A);
        require HasBaseField(A) : "The number fields must have a common base field.";
        cc:= &cat[ [embs[i](b) : b in Basis(nf[i])] : i in [1..#nf]];
        A`Basis := [ A ! c : c in cc ];
    end if;
    return A`Basis;
end intrinsic;

intrinsic AbsoluteBasis(A::AlgEtQ) -> SeqEnum
{Returns a basis of the algebra over the prime field.}
    if not assigned A`AbsoluteBasis then
        nf,embs:=Components(A);
        cc:= &cat[ [embs[i](b) : b in AbsoluteBasis(nf[i])] : i in [1..#nf]];
        A`AbsoluteBasis := [ A ! c : c in cc ];
    end if;
    return A`AbsoluteBasis;
end intrinsic;

/// Returns the $i$-th element of the absolute basis.
intrinsic '.'(A::AlgEtQ,i::RngIntElt)->AlgEtQElt
{Returns the i-th element of the absolute basis.}
    return AbsoluteBasis(A)[i];
end intrinsic;

intrinsic AbsoluteCoordinates(x::AlgEtQElt) -> SeqEnum
{Given an element, returns the coordinates relative to the absolute basis of the algebra, which are elements of the prime rational field.}
    if not assigned x`AbsoluteCoordinates then
        // The components are elements of absolute number fields, for which
        // Eltseq and Flat return the same rational coordinates. We use Eltseq
        // because Flat leaks a small amount of memory on each call, which adds
        // up over the many AbsoluteCoordinates calls done while building orders.
        x`AbsoluteCoordinates:=&cat[ Eltseq(c) : c in Components(x) ];
    end if;
    return x`AbsoluteCoordinates;
end intrinsic;

intrinsic AbsoluteCoordinates(seq::SeqEnum[AlgEtQElt]) -> SeqEnum
{Given a sequence of elements, returns the coordinates relative to the absolute basis of the algebra, which are elements of the prime rational field.}
    return [ AbsoluteCoordinates(x) : x in seq ];
end intrinsic;

intrinsic AbsoluteCoordinates(x::AlgEtQElt , basis::SeqEnum[AlgEtQElt]) -> SeqEnum
{Given an element and a basis over the prime field, returns the coordinates of the element with respect to the given basis.}
    return AbsoluteCoordinates([x],basis)[1];
end intrinsic;

intrinsic AbsoluteCoordinates(seq::SeqEnum[AlgEtQElt] , basis::SeqEnum[AlgEtQElt]) -> SeqEnum
{Given a sequence of elements and a basis over the prime field, returns a sequence whose entries are the coordinates with respect to the given basis.}
    // seq or basis might be empty: the algebra is taken from the first one which is not (an empty
    // basis is never a basis)
    require #seq gt 0 or #basis gt 0 : "The elements given must form a basis.";
    A:=#seq gt 0 select Algebra(seq[1]) else Algebra(basis[1]);
    require forall{ b : b in basis | Algebra(b) cmpeq A } : "The basis must be in the algebra of the elements.";
    // the size before the matrix, since Matrix fails on an empty sequence
    require #basis eq AbsoluteDimension(A) : "The elements given must form a basis.";
    Mbasis:=Matrix([ AbsoluteCoordinates(b) : b in basis ]);
    require Determinant(Mbasis) ne 0 : "The elements given must form a basis.";
    if #seq eq 0 then
        return []; // as AbsoluteCoordinates(seq); Matrix below fails on an empty sequence
    end if;
    // one inversion for the whole sequence, instead of one system per element
    Mseq:=Matrix([ AbsoluteCoordinates(b) : b in seq ]);
    Mcoeff:=Mseq*Mbasis^-1;
    out:=[ Eltseq(r) : r in Rows(Mcoeff) ];
    vprintf AlgEtQElt,3 : "Mbasis=\n%o\nMseq=\n%o\nMcoeff=\n%o\nout=\n%o\n",Mbasis,Mseq,Mcoeff,out;
    assert2 forall{i : i in [1..#seq] | seq[i] eq &+[out[i][j]*basis[j] : j in [1..#basis]]};
    return out;
end intrinsic;

/// Returns the matrix of the multiplication by the element with respect to the absolute basis of the algebra: its $i$-th row contains the absolute coordinates of $x$ times the $i$-th element of the absolute basis. It is block diagonal, with blocks the representation matrices of the components of $x$.
intrinsic RepresentationMatrix(x::AlgEtQElt) -> AlgMatElt
{Returns the matrix of the multiplication by the element with respect to the absolute basis of the algebra: its i-th row contains the absolute coordinates of x times the i-th element of the absolute basis. It is block diagonal, with blocks the representation matrices of the components of x.}
    return AbsoluteRepresentationMatrix(x);
end intrinsic;

///ditto
intrinsic AbsoluteRepresentationMatrix(x::AlgEtQElt) -> AlgMatElt
{ " } // "
    // The absolute basis of the algebra is the concatenation of the bases of the components, which
    // are absolute number fields. DiagonalJoin accepts a sequence of matrices only if they have the
    // same size (otherwise they have no common universe), so we join the blocks one at a time.
    comps:=Components(x);
    M:=RepresentationMatrix(comps[1]);
    for i in [2..#comps] do
        M:=DiagonalJoin(M,RepresentationMatrix(comps[i]));
    end for;
    return M;
end intrinsic;

///## Special elements

intrinsic One(A::AlgEtQ) -> AlgEtQElt
{The multiplicative neutral element.}
    return A![1 : i in [1..#Components(A)]];
end intrinsic;

intrinsic Zero(A::AlgEtQ) -> AlgEtQElt
{The additive neutral element.}
    return A![0 : i in [1..#Components(A)]];
end intrinsic;

intrinsic Idempotents(A::AlgEtQ) -> SeqEnum
{Returns the idempotents of the étale algebra.}
    if not assigned A`Idempotents then
        ortid:=Seqset(OrthogonalIdempotents(A));
        ss:=Subsets(ortid);
        id:=[ Zero(A) + &+(Setseq(S)) : S in ss ];
        assert One(A) in id;
        A`Idempotents := id;
    end if;
    return A`Idempotents;
end intrinsic;

intrinsic OrthogonalIdempotents(A::AlgEtQ) -> SeqEnum
{Returns the orthogonal idempotent elements of the étale algebra, which are the unit elements of the components.}
    if not assigned A`OrthogonalIdempotents then
        nf,embs:=Components(A);
        A`OrthogonalIdempotents := [embs[i](One(nf[i])) : i in [1..#nf]];
    end if;
    return A`OrthogonalIdempotents;
end intrinsic;

///## Primitive element
/// Given an étale algebra $A$ over $\mathbb{Q}$ there exists an element $a\in A$ such that $A = \mathbb{Q}[a]$, that is, every element can be written as a polynomial with rational coefficients in $a$. Such an element is called a `primitive element` of $A$. It is characterized by having a minimal polynomial whose degree equals the absolute dimension of $A$.
/// The intrinsic `PrimitiveElement` produces such an element of the étale algebra $A$ using a deterministic procedure which we now describe:
/// Let $N$ be the number of components of $A$, each one having primitive element $a_i$. Set $b_1$ = $a_1$. For $i=2,\ldots,N$, set $b_i = a_i+j$ where $j$ is the smallest non-negative integer such that the minimal polynomial of $a_i+j$ is not in the set of minimal polynomials of the elements $b_1,\ldots,b_{i-1}$. The output is the element of $A$ whose components are $b_1,...,b_N$. In particular, if $A$ is a product of number fields with different defining polynomials, then the output is the element of $A$ whose components are the primitive elements of the components.

/// Returns a primitive element of the étale algebra $A$, that is, an element of $A$ whose minimal polynomial over $\mathbb{Q}$ has degree equal to the dimension of $A$ over $\mathbb{Q}$. The output is deterministically computed using the following procedure. Let $N$ be the number of components of $A$, each one having primitive element $a_i$. Set $b_1 = a_1$. For $i=2,\ldots,N$, set $b_i = a_i+j$ where $j$ is the smallest non-negative integer such that the minimal polynomial of $a_i+j$ is not in the set of minimal polynomials of the elements $b_1,\ldots,b_{i-1}$. The output is the element of $A$ whose components are $b_1,\ldots,b_N$. In particular, if $A$ is a product of number fields with different defining polynomials, then the output is the element of $A$ whose components are the primitive elements of the components.
intrinsic PrimitiveElement(A::AlgEtQ) -> AlgEtQElt
{Returns a primitive element of the étale algebra A, that is, an element of A whose minimal polynomial over Q has degree equal to the dimension of A over Q. The output is deterministically computed using the following procedure. Let N be the number of components of A, each one having primitive element a_i. Set b_1 = a_1. For i=2,..,N, set b_i = a_i+j where j is the smallest non-negative integer such that the minimal polynomial of a_i+j is not in the set of minimal polynomials of the elements b_1,...,b_(i-1). The output is the element of A whose components are b_1,...,b_N. In particular, if A is a product of number fields with different defining polynomials, then the output is the element of A whose components are the primitive elements of the components.}
    if not assigned A`PrimitiveElement then
        nf:=Components(A);
        // the minimal polynomials over Q, monic: DefiningPolynomial(nf[1]) need not be monic
        ms:={AbsoluteMinimalPolynomial(PrimitiveElement(nf[1]))};
        bs:=<PrimitiveElement(nf[1])>;
        for i in [2..#nf] do
            ai:=PrimitiveElement(nf[i]);
            j:=0;
            bi:=ai+j;
            mi:=AbsoluteMinimalPolynomial(bi);
            while mi in ms do
                j+:=1;
                bi:=ai+j;
                mi:=AbsoluteMinimalPolynomial(bi);
            end while;
            Append(~bs,bi);
            Include(~ms,mi);
        end for;
        prim_elt:=CreateAlgEtQElt(A,bs);
        A`PrimitiveElement:=prim_elt;
        assert Degree(MinimalPolynomial(prim_elt)) eq AbsoluteDimension(A); // once per algebra
    end if;
    return A`PrimitiveElement;
end intrinsic;

intrinsic PowerBasis(A::AlgEtQ) -> SeqEnum[AlgEtQElt]
{Returns the basis consisting of powers of the element stored as the primitive element.}
    if not assigned A`PowerBasis then
        a:=PrimitiveElement(A);
        pow_a:=[ i gt 1 select Self(i-1)*a else One(A) : i in [1..Dimension(A)]];
        //Self makes it much more efficient
        A`PowerBasis:=pow_a;
    end if;
    return A`PowerBasis;
end intrinsic;

///## Units and zero divisors

intrinsic IsUnit(x::AlgEtQElt) -> BoolElt
{Returns whether the element is a unit.}
    return forall{ c : c in Components(x) | c ne 0};
end intrinsic;

intrinsic IsZeroDivisor(x::AlgEtQElt) -> BoolElt
{Returns whether the element is a zero-divisor.}
    return not IsUnit(x);
end intrinsic;

///## Random elements

/// Returns a random element of the étale algebra $A$: the quotient of two random elements whose absolute coordinates are integers bounded in absolute value by the positive integer `bd`, the denominator being a unit. The absolute coordinates of the output are not bounded by `bd` in general.
intrinsic Random(A::AlgEtQ , bd::RngIntElt) -> AlgEtQElt
{Returns a random element of the étale algebra A: the quotient of two random elements whose absolute coordinates are integers bounded in absolute value by the positive integer bd, the denominator being a unit. The absolute coordinates of the output are not bounded by bd in general.}
    require bd gt 0 : "The bound must be a positive integer.";
    abs:=AbsoluteBasis(A);
    coeff:=[ Random(-bd,bd) : i in [1..#abs] ];
    num:=&+[abs[i]*coeff[i] : i in [1..#abs]];
    repeat
        coeff:=[ Random(-bd,bd) : i in [1..#abs] ];
        den:=&+[abs[i]*coeff[i] : i in [1..#abs]];
    until IsUnit(den);
    return num/den;
end intrinsic;

///ditto
intrinsic Random(A::AlgEtQ : bd:=3) -> AlgEtQElt
{ " } // "
    return Random(A,bd);
end intrinsic;

/// Returns a random unit of the étale algebra $A$: the quotient of two units which are combinations of the powers $1,a,\ldots,a^{n-1}$ of the primitive element $a$ of $A$ ($n$ the dimension of $A$) with integer coefficients bounded in absolute value by the positive integer `bd` (default 3 for the vararg). The coefficients of the output are not bounded by `bd` in general.
intrinsic RandomUnit(A::AlgEtQ , bd::RngIntElt) -> AlgEtQElt
{Returns a random unit of the étale algebra A: the quotient of two units which are combinations of the powers 1,a,...,a^(n-1) of the primitive element a of A (n the dimension of A) with integer coefficients bounded in absolute value by the positive integer bd (default 3 for the vararg). The coefficients of the output are not bounded by bd in general.}
    require bd gt 0 : "The bound must be a positive integer.";
    // the power basis of the primitive element (stored in A): unlike the equation orders of the
    // components, it is defined for every algebra, also when the primitive element is not
    // integral (e.g. for a component NumberField(2*x^2+1))
    pow:=PowerBasis(A);
    rnd:=function()
        return &+[ Random(-bd,bd)*b : b in pow ];
    end function;
    repeat
        num:=rnd();
        den:=rnd();
    until IsUnit(den) and IsUnit(num);
    return num/den;
end intrinsic;

///ditto
intrinsic RandomUnit(A::AlgEtQ : bd:=3) -> AlgEtQElt
{ " } // "
    return RandomUnit(A, bd);
end intrinsic;

///## Equality and operations on elements
/// Equality testing and operations are performed component-wise, that is, at the level of the components.

/// True iff $x_1$ equals $x_2$.
intrinsic 'eq'(x1::AlgEtQElt,x2::AlgEtQElt) -> BoolElt
{True iff x1 equals x2.}
    A:=Parent(x1);
    require A cmpeq Parent(x2): "The elements must belong to the same algebra.";
    return (Components(x1) eq Components(x2));
end intrinsic;

///ditto
intrinsic 'eq'(x1::RngIntElt,x2::AlgEtQElt) -> BoolElt
{ " } // "
    return (Algebra(x2)!x1) eq x2;
end intrinsic;

///ditto
intrinsic 'eq'(x1::FldRatElt,x2::AlgEtQElt) -> BoolElt
{ " } // "
    return (Algebra(x2)!x1) eq x2;
end intrinsic;

///ditto
intrinsic 'eq'(x1::AlgEtQElt,x2::RngIntElt) -> BoolElt
{ " } // "
    return x1 eq (Algebra(x1)!x2);
end intrinsic;

///ditto
intrinsic 'eq'(x1::AlgEtQElt,x2::FldRatElt) -> BoolElt
{ " } // "
    return x1 eq (Algebra(x1)!x2);
end intrinsic;

intrinsic Hash(x::AlgEtQElt) -> RngIntElt
{Returns a hash value of the element, computed from its absolute coordinates, so that equal elements have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of elements: only elements with the same hash value are compared with eq. Different elements might have the same hash value: this only costs an extra comparison.}
    if not assigned x`HashValue then
        // The universe matters, e.g. Hash([1,2]) ne Hash([1/1,2/1]), so we make sure it is
        // Rationals().
        x`HashValue:=Hash(ChangeUniverse(AbsoluteCoordinates(x),Rationals()));
    end if;
    return x`HashValue;
end intrinsic;

/// Sum of $x_1$ and $x_2$.
intrinsic '+'(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt
{Sum of x1 and x2.}
    A:=Parent(x1);
    require A cmpeq Parent(x2): "The elements must belong to the same algebra.";
    x3:=CreateAlgEtQElt(A,< Components(x1)[i] + Components(x2)[i] : i in [1..#Components(A)] >);
    return x3;
end intrinsic;

///ditto
intrinsic '+'(x1::.,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    bool,x1:=IsCoercible(Algebra(x2),x1);
    require bool : "The element x1 must be coercible into the algebra of x2.";
    return x1 + x2;
end intrinsic;

///ditto
intrinsic '+'(x1::AlgEtQElt,x2::.) -> AlgEtQElt
{ " } // "
    bool,x2:=IsCoercible(Algebra(x1),x2);
    require bool : "The element x2 must be coercible into the algebra of x1.";
    return x1 + x2;
end intrinsic;

///ditto
intrinsic '+'(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1+c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '+'(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1+c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '+'(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c+x2 : c in Components(x1)>);
end intrinsic;

///ditto
intrinsic '+'(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c+x2 : c in Components(x1)>);
end intrinsic;

/// Negation of $x$.
intrinsic '-'(x::AlgEtQElt) -> AlgEtQElt
{Negation of x.}
    A:=Parent(x);
    comp:=< - Components(x)[i] : i in [1..#Components(A)] >;
    y:=CreateAlgEtQElt(A,comp);
    return y;
end intrinsic;

/// Difference of $x_1$ and $x_2$.
intrinsic '-'(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt
{Difference of x1 and x2.}
    A:=Parent(x1);
    require A cmpeq Parent(x2): "The elements must belong to the same algebra.";
    comp:=< Components(x1)[i] - Components(x2)[i] : i in [1..#Components(A)] >;
    x3:=CreateAlgEtQElt(A,comp);
    return x3;
end intrinsic;

///ditto
intrinsic '-'(x1::.,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    bool,x1:=IsCoercible(Algebra(x2),x1);
    require bool : "The element x1 must be coercible into the algebra of x2.";
    return x1 - x2;
end intrinsic;

///ditto
intrinsic '-'(x1::AlgEtQElt,x2::.) -> AlgEtQElt
{ " } // "
    bool,x2:=IsCoercible(Algebra(x1),x2);
    require bool : "The element x2 must be coercible into the algebra of x1.";
    return x1 - x2;
end intrinsic;

///ditto
intrinsic '-'(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return Algebra(x2)! <x1-c : c in Components(x2)>;
end intrinsic;

///ditto
intrinsic '-'(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return Algebra(x2)! <x1-c : c in Components(x2)>;
end intrinsic;

///ditto
intrinsic '-'(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt
{ " } // "
    return Algebra(x1)! <c-x2 : c in Components(x1)>;
end intrinsic;

///ditto
intrinsic '-'(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt
{ " } // "
    return Algebra(x1)! <c-x2 : c in Components(x1)>;
end intrinsic;

/// Product of $x_1$ and $x_2$.
intrinsic '*'(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt
{Product of x1 and x2.}
    A:=Parent(x1);
    require A cmpeq Parent(x2): "The elements must belong to the same algebra.";
    comp:=< Components(x1)[i] * Components(x2)[i] : i in [1..#Components(A)] >;
    x3:=CreateAlgEtQElt(A,comp);
    return x3;
end intrinsic;

///ditto
intrinsic '*'(x1::.,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    bool,x1:=IsCoercible(Algebra(x2),x1);
    require bool : "The element x1 must be coercible into the algebra of x2.";
    return x1 * x2;
end intrinsic;

///ditto
intrinsic '*'(x1::AlgEtQElt,x2::.) -> AlgEtQElt
{ " } // "
    bool,x2:=IsCoercible(Algebra(x1),x2);
    require bool : "The element x2 must be coercible into the algebra of x1.";
    return x1 * x2;
end intrinsic;

///ditto
intrinsic '*'(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1*c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '*'(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1*c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '*'(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c*x2 : c in Components(x1)>);
end intrinsic;

///ditto
intrinsic '*'(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c*x2 : c in Components(x1)>);
end intrinsic;

/// Multiplicative inverse of $x$.
intrinsic Inverse(x::AlgEtQElt) -> AlgEtQElt
{Multiplicative inverse of x.}
    require IsUnit(x) : "The element must be invertible.";
    A:=Parent(x);
    comp:=< 1/(Components(x)[i]) : i in [1..#Components(A)] >;
    y:=CreateAlgEtQElt(A,comp);
    return y;
end intrinsic;

/// Given an element $x$ and an integer $n$ returns $x^n$.
intrinsic '^'(x::AlgEtQElt,n::RngIntElt) -> AlgEtQElt
{The n-th power of x.}
    A:=Algebra(x);
    if n eq 0 then
        return One(A);
    elif n gt 0 then
        comp:=< Components(x)[i]^n : i in [1..#Components(A)] >;
        y:=CreateAlgEtQElt(A,comp);
        return y;
    elif n lt 0 then
        require IsUnit(x) : "The element must be invertible.";
        comp:=< Components(x)[i]^n : i in [1..#Components(A)] >;
        y:=CreateAlgEtQElt(A,comp);
        return y;
    end if;
end intrinsic;

/// Returns the division of an element $x_1$ by the unit $x_2$.
intrinsic '/'(x1::AlgEtQElt,x2::AlgEtQElt) -> AlgEtQElt
{Division of x1 by x2.}
    A:=Parent(x1);
    require A cmpeq Parent(x2): "The elements must belong to the same algebra.";
    require IsUnit(x2) : "The denominator must be invertible.";
    comp:=< Components(x1)[i]/Components(x2)[i] : i in [1..#Components(A)] >;
    y:=CreateAlgEtQElt(A,comp);
    return y;
end intrinsic;

///ditto
intrinsic '/'(x1::.,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    bool,x1:=IsCoercible(Algebra(x2),x1);
    require bool : "The element x1 must be coercible into the algebra of x2.";
    return x1 / x2;
end intrinsic;

///ditto
intrinsic '/'(x1::AlgEtQElt,x2::.) -> AlgEtQElt
{ " } // "
    bool,x2:=IsCoercible(Algebra(x1),x2);
    require bool : "The element x2 must be coercible into the algebra of x1.";
    return x1 / x2;
end intrinsic;

///ditto
intrinsic '/'(x1::RngIntElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1/c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '/'(x1::FldRatElt,x2::AlgEtQElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x2),<x1/c : c in Components(x2)>);
end intrinsic;

///ditto
intrinsic '/'(x1::AlgEtQElt,x2::RngIntElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c/x2 : c in Components(x1)>);
end intrinsic;

///ditto
intrinsic '/'(x1::AlgEtQElt,x2::FldRatElt) -> AlgEtQElt
{ " } // "
    return CreateAlgEtQElt(Algebra(x1),<c/x2 : c in Components(x1)>);
end intrinsic;

///## Operations on sequences of elements

intrinsic '&+'(seq::SeqEnum[AlgEtQElt]) -> AlgEtQElt
{Returns the sum of the elements of the sequence.}
    if #seq eq 0 then
        out:=Zero(Universe(seq));
    elif #seq eq 1 then
        out:=seq[1];
    else
        N:=#Components(seq[1]);
        comps:=< &+[ Components(s)[i] : s in seq ] : i in [1..N] >;
        out:=Algebra(seq[1])!comps;
    end if;
    return out;
end intrinsic;

intrinsic '&*'(seq::SeqEnum[AlgEtQElt]) -> AlgEtQElt
{Returns the product of the elements of the sequence.}
    if #seq eq 0 then
        out:=One(Universe(seq));
    elif #seq eq 1 then
        out:=seq[1];
    else
        N:=#Components(seq[1]);
        comps:=< &*[ Components(s)[i] : s in seq ] : i in [1..N] >;
        out:=Algebra(seq[1])!comps;
    end if;
    return out;
end intrinsic;


// The following intrinsics do the same as &+[a[i]*b[i]:i in [1..#a]] BUT without creating #a
// elements in the sequence before summing. Essentially, they do the dot-products componentwise in
// number fields -- which is much faster -- then create a single AlgEtQElt at the end.

/// Given two sequences of $n$ elements $[a_1,\ldots,a_n]$ and $[b_1,\ldots,b_n]$ returns $\sum_{i=1}^n a_i\cdot b_i$.
intrinsic _DotProduct(a::SeqEnum[AlgEtQElt], b::SeqEnum[AlgEtQElt]) -> AlgEtQElt
{Given sequences a and b, such that #a eq #b, returns &+[a[i]*b[i] : i in [1..#a]].}
    A := Universe(a);
    require A eq Universe(b) : "The sequences must have the same universe.";
    require #a eq #b : "The sequences must have the same size.";
    if #a eq 0 then
        return Zero(A); // the empty sum: there is no bs[1] below
    end if;
    as:=[ Components(ai) : ai in a ];
    bs:=[ Components(bi) : bi in b ];
    N := #a;
    N_comp:=#bs[1];
    return A ! < &+[ as[i][c]*bs[i][c] : i in [1..N] ] : c in [1..N_comp]>;
end intrinsic;

///ditto
intrinsic _DotProduct(a::SeqEnum[RngQZElt], b::SeqEnum[AlgEtQElt]) -> AlgEtQElt
{ " } // "
    A := Universe(b);
    require #a eq #b : "The sequences must have the same size.";
    if #a eq 0 then
        return Zero(A); // the empty sum: there is no bs[1] below
    end if;
    bs := [ Components(bi) : bi in b ];
    N := #a;
    N_comp := #bs[1];
    return CreateAlgEtQElt(A,< &+[ a[i]*bs[i][c] : i in [1..N] ] : c in [1..N_comp]>);
end intrinsic;

///ditto
intrinsic _DotProduct(a::SeqEnum[AlgEtQElt], b::SeqEnum[RngQZElt]) -> AlgEtQElt
{ " } // "
    return _DotProduct(b, a);
end intrinsic;

///ditto
intrinsic DotProduct(a::SeqEnum, b::SeqEnum) -> Any
{ " } // "
    types := {ElementType(a), ElementType(b)};
    if AlgEtQElt in types and types subset {RngIntElt, FldRatElt, AlgEtQElt} then
        // Use the optimized intrinsic
        return _DotProduct(a, b);
    else
        // Fallback to the generic intrinsic
        require #a eq #b : "The sequences must have the same size.";
        // &+ of an empty sequence needs a universe, which is known (above) only for sequences of
        // elements of an étale algebra: e.g. DotProduct([],[]) is not defined
        require #a gt 0 : "The sequences must not be empty, since the universe of the result is not known.";
        return &+[a[i]*b[i] : i in [1..#a]];
    end if;
end intrinsic;




///## Minimal polynomials and integrality testing
/// Given an element $a$ of an étale algebra over $\mathbb{Q}$, the `(absolute) minimal polynomial` is the monic polynomial $f(x)$ in $\mathbb{Q}[x]$ of minimal degree such that $f(a)=0$. It is the least common multiple of the minimal polynomials of the components of $a$.
/// An element $a$ is called `integral` if its minimal polynomial is monic and has integer coefficients.
/// Relative versions of the minimal polynomial are available, where one can replace the prime field $\mathbb{Q}$ with a number field $F$ that needs to be contained in all the components of the étale algebra.

intrinsic MinimalPolynomial(x::AlgEtQElt) -> RngUPolElt
{Returns the minimal polynomial of the element over the base field.}
    A:=Algebra(x);
    require HasBaseField(A) : "The number fields of A must all be defined over the same base ring.";
    return MinimalPolynomial(x, BaseField(A));
end intrinsic;

/// Returns the minimal polynomial of the element $x$ over the field $F$.
intrinsic MinimalPolynomial(x::AlgEtQElt, F::Fld) -> RngUPolElt
{Returns the minimal polynomial of the element x over the field F.}
    m:=LCM( [ MinimalPolynomial(c, F) : c in Components(x) ] );
    assert2 0 eq Evaluate(m,x); // m has coefficients in F: Evaluate works in the components
    return m;
end intrinsic;

intrinsic AbsoluteMinimalPolynomial(x::AlgEtQElt) -> RngUPolElt
{Returns the minimal polynomial of the element over the prime field.}
    return MinimalPolynomial(x, PrimeField(Algebra(x)));
end intrinsic;

is_integral_nf_elt:=function(c)
// Whether the element c of an absolute number field K is integral, that is, whether its
// characteristic polynomial over Q, a power of its minimal polynomial, has integer coefficients
// (Gauss's lemma). We do not call MinimalPolynomial, CharacteristicPolynomial or IsIntegral of c:
// in fields of degree at least 3 they draw random numbers at every call (IsIntegral does not when
// the maximal order of K is known), which changes the random choices made later, e.g. in
// PicardGroup; and they are slower on the elements which are not integral, for which Newton's
// identities below stop early (e.g. in Q[x]/(x^40-2x-5) they are much faster).
    K:=Parent(c);
    n:=Degree(K);
    f:=DefiningPolynomial(K);
    s:=Eltseq(c); // c=g(a), where a=K.1 is a root of f and g has the coordinates s of c
    if IsMonic(f) and forall{ q : q in Coefficients(f) | IsIntegral(q) } and
                      forall{ q : q in s | IsIntegral(q) } then
        return true; // a is integral, and so is every element of Z[a]
    end if;
    Q:=Rationals();
    P:=PolynomialRing(Q);
    f:=P!f;
    f:=f/LeadingCoefficient(f); // e.g. NumberField(2*x^2-3)
    cf:=Coefficients(f); // f = x^n + cf[n]*x^(n-1) + ... + cf[1]
    // tr[i+1] = Tr(a^i), the power sum of the roots of f, by Newton's identities:
    // Tr(a^k) = -k*cf[n-k+1] - sum_{i=1..k-1} cf[n-i+1]*Tr(a^(k-i))
    tr:=[ Q | n ];
    for k in [1..n-1] do
        Append(~tr, -k*cf[n-k+1] - &+[ Q | cf[n-i+1]*tr[k-i+1] : i in [1..k-1] ]);
    end for;
    // Tr(z(a)) = sum_i z_i*Tr(a^i), for z of degree less than n, is the coefficient of x^(n-1) in
    // z*T: one product, faster than the sum
    T:=P!Reverse(tr);
    // The coefficients of the characteristic polynomial of c are, up to sign, the elementary
    // symmetric functions e_k of its conjugates. Newton's identities give them from the power sums
    // p_k = Tr(c^k): k*e_k = sum_{i=1..k} (-1)^(i-1)*e_(k-i)*p_i. We stop at the first e_k which is
    // not an integer.
    g:=P!s;
    z:=g; // c^k = z(a)
    e:=[ Q | 1 ]; // e[k+1] = e_k
    p:=[ Q | ];
    for k in [1..n] do
        if k gt 1 then
            z:=(z*g) mod f;
        end if;
        Append(~p, Coefficient(z*T,n-1));
        ek:=&+[ (-1)^(i-1)*e[k-i+1]*p[i] : i in [1..k] ]/k;
        if not IsIntegral(ek) then
            return false;
        end if;
        Append(~e,ek);
    end for;
    return true;
end function;

intrinsic IsIntegral(x::AlgEtQElt) -> BoolElt
{Returns whether the element is integral (over the integers).}
    // x is integral if and only if each of its components is: one component at a time, without the
    // LCM of their minimal polynomials, stopping at the first component which is not integral.
    // When the maximal order O of the algebra is known, the test x in O (one product with its
    // inclusion matrix) is faster on the integral elements which are not in Z[K.1], but the first
    // test draws random numbers in large dimension (the inverse of the matrix of the Z-basis of O).
    return forall{ c : c in Components(x) | is_integral_nf_elt(c) };
end intrinsic;

/// Evaluate the polynomial $f(x)$ at the element $a$. The coefficients of $f$ are integers or rationals, or elements of a field which coerce into every component of the algebra of $a$ (e.g. of a common subfield of the components): then $f$ is evaluated in each component.
intrinsic Evaluate(f::RngUPolElt,a::AlgEtQElt) -> AlgEtQElt
{Evaluate the polynomial f at the element a. The coefficients of f are integers or rationals, or elements of a field which coerce into every component of the algebra of a (e.g. of a common subfield of the components): then f is evaluated in each component.}
    A:=Algebra(a);
    cs:=Reverse(Coefficients(f));
    if Type(CoefficientRing(f)) eq RngInt or Type(CoefficientRing(f)) eq FldRat then
        // Horner's rule in A
        out:=Zero(A);
        for c in cs do
            out:=out*a+c;
        end for;
        return out;
    end if;
    // other coefficients do not coerce into A: Horner's rule in each component
    nf:=Components(A);
    require forall{ K : K in nf | forall{ c : c in cs | IsCoercible(K,c) } } :
                    "The coefficients of the polynomial must coerce into the components of the algebra.";
    comps:=Components(a);
    out:=< >;
    for i in [1..#nf] do
        v:=nf[i]!0;
        for c in cs do
            v:=v*comps[i]+nf[i]!c;
        end for;
        Append(~out,v);
    end for;
    return A!out;
end intrinsic;

///## Trace and norm
/// Let $A$ be an étale algebra over $\mathbb{Q}$, with components $K_1,\ldots,K_n$.
/// We define the `(absolute) trace` on $A$ as the additive map $\mathrm{Tr}_{A/\mathbb{Q}}\colon A\to \mathbb{Q}$ that sends an element $a=(a_1,\ldots,a_n)\in A$ to $\sum_{i=1}^n \mathrm{Tr}_{K_i/\mathbb{Q}}(a_i)$.
/// Let $m_a$ be the matrix representing the multiplication-by-$a$ on $A$ with respect to any basis of $A$ over $\mathbb{Q}$. Then $\mathrm{Tr}_{A/\mathbb{Q}}(a)$ equals the trace of $m_a$.
///
/// We define the `(absolute) norm` on $A$ as the multiplicative map $\mathrm{N}_{A/\mathbb{Q}}\colon A \to \mathbb{Q}$ that sends a unit $a=(a_1,\ldots,a_n) \in A$ to $\prod_{i=1}^n \mathrm{N}_{K_i/\mathbb{Q}}(a_i)$ and every zero-divisor to $0$.
/// Then $\mathrm{N}_{A/\mathbb{Q}}(a)$ equals the determinant of the matrix $m_a$.

intrinsic Trace(x::AlgEtQElt) -> FldRatElt
{Returns the (absolute) trace of the element.}
    return AbsoluteTrace(x);
end intrinsic;

///ditto
intrinsic AbsoluteTrace(x::AlgEtQElt) -> FldRatElt
{ " } // "
    return &+[AbsoluteTrace(y) : y in Components(x)];
end intrinsic;

intrinsic Norm(x::AlgEtQElt) -> FldRatElt
{Returns the (absolute) norm of the element.}
    return AbsoluteNorm(x);
end intrinsic;

///ditto
intrinsic AbsoluteNorm(x::AlgEtQElt) -> FldRatElt
{ " } // "
    return &*[AbsoluteNorm(y) : y in Components(x)];
end intrinsic;

///## Example 1
/// ```
/// _<x>:=PolynomialRing(Integers());
/// f:=(x^8+16)*(x^8+81);
/// A:=EtaleAlgebra(f);
/// // We compute the `canonical` primitive element, which is the class of the variable x in A.
/// a:=PrimitiveElement(A); a;
///
/// // The algebra A has two components:
/// comps,embeddings,projections:=Components(A);
/// K1,K2:=Explode(comps);
/// // The unit element of each component corresponds to an orthogonal idempotent of A:
/// [ embeddings[1](K1!1),embeddings[2](K2!1) ] eq OrthogonalIdempotents(A);
///
/// // We conclude this example by showing the use of DotProduct, which is faster than summing the products:
/// N:=10^5;
/// elts1:=[ a+i : i in [1..N] ];
/// elts2:=[ a-i : i in [1..N] ];
/// time s1:=&+[ elts1[i]*elts2[i] : i in [1..N] ];
/// time s2:=DotProduct(elts1,elts2);
/// s1 eq s2;
/// ```

///## Example 2
/// ```
/// //We now consider the étale algebra consisting of two copies of the rational field.
/// _<x>:=PolynomialRing(Integers());
/// QQ:=NumberField(x-1:DoLinearExtension);
/// A:=EtaleAlgebra([QQ,QQ]);
/// a:=PrimitiveElement(A); a;
/// ```

/* TESTS

    printf "### Testing Elements:";
    //AttachSpec("../spec");
    SetAssertions(2);
    SetVerbose("AlgEtQElt",2);

    _<x>:=PolynomialRing(Integers());

    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    a:=PrimitiveElement(A);
    assert MinimalPolynomial(a) eq f;
    _:=A!1;
    _:=A!(1/2);
    _:=Random(A,3)+Random(A,3);
    _:=Random(A,3)-Random(A,3);
    _:=Random(A,3)*Random(A,3);
    _:=Random(A,3)/RandomUnit(A,3);
    _:=Random(A);
    assert not IsIntegral(A!1/2);
    assert IsIntegral(A!2);
    _:=A.3;

    ort:=OrthogonalIdempotents(A);
    idem:=Idempotents(A);
    assert ort subset idem;
    assert One(A) in idem;
    assert Zero(A) in idem;
    assert forall{i : i in idem | i^2 eq i};
    assert forall{i : i,j in [1..#ort] | ort[i]*ort[j] eq ort[i]*KroneckerDelta(i,j)};

    for n in [1..100] do
        a:=Random(A,3);
        coord1:=AbsoluteCoordinates([a],Basis(A));
        coord2:=AbsoluteCoordinates([a],PowerBasis(A));
        printf ".";
    end for;

    seq:=[x^2-5,x^2-7];
    seq:=[NumberField(f) : f in seq];
    A:=EtaleAlgebra(seq);
    a:=PrimitiveElement(A);
    assert MinimalPolynomial(a) eq DefiningPolynomial(A);
    _:=A!1;
    _:=A!(1/2);
    _:=A!<seq[1]!1,seq[2]!(1/2)>;
    _:=A![1,2];
    assert A!1 + A!(1/2) eq A!3/2;
    e:=A!<seq[1]!1,seq[2]!(1/2)>/A![1,2];
    assert not IsIntegral(e);
    for n in [1..100] do
        a:=Random(A,3);
        coord1:=AbsoluteCoordinates([a],Basis(A));
        coord2:=AbsoluteCoordinates([a],PowerBasis(A));
        printf ".";
    end for;

    // testing sequences
    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    seq:=[Random(A) : i in [1..10^3]];
    c0:=&+seq;
    c:=seq[1];
    for i in [2..#seq] do
        c+:=seq[i];
    end for;
    assert c eq c0;
    c0:=&*seq;
    c:=seq[1];
    for i in [2..#seq] do
        c*:=seq[i];
    end for;
    assert c eq c0;
    basis:=[Random([1..100])*b: b in AbsoluteBasis(A)];
    for c in seq do
        abs:=AbsoluteCoordinates(c);
        assert c eq DotProduct(abs,AbsoluteBasis(A));
        assert c eq DotProduct(AbsoluteCoordinates(c,basis),basis);
    end for;

    s1:=&+[seq[i]*seq[i] : i in [1..#seq]];
    s2:=DotProduct(seq,seq);
    assert s1 eq s2;
    seq0:=[Random(-10,10) : i in [1..#seq]];
    s1:=&+[seq0[i]*seq[i] : i in [1..#seq]];
    s2:=DotProduct(seq0,seq);
    s3:=&+[seq[i]*seq0[i] : i in [1..#seq]];
    s4:=DotProduct(seq,seq0);
    assert s1 eq s2 and s1 eq s3 and s1 eq s4;
    seq1:=[Random(-10,10)/Random(1,20) : i in [1..#seq]];
    s1:=&+[seq1[i]*seq[i] : i in [1..#seq]];
    s2:=DotProduct(seq1,seq);
    s3:=&+[seq[i]*seq1[i] : i in [1..#seq]];
    s4:=DotProduct(seq,seq1);
    assert s1 eq s2 and s1 eq s3 and s1 eq s4;

    //testing PrimitiveElement and PowerBasis
    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    K:=NumberField(x^8+16);
    A:=EtaleAlgebra([K,K]);
    a:=PrimitiveElement(A);
    assert Degree(MinimalPolynomial(a)) eq AbsoluteDimension(A);
    _:=PowerBasis(A);

    K:=RationalsAsNumberField();
    A:=EtaleAlgebra([K,K,K,K]);
    a:=PrimitiveElement(A);
    assert Degree(MinimalPolynomial(a)) eq AbsoluteDimension(A);
    _:=PowerBasis(A);

    //testing Hash: sets and associative arrays of elements, also when hash values collide
    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^4+16)*(x^4-x^2+4));
    nf:=Components(A);
    assert [ Degree(L) : L in nf ] eq [4,4];
    elt_from_coords:=func< s | A!< nf[1]!s[1..4], nf[2]!s[5..8] > >;
    Q:=Rationals();
    // 1. Natural collisions. We look for distinct coordinate sequences with the same hash value.
    // With the current Magma, 20000 random sequences contain around 20 of them.
    SetSeed(1);
    seqs:=Setseq({ [Q| Random(-5,5) : i in [1..8]] : j in [1..20000] });
    buckets:=AssociativeArray();
    for s in seqs do
        h:=Hash(s);
        if IsDefined(buckets,h) then Append(~buckets[h],s); else buckets[h]:=[s]; end if;
    end for;
    coll:=[ s : s in buckets[h], h in Keys(buckets) | #buckets[h] gt 1 ];
    assert #coll gt 0;
    others:=[ s : s in seqs[1..50] | not s in coll ];
    elts:=[ elt_from_coords(s) : s in coll cat others ]; // distinct elements
    assert #{ Hash(e) : e in elts } lt #elts; // some hash values collide
    assert #Setseq(Seqset(elts)) eq #elts;
    // equal elements created separately are identified
    copies:=[ A!Components(e) : e in elts ];
    assert #Seqset(elts cat copies) eq #elts;
    S:=Seqset(elts);
    assert forall{ e : e in copies | e in S };
    assert not elt_from_coords([Q| 6 : i in [1..8]]) in S;
    AA:=AssociativeArray();
    for i in [1..#elts] do AA[elts[i]]:=i; end for;
    assert #Keys(AA) eq #elts;
    assert forall{ i : i in [1..#elts] | AA[copies[i]] eq i };
    printf ".";
    // 2. Forced collisions: all the elements get the same hash value, stored in the attribute
    //   HashValue.
    elts:=[ elt_from_coords(s) : s in seqs[1..60] ]; // distinct elements
    copies:=[ A!Components(e) : e in elts ];
    for e in elts cat copies do y:=e; y`HashValue:=0; end for; // y and e are the same object
    assert #{ Hash(e) : e in elts } eq 1;
    assert #Setseq(Seqset(elts)) eq #elts;
    assert #Seqset(elts cat copies) eq #elts;
    S:=Seqset(elts);
    assert forall{ e : e in copies | e in S };
    AA:=AssociativeArray();
    for i in [1..#elts] do AA[elts[i]]:=i; end for;
    assert #Keys(AA) eq #elts;
    assert forall{ i : i in [1..#elts] | AA[copies[i]] eq i };
    printf ".";
    // 3. The hash value does not depend on how the element was created
    e:=elt_from_coords([Q| 1,2,3,4,5,6,7,8 ]);
    f:=&+[ i*AbsoluteBasis(A)[i] : i in [1..8] ];
    g:=A!<nf[1]![1,2,3,4], nf[2]![5,6,7,8]>;
    assert Hash(e) eq Hash(f) and Hash(e) eq Hash(g);
    E:=EquationOrder(A);
    I:=Ideal(E,[ A!Random(E,3) : i in [1..3] ]);
    ZBasisLLL(I); // the elements of the new ZBasis are created from their coordinates
    assert forall{ z : z in ZBasis(I) | Hash(z) eq Hash(A!Components(z)) };
    printf ".";

    // RepresentationMatrix: the i-th row contains the coordinates of x times the i-th element of
    // the absolute basis; in an algebra with components of different degrees, one of which is Q.
    A:=EtaleAlgebra([ NumberField(x^2+5), NumberField(x^3-2), NumberField(x-3 : DoLinearExtension) ]);
    s:=1;
    elts:=[]; // from a Lehmer generator
    for n in [1..20] do
        cs:=[];
        for i in [1..AbsoluteDimension(A)] do
            s:=(48271*s) mod (2^31-1);
            Append(~cs,(s mod 7)-3);
        end for;
        Append(~elts,DotProduct(cs,AbsoluteBasis(A)));
    end for;
    for n in [1..10] do
        a:=elts[2*n-1];
        b:=elts[2*n];
        Ma:=RepresentationMatrix(a);
        assert Nrows(Ma) eq 6 and Ncols(Ma) eq 6;
        assert Eltseq(Ma) eq &cat[ AbsoluteCoordinates(a*z) : z in AbsoluteBasis(A) ];
        assert Eltseq(Vector(AbsoluteCoordinates(b))*Ma) eq AbsoluteCoordinates(a*b);
        assert RepresentationMatrix(a*b) eq Ma*RepresentationMatrix(b);
        assert RepresentationMatrix(a+b) eq Ma+RepresentationMatrix(b);
        assert AbsoluteRepresentationMatrix(a) eq Ma;
    end for;
    assert IsOne(RepresentationMatrix(One(A))) and IsZero(RepresentationMatrix(Zero(A)));
    printf ".";

    // Evaluate, against the sum of the powers
    _<y>:=PolynomialRing(Rationals());
    A:=EtaleAlgebra([NumberField(x^2+5),NumberField(x^3-2)]);
    a:=A!<[1,2],[1/2,0,3]>;
    for f in [ y^5-3/2*y^2+7, y-1, 3+0*y, 0*y ] do
        c:=Coefficients(f);
        assert Evaluate(f,a) eq &+([ c[i]*a^(i-1) : i in [1..#c] ] cat [Zero(A)]);
    end for;
    assert Evaluate(MinimalPolynomial(a),a) eq Zero(A);
    printf ".";

    // PrimitiveElement with a non-monic defining polynomial, repeated
    _<x>:=PolynomialRing(Integers());
    K:=NumberField(2*x^2+1); A:=EtaleAlgebra([K,K]);
    assert Degree(MinimalPolynomial(PrimitiveElement(A))) eq 4;
    // AbsoluteCoordinates with a basis of another algebra
    failed:=false; try _:=AbsoluteCoordinates([PrimitiveElement(EtaleAlgebra(x^2+1))],AbsoluteBasis(EtaleAlgebra(x^2+2))); catch e failed:=true; end try; assert failed;
    printf ".";

    // MinimalPolynomial over a subfield F of the components, at level 2: the assert2 used to
    // evaluate m, which has coefficients in F, at the element of A
    K:=NumberField(x^4-2); F:=Subfields(K,2)[1][1];
    A:=EtaleAlgebra([K,K]); a:=PrimitiveElement(A);
    m:=MinimalPolynomial(a,F);
    assert Degree(m) eq 4 and forall{ c : c in Components(a) | IsZero(Evaluate(m,c)) };
    // Evaluate at an element of A, of a polynomial with coefficients in a common subfield of the
    // components (it failed, since they do not coerce into A); integer coefficients as before
    assert 0 eq Evaluate(m,a) and not 0 eq Evaluate(m,a+1);
    g:=Evaluate(m,a+1);
    assert forall{ i : i in [1..2] | Components(g)[i] eq Evaluate(m,Components(a+1)[i]) };
    assert Evaluate(x^2-3*x+1,a) eq a^2-3*a+1;
    // coefficients which do not coerce into the components are refused with a message
    _<z>:=PolynomialRing(CyclotomicField(7));
    failed:=false; try _:=Evaluate(z^2+CyclotomicField(7).1,a); catch e failed:="coerce" in e`Object; end try; assert failed;
    printf ".";

    // empty sequences: the empty sum is Zero(A) when a universe gives the algebra A, and it is not
    // defined otherwise (it used to fail with an index error or in &+)
    A:=EtaleAlgebra([NumberField(x^2+5),NumberField(x^3-2)]);
    for pair in [* <[A|],[A|]>, <[Integers()|],[A|]>, <[A|],[Integers()|]>, <[Rationals()|],[A|]>, <[A|],[Rationals()|]> *] do
        assert DotProduct(pair[1],pair[2]) eq Zero(A) and _DotProduct(pair[1],pair[2]) eq Zero(A);
    end for;
    for pair in [* <[],[]>, <[],[A|]>, <[A|],[]>, <[Integers()|],[Integers()|]> *] do
        failed:=false; try _:=DotProduct(pair[1],pair[2]); catch e failed:="empty" in e`Object; end try; assert failed;
    end for;
    // AbsoluteCoordinates of an empty sequence is empty, and the basis is still checked; an empty
    // basis is refused with the require (it used to fail in Matrix)
    assert AbsoluteCoordinates([A|],AbsoluteBasis(A)) eq [] and AbsoluteCoordinates([],PowerBasis(A)) eq [];
    for basis in [* [A|], [], AbsoluteBasis(A)[2..5], [ 0*b : b in AbsoluteBasis(A) ] *] do
        failed:=false; try _:=AbsoluteCoordinates([A|],basis); catch e failed:="basis" in e`Object; end try; assert failed;
        failed:=false; try _:=AbsoluteCoordinates(A.1,basis); catch e failed:="basis" in e`Object; end try; assert failed;
    end for;
    printf ".";

    // RandomUnit, a quotient of combinations of the powers of the primitive element, also when the
    // primitive element is not integral (it used Magma's EquationOrder of the components, which
    // fails when E.1 is not integral)
    _<y>:=PolynomialRing(Rationals());
    for A in [* EtaleAlgebra([NumberField(2*y^2+1),NumberField(3*y^2+1)]), EtaleAlgebra(2*x^2+1), EtaleAlgebra([NumberField(y^2+1/2),NumberField(x^3-2),NumberField(2*x-1 : DoLinearExtension)]) *] do
        assert forall{ i : i in [1..20] | IsUnit(RandomUnit(A,3)) and IsUnit(RandomUnit(A)) };
    end for;
    printf ".";

    // IsIntegral, one component at a time with Newton's identities: the same answers as the
    // definition (the minimal polynomial is monic with integer coefficients), in an algebra whose
    // maximal order is known (A) or not (B), also for defining polynomials which are not monic or
    // not integral and for components Q, with the shortcut for the elements of Z[K.1] when K.1 is
    // integral; and the random state does not change (the minimal polynomial of an element of a
    // field of degree at least 3 draws random numbers)
    by_minpoly:=func< t | IsMonic(m) and IsCoercible(PolynomialRing(Integers()),m) where m:=MinimalPolynomial(t) >;
    for f in [ (x^8+16)*(x^3-2), (2*x^2-3)*(3*x^3-2)*(2*x-1), (y^3-1/2*y+1/3)*(y-1/5)*(y^2+1/4) ] do
        A:=EtaleAlgebra(f); O:=MaximalOrder(A);
        els:=[ Random(O,3) : i in [1..20] ] cat [ Random(O,3)/2 : i in [1..20] ] cat [ PrimitiveElement(A), A!(1/2), Zero(A) ] cat OrthogonalIdempotents(A);
        B:=EtaleAlgebra(f); nfB:=Components(B);
        elsB:=[ B!< nfB[j]!Eltseq(Components(t)[j]) : j in [1..#nfB] > : t in els ];
        SetSeed(1); r:=Random(10^30);
        SetSeed(1); ans:=[ IsIntegral(t) : t in els ]; ansB:=[ IsIntegral(t) : t in elsB ]; assert Random(10^30) eq r;
        assert not assigned B`MaximalOrder;
        assert ans eq ansB and ans eq [ by_minpoly(t) : t in els ];
        assert exists{ a : a in ans | a } and exists{ a : a in ans | not a };
    end for;
    printf ".";

    // Trace is additive and Norm is multiplicative
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    for i in [1..100] do
        a:=Random(A);
        b:=Random(A);
        assert Trace(a)+Trace(b) eq Trace(a+b);
        assert Norm(a)*Norm(b) eq Norm(a*b);
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/

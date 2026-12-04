/* vim: set syntax=magma :*/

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

/*
    Write the étale algebra as K=K1x...xKn with each Ki a number field.
    Then each sxr matrix M with entries in K is a 'vector' of matrices (M1,...,Mn) where 
    each Mi is a sxr matrix with entries in Ki. 
    Operations are then performed component-wise.
*/

declare verbose AlgEtQMtrx, 3;

declare type AlgEtQMtrx;

declare attributes AlgEtQMtrx : 
                               Universe, // AlgEtQ
                               NumberOfRows,
                               NumberOfColumns,
                               Components,
                               Entries, // SeqEnum[SeqEnum[AlgEtQElt]]
                               HashValue; // the integer returned by Hash
                               // MinimalPolynomial does not work well if there are zero-divisors.
                               // CharacteristicPolynomial requires polynomials over AlgEtQ, not
                               // implemented.

//------------
// Printing 
//------------

intrinsic Print(x::AlgEtQMtrx)
{Prints the matrix.}
    Q:=Entries(x);
    Q:=[ [ &cat(Split(Sprint(e)," ")) : e in seq ] : seq in Q ];
    max:=Max([ #s : s in Flat(Q) ]);
    out:="";
    for row in Q do
        out cat:="[";
        for e in row do
             out cat:=&cat([""] cat [ " " : i in [1..max-#e]]) cat e cat " ";
        end for;
        Prune(~out); // remove last space
        out cat:="]\n";
    end for;
    Prune(~out); // remove the last \n
    printf "%o",out;
end intrinsic;

//------------
// Access attributes
//------------

/// Returns the étale algebra to which the entries of the matrix belong.
intrinsic Universe(x::AlgEtQMtrx) -> AlgEtQ
{Returns the étale algebra to which the entries of the matrix belong.}
  return x`Universe;
end intrinsic;

/// Returns the number of rows of the matrix.
intrinsic NumberOfRows(x::AlgEtQMtrx) -> RngIntElt
{Returns the number of rows of the matrix.}
  return x`NumberOfRows;
end intrinsic;

/// Returns the number of columns of the matrix.
intrinsic NumberOfColumns(x::AlgEtQMtrx) -> RngIntElt
{Returns the number of columns of the matrix.}
  return x`NumberOfColumns;
end intrinsic;

/// Returns the tuple of components of x. If x is defined over K=K1x...xKn with each Ki a number field, the ith component is a matrix over Ki.
intrinsic Components(x::AlgEtQMtrx) -> Tup
{Returns the tuple of components of x. If x is defined over K=K1x...xKn with each Ki a number field, the ith component is a matrix over Ki.}
    if not assigned x`Components then
        assert assigned x`Entries and assigned x`Universe;
        entries:=Entries(x);
        n:=#Components(Universe(x));
        Q:=[ Components(e) : e in Flat(entries)];
        Q:=< [ e[i] : e in Q ] : i in [1..n] >;
        Q:=< Matrix(#entries,#entries[1],Q[i]) : i in [1..n] >;
        x`Components:=Q;
    end if;
    return x`Components;
end intrinsic;

/// Returns a sequence of sequences containing the entries of the matrix.
intrinsic Entries(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]
{Returns a sequence of sequences containing the entries of the matrix.}
    if not assigned x`Entries then
        assert assigned x`Components and assigned x`Universe;
        comp:=Components(x);
        A:=Universe(x);
        x`Entries:=[ [A!<c[i,j]:c in comp> : j in [1..NumberOfColumns(comp[1])]] : i in [1..NumberOfRows(comp[1])] ];
    end if;
    return x`Entries;
end intrinsic;

//------------
// Creation
//------------

/// Given a sequence of s sequences of r elements of an étale algebra, it returns the corresponding sxr matrix.
intrinsic Matrix(entries::SeqEnum[SeqEnum[AlgEtQElt]]) -> AlgEtQMtrx
{Given a sequence of s sequences of r elements of an étale algebra, it returns the corresponding sxr matrix.}
    require #entries gt 0 : "The sequence of entries must be non-empty.";
    require forall{ s : s in entries | #s eq #entries[1] }: "Each sequence in entries must have the same length.";
    A:=Algebra(entries[1,1]);
    x:=New(AlgEtQMtrx);
    x`Universe:=A;
    x`NumberOfRows:=#entries;
    x`NumberOfColumns:=#entries[1];
    x`Entries:=entries;
    return x;
end intrinsic;

/// Given a sequence of sxr elements of an étale algebra, it returns the corresponding sxr matrix.
intrinsic Matrix(s::RngIntElt, r::RngIntElt, Q::SeqEnum[AlgEtQElt]) -> AlgEtQMtrx
{Given a sequence of sxr elements of an étale algebra, it returns the corresponding sxr matrix.}
    require s*r eq #Q: "The number of entries of Q must be s*r.";
    Q:=Partition(Q,r);
    assert #Q eq s;
    return Matrix(Q);
end intrinsic;

CreateMtrxFromComponents:=function(A,comp)
// as internal, since giving a Tup an input signature will probably create problems
// A is the algebra and comp the Components
    s:=NumberOfRows(comp[1]);
    r:=NumberOfColumns(comp[1]);
    assert forall{ c : c in comp | NumberOfRows(c) eq s and NumberOfColumns(c) eq r };
    assert Type(A) eq AlgEtQ;
    x:=New(AlgEtQMtrx);
    x`Universe:=A;
    x`NumberOfRows:=s;
    x`NumberOfColumns:=r;
    x`Components:=comp;
    return x;
end function;

/// Given a sequence of elements of an étale algebra, it returns the corresponding diagonal matrix.
intrinsic DiagonalMatrix(Q::SeqEnum[AlgEtQElt]) -> AlgEtQMtrx
{Given a sequence of elements of an étale algebra, it returns the corresponding diagonal matrix.}
    A:=Algebra(Q[1]);
    n:=#Components(A);
    diags:=< [ Components(d)[i] : d in Q ] : i in [1..n] >;
    comp:=< DiagonalMatrix(diags[i]) : i in [1..n] >;
    return CreateMtrxFromComponents(A,comp);
end intrinsic;

//------------
// Access, Rows, Columns, Transpose
//------------

/// Returns the sequence of rows.
intrinsic Rows(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]
{Returns the sequence of rows.}
    return Entries(x);
end intrinsic;

/// Returns the sequence of columns.
intrinsic Columns(x::AlgEtQMtrx) -> SeqEnum[SeqEnum[AlgEtQElt]]
{Returns the sequence of columns.}
    en:=Entries(x);
    en:=[ [ en[i,j] : i in [1..NumberOfRows(x)] ] : j in [1..NumberOfColumns(x)] ]; 
    return en;
end intrinsic;

/// Returns the transpose matrix.
intrinsic Transpose(x::AlgEtQMtrx) -> AlgEtQMtrx
{Returns the transpose matrix.}
    return Matrix(Columns(x));
end intrinsic;

/// Returns whether the matrix is a square matrix.
intrinsic IsSquareMatrix(x::AlgEtQMtrx) -> BoolElt
{Returns whether the matrix is a square matrix.}
  return NumberOfRows(x) eq NumberOfColumns(x);
end intrinsic;

//------------
// Basic and Random elements
//------------

/// Returns the scalar matrix s*I where I is the nxn identity matrix.
intrinsic ScalarMatrix(n::RngIntElt,s::AlgEtQElt) -> AlgEtQMtrx
{Returns the scalar matrix s*I where I is the nxn identity matrix.}
    Q:=[ s : i in [1..n] ];
    return DiagonalMatrix(Q);
end intrinsic;

/// Returns the nxn identity matrix over the étale algebra A.
intrinsic IdentityMatrix(A::AlgEtQ, n::RngIntElt) -> AlgEtQMtrx
{Returns the nxn identity matrix over the étale algebra A.}
    u:=One(A);
    return ScalarMatrix(n,u);
end intrinsic;

/// Returns the nxn zero matrix over the étale algebra A.
intrinsic ZeroMatrix(A::AlgEtQ, n::RngIntElt) -> AlgEtQMtrx
{Returns the nxn zero matrix over the étale algebra A.}
    u:=Zero(A);
    return ScalarMatrix(n,u);
end intrinsic;

/// Returns a random sxr matrix over the étale algebra A, with coefficients bounded by the VarArg bd.
intrinsic RandomMatrix(A::AlgEtQ, s::RngIntElt, r::RngIntElt : bd:=3) -> AlgEtQMtrx
{Returns a random sxr matrix over the étale algebra A, with coefficients bounded by the VarArg bd.}
    Q:=[ [ Random(A,bd) : j in [1..r] ] : i in [1..s] ];
    return Matrix(Q);
end intrinsic;

/// Returns a random square nxn matrix over the étale algebra A, with coefficients bounded by the VarArg bd.
intrinsic RandomMatrix(A::AlgEtQ, n::RngIntElt : bd:=3) -> AlgEtQMtrx
{Returns a random square nxn matrix over the étale algebra A, with coefficients bounded by the VarArg bd.}
    return RandomMatrix(A,n,n : bd:=bd);
end intrinsic;

//------------
// IsInvertible, Rank, Trace and Determinant
//------------
/// Returns whether the matrix is invertible and, if so, it returns also the inverse.
intrinsic IsInvertible(x::AlgEtQMtrx) -> BoolElt,AlgEtQMtrx
{Returns whether the matrix is invertible and, if so, it returns also the inverse.}
    if not IsSquareMatrix(x) then
        return false,_;
    end if;
    A:=Universe(x);
    x:=Components(x);
    x_inv:=<>;
    for c in x do
        test,c_inv:=IsInvertible(c);
        if not test then
            return false,_;
        else
            Append(~x_inv,c_inv);
        end if;
    end for;
    // if we exit the loop then all components are invertible
    return true,CreateMtrxFromComponents(A,x_inv);
end intrinsic;

/// The rank of x, which is defined as the minimum of the ranks of its components.
intrinsic Rank(x::AlgEtQMtrx) -> RngIntElt
{The rank of x, which is defined as the minimum of the ranks of its components.}
    m:=Min([Rank(c) : c in Components(x)]);
    return m;
end intrinsic;

/// Returns the trace of the square matrix x.
intrinsic Trace(x::AlgEtQMtrx) -> AlgEtQElt
{Returns the trace of the square matrix x.}
    A:=Universe(x);
    return A!<Trace(c) : c in Components(x)>;
end intrinsic;

/// Returns the determinant of the square matrix x.
intrinsic Determinant(x::AlgEtQMtrx) -> AlgEtQElt
{Returns the determinant of the square matrix x.}
    A:=Universe(x);
    return A!<Determinant(c) : c in Components(x)>;
end intrinsic;

//------------
// Equality and Operations
//------------

// eq 
/// Is x1=x2 ? Matrices of different sizes are not equal.
intrinsic 'eq'(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> BoolElt
{Is x1=x2 ? Matrices of different sizes are not equal.}
    A:=Universe(x1);
    require A cmpeq Universe(x2): "The matrices must be defined over the same algebra.";
    // Matrices of different sizes are different. Magma's own matrices of different sizes cannot be
    // compared (they live in different matrix spaces), but sets, indexed sets and associative
    // arrays of AlgEtQMtrx can mix sizes and compare two matrices whose hash values collide: so
    // false, not an error. Without this check, comparing the components gave "Arguments are not
    // compatible".
    if NumberOfRows(x1) ne NumberOfRows(x2) or NumberOfColumns(x1) ne NumberOfColumns(x2) then
        return false;
    end if;
    // matrix operations are only on components: it is more likely that entries are not assigned.
    if assigned x1`Components and assigned x2`Components then
        return Components(x1) eq Components(x2);
    else
        return Entries(x1) eq Entries(x2);
    end if;
end intrinsic;

/// Returns a hash value of the matrix, computed from the rational coordinates of its components, so that equal matrices have the same hash value. The value is stored in the attribute `HashValue`. Magma uses it to build sets, indexed sets and associative arrays of matrices: only matrices with the same hash value are compared with `eq`. Different matrices might have the same hash value: this only costs an extra comparison.
intrinsic Hash(x::AlgEtQMtrx) -> RngIntElt
{Returns a hash value of the matrix, computed from the rational coordinates of its components, so that equal matrices have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of matrices: only matrices with the same hash value are compared with eq. Different matrices might have the same hash value: this only costs an extra comparison.}
    if not assigned x`HashValue then
        // Components(x) is computed from the entries if needed: the value does not depend on how x
        // was created.
        coords:=[ Rationals() | NumberOfRows(x), NumberOfColumns(x) ];
        for M in Components(x) do
            for e in Eltseq(M) do
                coords cat:= ChangeUniverse(Eltseq(e),Rationals());
            end for;
        end for;
        x`HashValue:=Hash(coords);
    end if;
    return x`HashValue;
end intrinsic;

// +
// The operations on two or more matrices check the sizes first (also -, *, &+ and &* below):
// otherwise the error comes from the components, e.g. "Arguments are not compatible".
/// x1+x2.
intrinsic '+'(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1+x2.}
    A:=Universe(x1);
    require A cmpeq Universe(x2): "The matrices must be defined over the same algebra.";
    require NumberOfRows(x1) eq NumberOfRows(x2) and NumberOfColumns(x1) eq NumberOfColumns(x2) : "The matrices must have the same size.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(A,<comp1[i]+comp2[i] : i in [1..#comp1]> );
end intrinsic;

// -
/// -x1.
intrinsic '-'(x1::AlgEtQMtrx) -> AlgEtQMtrx
{-x1.}
    A:=Universe(x1);
    return CreateMtrxFromComponents(A,<-c : c in Components(x1)>);
end intrinsic;

/// x1-x2.
intrinsic '-'(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1-x2.}
    A:=Universe(x1);
    require A cmpeq Universe(x2): "The matrices must be defined over the same algebra.";
    require NumberOfRows(x1) eq NumberOfRows(x2) and NumberOfColumns(x1) eq NumberOfColumns(x2) : "The matrices must have the same size.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(A,<comp1[i]-comp2[i] : i in [1..#comp1]> );
end intrinsic;

// *
/// x1*x2.
intrinsic '*'(x1::AlgEtQMtrx,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1*x2.}
    A:=Universe(x1);
    require A cmpeq Universe(x2): "The matrices must be defined over the same algebra.";
    require NumberOfColumns(x1) eq NumberOfRows(x2) : "The number of columns of x1 must be the number of rows of x2.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(A,<comp1[i]*comp2[i] : i in [1..#comp1]> );
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::.,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1*x2.}
    bool,x1:=IsCoercible(Universe(x2),x1);
    require bool : "The factor x1 must be coercible into the algebra of x2.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(Universe(x2),<comp1[i]*comp2[i] : i in [1..#comp1]> );
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::AlgEtQMtrx,x2::.) -> AlgEtQMtrx
{x1*x2.}
    bool,x2:=IsCoercible(Universe(x1),x2);
    require bool : "The factor x2 must be coercible into the algebra of x1.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(Universe(x1),<comp1[i]*comp2[i] : i in [1..#comp1]> );
end intrinsic;

// The next two are needed: without them, a*M and M*a with a::AlgEtQElt are dispatched to the
// intrinsics '*'(x1::AlgEtQElt,x2::.) and '*'(x1::.,x2::AlgEtQElt) of Elt.m, which try to coerce
// the matrix into the algebra.
/// x1*x2.
intrinsic '*'(x1::AlgEtQElt,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1*x2.}
    bool,x1:=IsCoercible(Universe(x2),x1);
    require bool : "The factor x1 must be coercible into the algebra of x2.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(Universe(x2),<comp1[i]*comp2[i] : i in [1..#comp1]> );
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::AlgEtQMtrx,x2::AlgEtQElt) -> AlgEtQMtrx
{x1*x2.}
    bool,x2:=IsCoercible(Universe(x1),x2);
    require bool : "The factor x2 must be coercible into the algebra of x1.";
    comp1:=Components(x1);
    comp2:=Components(x2);
    return CreateMtrxFromComponents(Universe(x1),<comp1[i]*comp2[i] : i in [1..#comp1]> );
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::RngIntElt,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1*x2.}
    return CreateMtrxFromComponents(Universe(x2),<x1*c : c in Components(x2)>);
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::FldRatElt,x2::AlgEtQMtrx) -> AlgEtQMtrx
{x1*x2.}
    return CreateMtrxFromComponents(Universe(x2),<x1*c : c in Components(x2)>);
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::AlgEtQMtrx,x2::RngIntElt) -> AlgEtQMtrx
{x1*x2.}
    return CreateMtrxFromComponents(Universe(x1),<c*x2 : c in Components(x1)>);
end intrinsic;

/// x1*x2.
intrinsic '*'(x1::AlgEtQMtrx,x2::FldRatElt) -> AlgEtQMtrx
{x1*x2.}
    return CreateMtrxFromComponents(Universe(x1),<c*x2 : c in Components(x1)>);
end intrinsic;

/// x^n.
intrinsic '^'(x::AlgEtQMtrx,n::RngIntElt) -> AlgEtQMtrx
{x^n.}
    A:=Universe(x);
    require IsSquareMatrix(x) : "The matrix must be square.";
    if n eq 0 then
        return IdentityMatrix(A,NumberOfRows(x));
    elif n gt 0 then
        if n eq 1 then
            return x;
        end if;
        comp:=< Components(x)[i]^n : i in [1..#Components(A)] >;
        y:=CreateMtrxFromComponents(A,comp);
        return y;
    elif n lt 0 then
        is_inv,x:=IsInvertible(x);
        require is_inv : "The matrix must be invertible.";
        n:=-n;
        if n eq 1 then
            return x;
        end if;
        comp:=< c^n : c in Components(x) >;
        y:=CreateMtrxFromComponents(A,comp);
        return y;
    end if;
end intrinsic;

//------------
// Sums and Products of sequences
//------------

/// Given a sequence of AlgEtQMtrx returns the sum of the matrices.
intrinsic '&+'(seq::SeqEnum[AlgEtQMtrx]) -> AlgEtQMtrx
{Given a sequence of AlgEtQMtrx returns the sum of the matrices.}
    require #seq ne 0 : "The sequence must be non-empty.";
    require forall{ x : x in seq | Universe(x) cmpeq Universe(seq[1]) } : "The matrices must be defined over the same algebra.";
    require forall{ x : x in seq | NumberOfRows(x) eq NumberOfRows(seq[1]) and NumberOfColumns(x) eq NumberOfColumns(seq[1]) } : "The matrices must have the same size.";
    if #seq eq 1 then
        out:=seq[1];
    else
        N:=#Components(seq[1]);
        comps:=< &+[ Components(s)[i] : s in seq ] : i in [1..N] >;
        out:=CreateMtrxFromComponents(Universe(seq[1]),comps);
    end if;
    return out;
end intrinsic;

/// Given a sequence of AlgEtQMtrx returns the product of the matrices.
intrinsic '&*'(seq::SeqEnum[AlgEtQMtrx]) -> AlgEtQMtrx
{Given a sequence of AlgEtQMtrx returns the product of the matrices.}
    require #seq ne 0 : "The sequence must be non-empty.";
    require forall{ x : x in seq | Universe(x) cmpeq Universe(seq[1]) } : "The matrices must be defined over the same algebra.";
    require forall{ k : k in [1..#seq-1] | NumberOfColumns(seq[k]) eq NumberOfRows(seq[k+1]) } : "The number of columns of each matrix must be the number of rows of the next one.";
    if #seq eq 1 then
        out:=seq[1];
    else
        N:=#Components(seq[1]);
        // multiplied one by one: a sequence [ Components(s)[i] : s in seq ] cannot mix matrices of
        // different sizes, so &* of it failed for matrices which are not all of the same size.
        comps:=Components(seq[1]);
        for k in [2..#seq] do
            comps_k:=Components(seq[k]);
            comps:=< comps[i]*comps_k[i] : i in [1..N] >;
        end for;
        out:=CreateMtrxFromComponents(Universe(seq[1]),comps);
    end if;
    return out;
end intrinsic;

//------------
// InsertBlock
//------------

/// Returns the matrix obtained by inserting the matrix y in x at position [i,j].
intrinsic InsertBlock(x::AlgEtQMtrx,y::AlgEtQMtrx,i::RngIntElt,j::RngIntElt) -> AlgEtQMtrx
{Returns the matrix obtained by inserting the matrix y in x at position [i,j].}
    A:=Universe(x);
    require Universe(y) cmpeq A : "The matrices must be defined over the same algebra.";
    x:=Components(x);
    y:=Components(y);
    n:=#x;
    z:=<InsertBlock(x[k],y[k],i,j) : k in [1..n]>;
    return CreateMtrxFromComponents(A,z);
end intrinsic;

//------------
// Solution
//------------

/// Returns a solution V to the system V.x=y.
intrinsic Solution(x::AlgEtQMtrx,y::AlgEtQMtrx)->AlgEtQMtrx
{Returns a solution V to the system V.x=y.}
    A:=Universe(x);
    require Universe(y) cmpeq A : "The matrices must be defined over the same algebra.";
    N:=#Components(x);
    x:=Components(x);
    y:=Components(y);
    comps:=< Solution(x[i],y[i]) : i in [1..N] >;
    return CreateMtrxFromComponents(A,comps);
end intrinsic;

/* TESTS

    printf "### Testing Matrices:";
    //AttachSpec("../spec");
    //AttachSpec("../specMtrx");
    SetAssertions(2);

    _<x>:=PolynomialRing(Integers());
    f:=x^2+1;
    K<i>:=NumberField(f);
    g:=x^2+5;
    L<z>:=NumberField(g);
    A:=EtaleAlgebra([K,L]);
    S:=Matrix([ [A!<i,z>,Zero(A)],[Zero(A),A!<2*i,3*z>]]);
    M:=Matrix([ [A!<i,z>,Zero(A)],[Zero(A),A!<2*i,3*z>],[Zero(A),A!<1+i,1-z>]]);
    M;
    N:=Matrix(NumberOfRows(M),NumberOfColumns(M),Flat(Entries(M)));
    assert M eq N;
    assert Columns(M) eq Rows(Transpose(M));
    assert M + M eq M + N;
    OO:=ZeroMatrix(A,NumberOfRows(S));
    II:=IdentityMatrix(A,NumberOfRows(S));
    assert (S+II)-(S+ScalarMatrix(NumberOfColumns(S),One(A))) eq OO;
    assert S*OO eq OO*S and S*OO eq OO;
    assert S*II eq II*S and S*II eq S;
    _:=M*Transpose(M);

    R:=RandomMatrix(A,30,20);
    assert 2*R eq R*2;
    assert (-1/5)*R eq R*(1/-5);
    // multiplication by an element of the algebra, on both sides
    a:=Random(A);
    assert a*R eq R*a and a*R eq ScalarMatrix(30,a)*R and R*a eq R*ScalarMatrix(20,a);

    II:=IdentityMatrix(A,10);
    R:=RandomMatrix(A,10);
    test,Ri:=IsInvertible(R);
    assert R*Ri eq II and Ri*R eq II;
    assert R^-7 eq Ri^7;
    assert Determinant(R) eq 1/Determinant(Ri);
    assert Determinant(II) eq One(A);
    assert Determinant(OO) eq Zero(A);
    assert Trace(II) eq A!10;

    S:=Matrix([ [A!<i,z>,Zero(A)],[Zero(A),A!<2*i,0>]]);
    Rank(S);
    Determinant(S);

    assert &+[ i*R : i in [1..4] ] eq &+[1..4]*R;
    assert &*[ i*R : i in [1..4] ] eq &*[1..4]*R^4;

    // testing Hash: sets, indexed sets and associative arrays of matrices, also when the hash
    // values collide
    mats:=[]; // distinct matrices
    while #mats lt 30 do
        M:=RandomMatrix(A,3,2);
        if forall{ N : N in mats | N ne M } then
            Append(~mats,M);
        end if;
    end while;
    // the same matrices, given by their entries only and by their components only
    e_only:=[ Matrix(Entries(M)) : M in mats ];
    c_only:=[ M*IdentityMatrix(A,2) : M in mats ];
    assert forall{ M : M in e_only | not assigned M`Components };
    assert forall{ M : M in c_only | not assigned M`Entries };
    assert forall{ i : i in [1..#mats] | Hash(e_only[i]) eq Hash(mats[i]) and Hash(c_only[i]) eq Hash(mats[i]) };
    X:={@ M : M in mats @};
    assert #X eq #mats;
    assert forall{ i : i in [1..#mats] | Index(X,e_only[i]) eq i and Index(X,c_only[i]) eq i };
    assert #Seqset(mats cat e_only cat c_only) eq #mats;
    AA:=AssociativeArray();
    for i in [1..#mats] do AA[mats[i]]:=i; end for;
    assert #Keys(AA) eq #mats and forall{ i : i in [1..#mats] | AA[e_only[i]] eq i and AA[c_only[i]] eq i };
    // forced collisions: the copies get the same hash value
    for M in e_only cat c_only do y:=M; y`HashValue:=0; end for; // y and M are the same object
    assert #{ Hash(M) : M in e_only cat c_only } eq 1;
    assert #Seqset(e_only cat c_only) eq #mats;
    X:={@ M : M in e_only @};
    assert forall{ i : i in [1..#mats] | Index(X,c_only[i]) eq i };

    // matrices over different algebras are refused
    _<x>:=PolynomialRing(Integers());
    A1:=EtaleAlgebra(x^2+1); A2:=EtaleAlgebra(x^2+2);
    M1:=Matrix([[One(A1)]]); M2:=Matrix([[One(A2)]]);
    failed:=false; try _:=&+[M1,M2]; catch e failed:=true; end try; assert failed;
    failed:=false; try _:=&*[M1,M2]; catch e failed:=true; end try; assert failed;
    failed:=false; try _:=InsertBlock(M1,M2,1,1); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=Solution(M1,M2); catch e failed:=true; end try; assert failed;
    printf ".";

    // matrices of different sizes: eq is false (it crashed when both matrices had their
    // components), also in a set with colliding hash values; the operations refuse them
    M12:=Matrix(1,2,[One(A1),One(A1)]); M21:=Matrix(2,1,[One(A1),One(A1)]); // entries only
    assert M12 ne M21 and not M12 eq M21;
    C12:=M12*IdentityMatrix(A1,2); C21:=M21*IdentityMatrix(A1,1); // components only
    assert not assigned C12`Entries and not assigned C21`Entries;
    assert C12 ne C21 and not C12 eq C21 and M12 ne C21 and C12 eq M12 and C21 eq M21;
    assert Matrix([[One(A1)]]) ne C12 and C12 ne Matrix([[One(A1),One(A1)],[One(A1),One(A1)]]);
    for M in [C12,C21,M12,M21] do y:=M; y`HashValue:=0; end for; // y and M are the same object
    assert #{ C12, C21 } eq 2 and #{ C12, C21, M12, M21 } eq 2;
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    size_error:=function(e)
        msg:=Join(Split(e`Object," \n")," ");
        return "size" in msg or "number of" in msg;
    end function;
    failed:=false; try _:=M12+M21; catch e failed:=size_error(e); end try; assert failed;
    failed:=false; try _:=M12-M21; catch e failed:=size_error(e); end try; assert failed;
    failed:=false; try _:=M12*M12; catch e failed:=size_error(e); end try; assert failed;
    failed:=false; try _:=&+[M12,M21]; catch e failed:=size_error(e); end try; assert failed;
    failed:=false; try _:=&*[M12,M21,M12,M12]; catch e failed:=size_error(e); end try; assert failed;
    // products of compatible sizes (&* failed when the matrices were not all of the same size)
    assert M12*M21 eq Matrix([[A1!2]]) and &*[M21,M12,M21] eq 2*M21;
    printf ".";
    SetAssertions(1);
    printf " all good!\n"; 


*/

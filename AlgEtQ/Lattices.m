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

// Z-lattices in étale algebras over Q: the matrices and the lattices below the orders, the
// fractional ideals and the modules. This file has no intrinsics: its functions, and the lists of
// attribute names used with copy_attributes, are imported by the other files of the packages AlgEtQ
// and AlgEtQMod.
//
// Coordinates. An element of an étale algebra A is given by its coordinates in the absolute basis
// of A (see AbsoluteCoordinates), and a sequence of elements by the rational matrix whose rows are
// their coordinates (MatrixAtoQ; MatrixQtoA goes back). A full Z-lattice X in A (an order, a
// fractional ideal or a module) is given by a Z-basis, and the computations are done with integer
// matrices: if Q is the rational matrix of a Z-basis and d a positive integer such that d*Q is
// integral, X is kept as the pair d, d*Q. Any such d describes the same lattice, the one spanned by
// the rows of (1/d)*(d*Q); the smallest one, the denominator of Q, depends only on X.
//
// The Hermite normal form of a full Z-lattice L in an étale algebra, and its hash.
// Let M be the matrix of the coordinates of a Z-basis of L, d a positive integer such that d*M is
// integral, and H the (upper triangular) Hermite normal form of d*M. The rational matrix (1/d)*H
// depends only on L: not on the Z-basis, nor on d, since the HNF of c*X is c times the HNF of X for
// c>0. Orders, fractional ideals and modules are hashed with hash_from_hnf(H,d), see myHash: so the
// hash can be stored for free wherever H is computed anyway, and conversely H can be read from the
// hash with hnf_from_hash. Both use only integer operations done by Magma's built-in functions.
//
// Z-bases of lattices: orders, fractional ideals and modules.
// A Z-basis of a lattice X is stored in a record of format zbasis_fmt: the working Z-basis in
// X`ZBasis (what ZBasis returns and ZBasisLLL reduces, as in v1.0.2), and the canonical one, the
// LLL reduction of the HNF of the lattice, in X`CanonicalZBasis (see ZBasisLLLFromHNF). The fields
// hold the same basis in different forms, and each one is computed only when it is needed:
// - A: the algebra where the elements live (the universe algebra for a module);
// - seq: the elements;
// - d, M: the integer matrix M = d*MatrixAtoQ(seq), where d is the denominator of MatrixAtoQ(seq).
//   It depends only on the lattice (it is the smallest d with d*X in ZZ^n): it is the same for all
//   the Z-bases of X, and it is X`Hash[1] when the hash is known;
// - Minv: the inclusion matrix MatrixAtoQ(seq)^-1 = d*M^-1, see inclusion_matrix;
// - Zinv: the pair <e,W> of the denominator e of Minv and the integer matrix W = e*Minv, see
//   inclusion_matrix_int;
// - lll: whether the basis is LLL-reduced;
// - hnf: whether M is the HNF of d*X.
// The records are written only by the functions below and by ZBasisLLL and ZBasisLLLFromHNF:
// the forms of a basis cannot get out of step (as the inclusion matrix of an old ZBasis could, when
// it was a separate attribute).
//
// Inclusion matrices and coordinates. The coordinates of an element x with respect to the working
// Z-basis of X are the absolute coordinates of x times the inclusion matrix Minv: so x is in X if
// and only if they are integers (see all_in), one matrix product for many elements. The matrix of
// the multiplication by x on the working Z-basis is MatrixAtoQ(seq)*R*Minv, for R the matrix of x
// in the absolute basis (see representation_matrix and RepresentationMatrix).
//
// The order of the rows. The HNF of an integer matrix depends only on the lattice spanned by its
// rows, but HermiteForm draws random numbers depending on the matrix: two matrices with the same
// rows in another order give the same HNF and the same hash, and can change the random choices made
// later. This is why the functions below say in which order they put the rows of the matrices whose
// HNF they compute.

// the replacements of the working Z-basis of orders, ideals and modules, see
// replace_zbasis_if_smaller
declare verbose ZBasis, 2;

// see lll_zbasis
declare verbose ZBasisLLL, 2;

declare attributes AlgEtQ : AbsoluteBasisRepresentationMatrices; // see abs_basis_rep_matrices

import "Elt.m" : CreateAlgEtQElt;

//----------
// Matrices
//----------

crZQ:=function(M)
//given a matrix M over the Integers() changes the base ring to Rationals()
    return ChangeRing(M,Rationals());
end function;

crQZ:=function(M)
//given a matrix M over the Rationals() changes the base ring to Integers()
    return ChangeRing(M,Integers());
end function;

Columns:=function(M)
    return Rows(Transpose(M));
end function;

hnf:=function(M)
//input: a matrix over the Integers()
//output: the matrix in HNF, without the zero rows
// HermiteForm puts the zero rows at the bottom: we count them, instead of computing the rank (a
// second echelon form).
    H:=HermiteForm(M);
    r:=Nrows(H);
    while r gt 0 and IsZero(H[r]) do
        r-:=1;
    end while;
    if r lt Nrows(H) then
        H:=RowSubmatrix(H,r);
    end if;
    return H;
end function;

int_matrix:=function(Q : d:=0)
// Given a rational matrix Q, returns d and the integer matrix d*Q, where d is the denominator of Q
// (the smallest positive integer such that d*Q is integral), or the given d>0 when it is known (any
// d with d*Q integral, e.g. the denominator of a lattice read from its hash): Denominator of a
// rational matrix loops over its entries, which is slow.
    if d eq 0 then
        d:=Integers()!Denominator(Q);
    end if;
    return d,crQZ(d*Q);
end function;

gcd_with_entries:=function(d,M)
// The gcd of the integer d>0 and of the entries of the integer matrix M. If d is 1 the gcd is 1,
// and the entries are not read. Otherwise the first entry is replaced by its gcd with d, and GCD
// is called on the sequence of the entries: it combines them from the left and stops when it
// reaches 1, so each entry is combined with a divisor of d. The entries of M can be huge while d,
// a denominator, is usually small: GCD(d,GCD(Eltseq(M))) starts with the gcd of the first two
// entries, which is much more expensive for huge entries. The sequence is not copied, as
// [ d ] cat Eltseq(M) does, which costs more than the gcd when the entries are small.
    if d eq 1 then
        return 1;
    end if;
    E:=Eltseq(M);
    E[1]:=GCD(d,E[1]);
    return GCD(E);
end function;

MatrixAtoQ:=function(gens)
//input:  a sequence of elements of an AlgEtQ A
//output: a matrix over Rationals() whose coordinates are the AbsoluteCoordinates of gens
    return Matrix([AbsoluteCoordinates(g) : g in gens]);
end function;

MatrixQtoA:=function(A,P)
//given a matrix with Integer or Rational entries, returns a sequence of elements of A,
//corresponding to the rows.
// The absolute basis of A is the concatenation of the bases of the components of A (see
// AbsoluteBasis). So the j-th component of the element with absolute coordinates s is the element
// of the j-th number field whose coordinates are the j-th block of s: no arithmetic is needed.
    nf:=Components(A);
    assert Ncols(P) eq AbsoluteDimension(A);
    P:=ChangeRing(P,Rationals());
    degs:=[ Degree(K) : K in nf ];
    starts:=[ 1 + &+[ Integers() | degs[k] : k in [1..j-1] ] : j in [1..#nf] ];
    out:=[];
    for r in Rows(P) do
        s:=Eltseq(r);
        x:=CreateAlgEtQElt(A,< nf[j]!s[starts[j]..starts[j]+degs[j]-1] : j in [1..#nf] >);
        x`AbsoluteCoordinates:=s;
        Append(~out,x);
    end for;
    return out;
end function;

//----------
// The Hermite normal form and the hash (see the header)
//----------

lattice_hnf:=function(gens)
// Given elements of an étale algebra spanning a full Z-lattice L (possibly more than a Z-basis),
// returns H and d as above, where M is the matrix of the coordinates of gens and d its denominator.
    d,M:=int_matrix(MatrixAtoQ(gens));
    return hnf(M),d;
end function;

hash_from_hnf:=function(H,d)
// Given H and d as above, returns the hash of L: the denominator e of (1/d)*H followed by the
// entries of the upper triangular part of (e/d)*H, row by row. With g the gcd of d and of the
// entries of H, e = d/g and (e/d)*H = H/g.
    dim:=Nrows(H);
    assert Ncols(H) eq dim; // a lattice of full rank: a degenerate one would get a truncated hash
    // If d is 1 (an integral lattice) the gcd is 1, and the entries are not read. Otherwise the
    // plain gcd: the entries of an HNF are smaller than its pivots, so they are rarely huge, and
    // gcd_with_entries costs a function call more.
    g:=d eq 1 select 1 else GCD(d,GCD(Eltseq(H)));
    entries:=&cat[ Eltseq(H[i])[i..dim] : i in [1..dim] ];
    if g ne 1 then
        entries:=[ x div g : x in entries ];
    end if;
    return [d div g] cat entries;
end function;

hnf_from_hash:=function(hash,d)
// The inverse of hash_from_hnf: given the hash of L and an integer d>0 such that d*M is integral
// for the matrix M of a Z-basis of L, returns the HNF H of d*M. Since d*M is integral, d is a
// multiple of the denominator e=hash[1].
    e:=hash[1];
    assert d mod e eq 0;
    T:=UpperTriangularMatrix(hash[2..#hash]); // the entries are filled row by row, as in
                                              // hash_from_hnf
    return (d div e)*Matrix(Integers(),Nrows(T),Ncols(T),Eltseq(T));
end function;

//----------
// The Z-basis record (see the header)
//----------

zbasis_fmt:=recformat< A, seq : SeqEnum, d : RngIntElt, M : Mtrx, Minv : Mtrx, Zinv : Tup,
                       lll : BoolElt, hnf : BoolElt >;

zb_from_seq:=function(A,seq : lll:=false, hnf:=false)
// the record of the Z-basis seq of a lattice in A
    return rec< zbasis_fmt | A:=A, seq:=seq, lll:=lll, hnf:=hnf >;
end function;

zb_from_dM:=function(A,d,M : lll:=false, hnf:=false, g:=0)
// the record of the Z-basis given by the rows of (1/d)*M, for an integer d>0 and an integer matrix
// M. Any such d is allowed: d and M are divided by their gcd, so that d is the denominator of
// (1/d)*M, as in zbasis_fmt. The gcd of d and of the entries of M can be given as g, when it is
// known (it is verified at assertion level 2).
    if g eq 0 then
        g:=gcd_with_entries(d,M);
    else
        assert2 g eq GCD(d,GCD(Eltseq(M)));
    end if;
    if g ne 1 then
        d:=d div g;
        M:=Matrix(Integers(),Nrows(M),Ncols(M),[ c div g : c in Eltseq(M) ]);
    end if;
    return rec< zbasis_fmt | A:=A, d:=d, M:=M, lll:=lll, hnf:=hnf >;
end function;

zb_from_hnf:=function(A,H,d)
// Given H and d as in lattice_hnf for a full lattice L in A, returns what an order, a fractional
// ideal or a module with lattice L stores when it is created from an HNF: the record of the HNF
// Z-basis of L, the rows of (1/d)*H, without its elements (for the attribute ZBasis), and the hash
// of L (for the attribute Hash), which is free. H must be square, that is, L of full rank:
// hash_from_hnf checks it.
    hash:=hash_from_hnf(H,d);
    // hash[1] is d divided by the gcd of d and of the entries of H (see hash_from_hnf): the gcd is
    // not computed again for the record, which saves a noticeable part of the cost of creating an
    // ideal from an HNF
    return zb_from_dM(A,d,H : hnf:=true, g:=d div hash[1]),hash;
end function;

zb_seq:=function(X : att:="ZBasis")
// the elements of the Z-basis of X in the attribute att (which must be assigned), computed from d
// and M if needed
    Z:=X``att;
    if assigned Z`seq then
        return Z`seq;
    end if;
    seq:=MatrixQtoA(Z`A,(1/Z`d)*crZQ(Z`M));
    X``att`seq:=seq;
    return seq;
end function;

zb_dM:=function(X : att:="ZBasis")
// d and M of the Z-basis of X in the attribute att, see zbasis_fmt, computed from the elements if
// needed; d is read from the hash when it is known. The working Z-basis (att eq "ZBasis") of an
// ideal or a module is computed first if it is not known yet (an order has one from its creation);
// another attribute must be assigned.
    if att eq "ZBasis" and not assigned X`ZBasis then
        _:=ZBasis(X);
    end if;
    Z:=X``att;
    if assigned Z`d then
        return Z`d,Z`M;
    end if;
    d,M:=int_matrix(MatrixAtoQ(Z`seq) : d:=assigned X`Hash select X`Hash[1] else 0);
    X``att`d:=d;
    X``att`M:=M;
    return d,M;
end function;

total_bits:=function(M)
// the number of bits of the entries of the integer matrix M: the measure used to compare two
// Z-bases of the same lattice (see replace_zbasis_if_smaller). A zero entry counts as one bit: the
// zeros of an HNF are cheap in the integer arithmetic.
    return &+[ Ilog2(Abs(c)+1)+1 : c in Eltseq(M) ];
end function;

replace_zbasis_if_smaller:=function(X,Z : Force:=false)
// Given a lattice X (an order, a fractional ideal or a module) and a record Z of format zbasis_fmt
// with another Z-basis of the same lattice, makes Z the working Z-basis of X if X has none, if
// Force is true, or if Z is smaller: its matrix has at most 3/4 of the bits of the matrix of the
// working Z-basis (see total_bits). The margin avoids replacing a basis, and with it the
// coordinates returned by AbsoluteCoordinates, for no measurable gain: the operations on lattices
// take about the same time with Z-bases whose sizes differ by less, and are slower only with much
// larger ones (e.g. a*Z-basis, or a skewed basis). Returns
// whether the working Z-basis was replaced. Every replacement of the working Z-basis goes through
// this function.
// The Generators of an ideal or a module with at least dim generators (e.g. the old Z-basis) are
// replaced with the new Z-basis, as ZBasisLLL does.
    if assigned X`ZBasis and not Force then
        d,M:=zb_dM(X);
        if not assigned Z`d then
            Z`d:=d;
            Z`M:=crQZ(d*MatrixAtoQ(Z`seq));
        end if;
        assert Z`d eq d; // the denominator depends only on the lattice
        bX:=total_bits(M);
        bZ:=total_bits(Z`M);
        if 4*bZ gt 3*bX then
            return false;
        end if;
        vprintf ZBasis, 1 : "replace_zbasis_if_smaller: the working Z-basis (%o bits) is replaced by a basis with %o bits\n", bX, bZ;
    end if;
    X`ZBasis:=Z;
    if Type(X) ne AlgEtQOrd and assigned X`Generators and #X`Generators ge AbsoluteDimension(Z`A) then
        X`Generators:=zb_seq(X);
    end if;
    return true;
end function;

hnf_of:=function(X : Compute:=true)
// Returns H and d as in lattice_hnf for the lattice of X (an order, a fractional ideal or a
// module), with d the denominator of the lattice. H is read from the hash when it is known (see
// hnf_from_hash). Otherwise, with Compute:=true, H is computed from the integer matrix M of the
// working Z-basis (see zb_dM), or is M itself if it is known to be in HNF, and the hash is stored:
// the working Z-basis is not replaced (myHash would replace it with H if H is smaller). With
// Compute:=false nothing is computed: M is returned, which spans the same lattice but is in general
// not in HNF (enough for a computation which takes an HNF afterwards, e.g. meet_hnf).
    if assigned X`Hash then
        d:=X`Hash[1];
        return hnf_from_hash(X`Hash,d),d;
    end if;
    d,M:=zb_dM(X);
    if not Compute then
        return M,d;
    end if;
    if X`ZBasis`hnf then
        H:=M;
    else
        H:=HermiteForm(M); // M is square of full rank, so H has no zero rows
        assert2 Rank(H) eq Nrows(H);
    end if;
    X`Hash:=hash_from_hnf(H,d);
    return H,d;
end function;

//----------
// Attributes shared by objects with the same lattice
//----------

// The names of the attributes of an order, a fractional ideal or a module which depend only on its
// lattice: objects with the same lattice may share them (see copy_attributes). The hash (Hash and
// HashValue) may be given only to an object which has a working Z-basis, since an ideal or a module
// with a hash has one (see ZBasis): the callers make sure of it. Not among them: the working
// Z-basis, which is a choice (ZBasisLLL and myHash replace it), and the attributes which depend
// also on the order, such as Generators and IsInvertible.
lattice_invariants:=[ "Index", "CanonicalZBasis", "Hash", "HashValue" ];
// The same for two fractional ideals with the same lattice, over any orders: also the multiplicator
// ring (I:I) depends only on the lattice. Orders and modules have no such attribute.
ideal_lattice_invariants:=lattice_invariants cat [ "MultiplicatorRing" ];

copy_attributes:=procedure(X,Y,atts)
// Copies to X the attributes of Y whose names are in the sequence atts and which are assigned in Y,
// for X and Y of the same type, or of types which both have these attributes (e.g. an order and a
// fractional ideal with the same lattice). The caller decides which attributes hold for X, e.g.
// lattice_invariants for an object with the same lattice as Y.
    for att in atts do
        if assigned Y``att then
            X``att:=Y``att;
        end if;
    end for;
end procedure;

//----------
// Inclusion and coordinates
//----------

inclusion_matrix:=function(X : att:="ZBasis")
// The inclusion matrix of the Z-basis of X (an order, a fractional ideal or a module) in the
// attribute att, by default the working one: the inverse of the matrix MatrixAtoQ of its elements,
// stored in the record of the Z-basis (see zbasis_fmt), so that it always belongs to the current
// Z-basis. As in zb_dM, the working Z-basis of an ideal or a module is computed first if it is not
// known yet; another attribute must be assigned.
// This allows checking whether an element is in X with one matrix multiplication, rather than
// solving a system (as in AbsoluteCoordinates). It is much faster.
    if att eq "ZBasis" and not assigned X`ZBasis then
        _:=ZBasis(X);
    end if;
    Z:=X``att;
    if assigned Z`Minv then
        return Z`Minv;
    end if;
    d,M:=zb_dM(X : att:=att);
    Minv:=d*crZQ(M)^-1;
    X``att`Minv:=Minv;
    return Minv;
end function;

inclusion_matrix_int:=function(X : att:="ZBasis")
// The inclusion matrix of the Z-basis of X in the attribute att (see inclusion_matrix) as an
// integer matrix: returns its denominator e and the integer matrix W = e*Minv. They are stored in
// the record of the Z-basis: Denominator of a rational matrix loops over its entries, and the
// colon ideals (I:J) of the same I with several J need them each time (see ColonIdeal).
    Minv:=inclusion_matrix(X : att:=att);
    if not assigned X``att`Zinv then
        e,W:=int_matrix(Minv);
        X``att`Zinv:=<e,W>;
    end if;
    return Explode(X``att`Zinv);
end function;

all_in:=function(seq,X)
// Given a sequence of elements of the algebra of X, an order, a fractional ideal or a module
// (anything with a ZBasis), returns whether all of them are in X: one matrix for all the elements,
// one product with the inclusion matrix, and one test that the product is integral (CanChangeRing
// is much faster than testing the entries one by one with IsCoercible).
    if #seq eq 0 then
        return true;
    end if;
    Minv:=inclusion_matrix(X);
    is_in:=CanChangeRing(MatrixAtoQ(seq)*Minv,Integers()); // only the first of its two values
    return is_in;
end function;

min_multiple_in:=function(x,X)
// Given an element x of the algebra of X, an order, a fractional ideal or a module (anything with
// a ZBasis), returns the smallest positive integer m such that m*x is in X: the lcm of the
// denominators of the coordinates of x in the working Z-basis of X (see inclusion_matrix). For
// x = 1 it is the smallest positive integer in X.
    return LCM([ Denominator(c) : c in Eltseq(MatrixAtoQ([x])*inclusion_matrix(X)) ]);
end function;

representation_matrix:=function(x,X)
// The matrix of the multiplication by x in the coordinates of the working Z-basis zb of X (an
// order, a fractional ideal or a module, with x in its algebra): row j contains the coordinates of
// x*zb[j]. With B the matrix of the absolute coordinates of zb (one row for each element) and R the
// matrix of x in the absolute basis (RepresentationMatrix), it is B*R*B^-1, where B^-1 is the
// inclusion matrix: no products of elements are needed.
    Minv:=inclusion_matrix(X); // also computes the Z-basis of an ideal or a module, if needed
    d,M:=zb_dM(X); // M = d*B, an integer matrix
    return (1/d)*crZQ(M)*RepresentationMatrix(x)*Minv;
end function;

//----------
// LLL reduction of Z-bases
//----------

max_abs:=function(X)
// the maximum of the absolute values of the entries of the integer matrix X
    E:=Eltseq(X);
    return Max(Max(E),-Min(E));
end function;

lll_zbasis:=function(X)
// Given a lattice X (an order, a fractional ideal or a module) with a working Z-basis (see
// zbasis_fmt), returns the record of an LLL reduction of it. The hash of X is stored if it
// was not known: the HNF is computed anyway.
// Let d and M be as in zbasis_fmt (M = d times the matrix of the coordinates of the basis).
// The entries of the HNF H of M are bounded by its pivots, while the entries of M are not:
// if H has smaller entries, we LLL-reduce it instead, which is much faster.
// Otherwise, for example if the basis is already (almost) reduced, we LLL-reduce M itself,
// since starting from the HNF would undo the reduction already present in the basis.
// Working with the integer matrix M is also faster than calling LLL on a rational matrix.
// H can be read from the hash, if known: otherwise we compute it, and the hash comes for free (see
// hnf_of).
    Z:=X`ZBasis;
    d,M:=zb_dM(X);
    known:=assigned X`Hash;
    H,dH:=hnf_of(X);
    assert dH eq d; // the denominator depends only on the lattice (see zbasis_fmt)
    if known then
        assert2 H eq HermiteForm(M);
    end if;
    use_hnf:=max_abs(H) lt max_abs(M);
    vprintf ZBasisLLL, 2 : "lll_zbasis: max entry of the basis has %o bits, of the HNF %o bits. Using the %o.\n",
                            Ilog2(max_abs(M)+1), Ilog2(max_abs(H)+1), use_hnf select "HNF" else "basis";
    L:=LLL(use_hnf select H else M);
    assert2 HermiteForm(L) eq H; // same lattice
    // the rows of L are another basis of the lattice spanned by the rows of M, and d is the
    // denominator of X (see zbasis_fmt): the gcd of d and of the entries of L is 1, and zb_from_dM
    // does not compute it
    return zb_from_dM(Z`A,d,L : lll:=true, g:=1);
end function;

canonical_zbasis:=function(X)
// Given a lattice X (an order, a fractional ideal or a module), returns the record (see zbasis_fmt
// above) of the LLL reduction of its HNF, read from the hash: it depends only on the lattice.
    _:=myHash(X); // also makes sure that X has a working Z-basis
    H,d:=hnf_of(X); // read from the hash
    return zb_from_dM(X`ZBasis`A,d,LLL(H) : lll:=true, g:=1); // the gcd is 1, as in lll_zbasis
end function;

//----------
// Integer representation matrices
//----------

abs_basis_rep_matrices:=function(A)
// Returns dT and the integer matrix T whose j-th row contains the entries, row by row, of dT times
// RepresentationMatrix(A.j), for the j-th element A.j of the absolute basis of A, where dT is a
// common denominator. RepresentationMatrix is linear: for x with absolute coordinates c, it is the
// sum of the c[j]*RepresentationMatrix(A.j). So the representation matrices of the elements given
// by the rows of an integer matrix M are, row by row, the rows of M*T divided by dT. Stored in A.
    if not assigned A`AbsoluteBasisRepresentationMatrices then
        dT,T:=int_matrix(Matrix(Rationals(),[ Eltseq(RepresentationMatrix(b)) : b in AbsoluteBasis(A) ]));
        A`AbsoluteBasisRepresentationMatrices:=<dT,T>;
    end if;
    return Explode(A`AbsoluteBasisRepresentationMatrices);
end function;

int_rep_matrices:=function(gens : A:=0, d:=1)
// Given a sequence gens of elements of an étale algebra, returns a positive integer l and the
// sequence of the integer matrices l*RepresentationMatrix(g), for g in gens, where l is the lcm of
// the denominators of the matrices RepresentationMatrix(g). The lattice operations below multiply
// integer matrices of Z-bases by these, instead of multiplying elements and computing the
// coordinates of the products.
// The elements can be given in two ways, and the matrices are computed accordingly:
// - as elements: one RepresentationMatrix for each. These matrices are often integral (e.g. for
//   elements of the equation order), which CanChangeRing sees faster than Denominator: Denominator
//   of a rational matrix loops over its entries. This is the faster way for few elements;
// - by their coordinates, when the algebra A is given: gens is then an integer matrix, and the
//   elements are those whose absolute coordinates are the rows of (1/d)*gens, for the integer d>0
//   (e.g. a Z-basis as in zb_dM). The matrices are one product with the matrices of the absolute
//   basis (see abs_basis_rep_matrices): no element is created, which is faster for a whole
//   Z-basis, and for elements with huge coordinates or with denominators.
    if A cmpne 0 then
        N:=Ncols(gens);
        dT,T:=abs_basis_rep_matrices(A);
        D:=d*dT;
        G:=gens*T; // the k-th row: the entries of D*RepresentationMatrix of the k-th element
        g:=gcd_with_entries(D,G);
        if g ne 1 then
            G:=G div g;
        end if;
        // D/g is the denominator of the rational matrix (1/D)*G: the lcm of the denominators
        return D div g,[ Matrix(Integers(),N,N,Eltseq(G[k])) : k in [1..Nrows(G)] ];
    end if;
    Zs:=[]; ds:=[ Integers() | ];
    for g in gens do
        R:=RepresentationMatrix(g);
        is_int,Z:=CanChangeRing(R,Integers());
        if is_int then
            Append(~ds,1);
        else
            dR,Z:=int_matrix(R);
            Append(~ds,dR);
        end if;
        Append(~Zs,Z);
    end for;
    l:=LCM(ds);
    if l ne 1 then
        Zs:=[ (l div ds[k])*Zs[k] : k in [1..#Zs] ];
    end if;
    return l,Zs;
end function;

//----------
// Sums, intersections and products of lattices
//----------

sum_of_lattices_hnf:=function(Xs : extra:=[])
// Given orders or fractional ideals in the same algebra, returns H and d as in lattice_hnf for the
// lattice spanned by all of them (and by the elements in extra), from the integer matrices of their
// working Z-bases (see zb_dM): when they are known, the Z-bases are not converted to matrices
// again, and their elements are not needed.
    ds:=[]; Ms:=[* *]; // a list: the matrices of the records are square, the one of extra not
    if #extra gt 0 then
        dE,ME:=int_matrix(MatrixAtoQ(extra));
        Append(~ds,dE);
        Append(~Ms,ME);
    end if;
    for X in Xs do
        dX,MX:=zb_dM(X);
        Append(~ds,dX);
        Append(~Ms,MX);
    end for;
    d:=LCM(ds);
    M:=(d div ds[1])*Ms[1];
    for k in [2..#Ms] do
        M:=VerticalJoin(M,(d div ds[k])*Ms[k]);
    end for;
    return hnf(M),d;
end function;

sum_hnf_dM:=function(M1,d1,M2,d2)
// Given integer matrices M1 and M2 with the same number of columns and positive integers d1 and d2,
// returns H and d as in lattice_hnf for the sum of the lattices spanned by the rows of (1/d1)*M1
// and of (1/d2)*M2, with d = LCM(d1,d2), not necessarily the denominator of the sum. For a chain
// of sums whose intermediate lattices are not needed as objects (see patch_local_parts).
    d:=LCM(d1,d2);
    return hnf(VerticalJoin((d div d1)*M1,(d div d2)*M2)),d;
end function;

meet_2N:=function(M1,M2)
// Given square integer matrices M1 and M2 of full rank, returns the HNF of the intersection of the
// lattices spanned by their rows.
    N:=Ncols(M1);
    MZ:=ZeroMatrix(Integers(),N,N);
    M:=hnf(HorizontalJoin(VerticalJoin(M1,M2),VerticalJoin(M1,MZ)));
    // The HNF of the intersection is the lower-right quadrant of M: a block of a matrix in HNF is
    // in HNF.
    return Matrix(N,N,[M[i,j] : i,j in [N+1..2*N]]);
end function;

to_basis:=function(M,d,e,W)
// Given the integer matrix M and the integer d>0 of a lattice, spanned by the rows of (1/d)*M, and
// the inverse (1/e)*W of the matrix of a basis of Q^N (W integral, e>0), returns f and C such that
// the rows of (1/f)*C are the coordinates of the rows of (1/d)*M in that basis, with C integral and
// f and C divided by their gcd.
    C:=M*W;
    f:=d*e;
    g:=gcd_with_entries(f,C);
    if g ne 1 then
        f:=f div g;
        C:=Matrix(Integers(),Nrows(C),Ncols(C),[ c div g : c in Eltseq(C) ]);
    end if;
    return f,C;
end function;

is_meet_of_Z_and:=function(Hc,f,C)
// Whether the rows of (1/f)*Hc span the intersection of Z^N and of the lattice L spanned by the
// rows of (1/f)*C (Hc and C square integer matrices of full rank, f>0). The lattice M spanned by
// the rows of (1/f)*Hc is the intersection if and only if it is contained in Z^N and in L, and
// [Z^N:M] = [Z^N+L:L] (the index of the intersection in Z^N, by the second isomorphism theorem).
// For the checks at assertion level 2 of meet_hnf_dM.
    N:=Ncols(C);
    in_Z:=forall{ c : c in Eltseq(Hc) | c mod f eq 0 };
    in_L:=CanChangeRing(crZQ(Hc)*crZQ(C)^-1,Integers());
    S:=hnf(VerticalJoin(f*IdentityMatrix(Integers(),N),C)); // f times Z^N+L
    // [Z^N:M] = det(Hc)/f^N and [Z^N+L:L] = |det(C)|/det(S)
    return in_Z and in_L and Abs(Determinant(Hc))*Determinant(S) eq f^N*Abs(Determinant(C));
end function;

meet_hnf_dM:=function(M1,d1,M2,d2)
// Given square integer matrices M1 and M2 of full rank and positive integers d1 and d2, returns H
// and d as in lattice_hnf for the intersection of the lattices L1 and L2 spanned by the rows of
// (1/d1)*M1 and of (1/d2)*M2, with d not necessarily the denominator of the intersection. For a
// chain of intersections whose intermediate lattices are not needed as objects (see WKICM).
// The HNF of meet_2N works with integers of the size of the entries of M1 and M2. When the common
// denominator d of L1 and L2 is huge, as in algebras whose components are given by polynomials of
// large index in their maximal orders, it can be extremely slow, also for lattices which are close
// to each other, and erratically so (e.g. depending on the order of the arguments). Then the
// intersection is computed in the coordinates of the basis (1/d1)*M1 of L1: there L1 is Z^N, and
// L2 is spanned by the coordinates of its basis in the basis of L1, which depend only on the
// position of L2 relative to L1, not on the absolute basis of the algebra, and are small when the
// two lattices are close (e.g. overorders of the same order, or an ideal and its order). The
// result is brought back to absolute coordinates with one HNF of an N x N matrix, which is fast.
// For small denominators the absolute coordinates are kept: the change of coordinates costs more
// than it saves there. The bound of 64 bits was chosen experimentally.
    N:=Ncols(M1);
    d:=LCM(d1,d2);
    if Ilog2(d) lt 64 then
        return meet_2N((d div d1)*M1,(d div d2)*M2),d;
    end if;
    // The basis (1/d1)*M1 of L1 has inverse d1*M1^-1 = (1/e1)*W1, and the coordinates in it of the
    // basis (1/d2)*M2 of L2 are the rows of (1/f)*C.
    e1,W1:=int_matrix(d1*crZQ(M1)^-1);
    f,C:=to_basis(M2,d2,e1,W1);
    // Hc is f times the intersection of Z^N and of the lattice of (1/f)*C, that is, of L1 and L2,
    // in the coordinates of L1.
    Hc:=meet_2N(f*IdentityMatrix(Integers(),N),C);
    assert2 is_meet_of_Z_and(Hc,f,C);
    // back to absolute coordinates: the rows of (1/f)*Hc times the basis (1/d1)*M1
    return hnf(Hc*M1),f*d1;
end function;

meet_hnf:=function(X1,X2)
// Given two orders or fractional ideals (or one of each) in the same algebra, returns H and d as in
// lattice_hnf for the intersection of their lattices.
// The intersection depends only on the lattices: when the hash of X is known, the HNF of its
// lattice is read from the hash; otherwise the integer matrix of its working Z-basis is used (see
// hnf_of with Compute:=false).
    M1,d1:=hnf_of(X1 : Compute:=false);
    M2,d2:=hnf_of(X2 : Compute:=false);
    return meet_hnf_dM(M1,d1,M2,d2);
end function;

products_hnf:=function(gens,X : Exact:=false, A:=0, dg:=1)
// Given elements gens of an étale algebra A and a lattice X in A, returns H and d as in lattice_hnf
// for the lattice spanned by the products g*z, for g in gens and z in ZBasis(X). They are computed
// from the integer matrix of ZBasis(X) (see zb_dM) and the representation matrices of the elements
// of gens, without products of elements and their coordinates. Here d is a common denominator of
// the products, not necessarily the smallest one: H is then the HNF of d times their matrix.
// The elements can also be given by their coordinates, as in int_rep_matrices: when the algebra A
// is given, gens is an integer matrix, and the elements are those whose absolute coordinates are
// the rows of (1/dg)*gens (Exact is then not used).
// With Exact:=true, the HNF is computed from the matrix that lattice_hnf builds from the products
// [ g*z : g in gens, z in ZBasis(X) ]: the same rows, in the same order (g changes fastest), and d
// is their denominator (the matrix and d are divided by their gcd). So H and d are the ones of
// lattice_hnf, and HermiteForm (which draws random numbers depending on the matrix) gets the same
// input; this is also a little faster than the HNF of the matrix with the common denominator.
    dX,MX:=zb_dM(X);
    l,Zs:=int_rep_matrices(gens : A:=A, d:=dg); // Zs[k] = l*RepresentationMatrix(gens[k])
    d:=dX*l;
    if not Exact or A cmpne 0 then
        M:=VerticalJoin([ MX*Z : Z in Zs ]);
    else
        // the j-th row of MX*HorizontalJoin(Zs) is d times the coordinates of z_j*g_1, ...,
        // z_j*g_m, for z_j the j-th element of ZBasis(X): cut into rows of length dim, these are
        // the rows in the order above
        n:=Ncols(MX);
        M:=Matrix(Integers(),#Zs*Nrows(MX),n,Eltseq(MX*HorizontalJoin(Zs)));
        e:=gcd_with_entries(d,M);
        if e ne 1 then
            d:=d div e;
            M:=Matrix(Integers(),Nrows(M),n,[ c div e : c in Eltseq(M) ]);
        end if;
    end if;
    return hnf(M),d;
end function;

closure_step_hnf:=function(A,H,d)
// A step of the closure loop of Order. Given H and d as in lattice_hnf for a lattice L in A (H is
// in HNF without zero rows, possibly with fewer rows than the dimension of A), returns H and d for
// the lattice spanned by L and the products b_i*b_j, for i le j, of the elements b_1, ..., b_r of
// the Z-basis of L given by the rows of (1/d)*H.
// The coordinates of the products are computed from integer matrices, as in products_hnf,
// without the products of elements and their coordinates: for the elements c_i = d*b_i, whose
// coordinates are the rows of H, the j-th row of H*R(c_i) is d^2 times the coordinates of b_j*b_i,
// where R(c_i) is the representation matrix of c_i (see RepresentationMatrix). We use the c_i and
// not the b_i: their coordinates are integers, and R(c_i) is integral when the components of A are
// given by monic integral polynomials, so that no denominator of a rational matrix is computed.
// Denominator is slow for rational matrices: it took most of the time of the closure computed with
// the products of elements, and of a version of this function with the R(b_i) when A has many
// components.
// The HNF is computed from the matrix of the coordinates of b_1, ..., b_r followed by the ones of
// [ b_i*b_j : j in [i..r] ] for i in [1..r] (the same rows, in the same order, as the matrix of
// these elements), times their denominator (the integer matrix computed has denominator d^2*l, see
// below, and the two are divided by their gcd): so H and d are the ones of lattice_hnf, and
// HermiteForm (which draws random numbers depending on the matrix) gets the same input.
    r:=Nrows(H);
    l,Zs:=int_rep_matrices(MatrixQtoA(A,H)); // Zs[i] = l*R(c_i)
    // the rows of (d*l)*H, and of H[i..r]*(l*R(c_i)) for i in [1..r], are D = d^2*l times the
    // coordinates of the b_i, and of the b_j*b_i = b_i*b_j for j in [i..r]
    D:=d^2*l;
    entries:=Eltseq((d*l)*H);
    for i in [1..r] do
        entries cat:= Eltseq(RowSubmatrix(H,i,r-i+1)*Zs[i]);
    end for;
    // The plain gcd: the sequence starts with the entries of (d*l)*H, as small as those of the
    // HNF, and gcd_with_entries takes a matrix, which would be built a second time after the
    // division by e (which makes this function slightly slower).
    e:=GCD(D,GCD(entries));
    if e ne 1 then
        D:=D div e;
        entries:=[ x div e : x in entries ];
    end if;
    return hnf(Matrix(Integers(),r+(r*(r+1) div 2),Ncols(H),entries)),D;
end function;

is_closed:=function(A,H,d)
// Given H and d as in lattice_hnf for a full Z-lattice L in A (d need not be the denominator),
// returns whether L is closed under multiplication: whether a step of the closure loop of Order
// gives L again (see closure_step_hnf: from integer matrices, without products of elements). This
// is the check at assertion level 2 of the creation of orders, see create_order in Ord.m.
    H2,d2:=closure_step_hnf(A,H,d);
    return hash_from_hnf(H2,d2) eq hash_from_hnf(H,d);
end function;

colon_dM:=function(l,Zs,e,W)
// The colon (I:J) = { x : x*J c I } of two fractional ideals I and J over the same order O, from
// integer matrices. Since I is an O-module, x is in (I:J) if and only if x*g is in I for every g in
// a set of generators g_1, ..., g_m of J over O. Given
// - l and Zs: the integer matrices Zs[k] = l*RepresentationMatrix(g_k), see int_rep_matrices;
// - e and W: the inclusion matrix of a Z-basis of I as an integer matrix, see
//   inclusion_matrix_int;
// returns det and an integer matrix M such that the rows of (1/det)*M are a Z-basis of (I:J).
// The coordinates of x*g_k in the Z-basis of I are the absolute coordinates of x, a row vector,
// times (1/(l*e))*Zs[k]*W. So x is in (I:J) if and only if its coordinates are in the dual of the
// lattice spanned by the columns of the matrices (1/(l*e))*Zs[k]*W, that is, by the rows of
// (1/(l*e))*H, where H is the HNF of the matrix whose rows are, for k = 1, ..., m, the rows of
// the transpose of Zs[k]*W. H is N x N and upper triangular, of rank N: the rows of
// ((1/(l*e))*H)^-T = (l*e)*Transpose(H^-1) are a Z-basis of (I:J), and H^-1 = Adjoint(H)/det, for
// det the product of the diagonal entries of H, which is faster than inverting a rational matrix.
// The integers l and e need not be the smallest ones: the result does not change if l and the
// matrices Zs, or e and W, are multiplied by a positive integer c, since the HNF is homogeneous
// (HNF(c*X) = c*HNF(X)).
    N:=Ncols(W);
    H:=hnf(VerticalJoin([ Transpose(Z*W) : Z in Zs ]));
    assert Nrows(H) eq N; // a degenerate J would fail later with an index error
    det:=&*[ H[i,i] : i in [1..N] ];
    return det,(l*e)*Transpose(Adjoint(H));
end function;

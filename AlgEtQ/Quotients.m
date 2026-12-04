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
// [KP] J. Klüners, S. Pauli, "Computing residue class rings and Picard groups of orders", J.
//      Algebra 292 (2005).



freeze;

import "Lattices.m" : MatrixAtoQ, MatrixQtoA, inclusion_matrix, zb_dM;
import "Idl.m" : is_ideal_of;

declare verbose Quotients, 1;

declare attributes AlgEtQIdl : ResidueField,PrimitiveElementResidueField;

///# Quotients
/// Let $I$ and $J$ be orders or fractional ideals such that $I\subseteq J$.
/// Then the quotient $J/I$ is finite.
/// We represent this quotient as a finite abelian group, a finite field, or a finite dimensional vector space over a finite field, depending on the properties of $I$ and $J$.

//------------
// Quotients
//------------

// The maps returned below use the Z-basis zb of I (an ideal or an order) at creation, and Minv, the
// inverse of the matrix of zb (the inclusion matrix of I), so that they stay correct if ZBasis(I)
// is replaced later, for example by ZBasisLLL(I). coords_wrt returns the coordinates of the
// elements of seq with respect to zb.
coords_wrt:=function(seq, Minv)
    return [ Eltseq(r) : r in Rows(MatrixAtoQ(seq)*Minv) ];
end function;

quotient_from_zbases:=function(A, Minv, zbI, zbJ)
// Given the Z-basis zbI of a lattice I in the algebra A (of an ideal, an order or a module), the
// inverse Minv of its matrix (its inclusion matrix), and the Z-basis zbJ of a lattice J contained
// in I, returns the abelian group Q=I/J and the quotient map q:A->Q, with preimages. It is shared
// by Quotient for ideals and orders, and for modules (Modules.m). If J is not inside I, an error
// occurs while forming Q, so there is no need to check in advance.
    N := #zbI;
    F := FreeAbelianGroup(N);
    rel := [F ! cc : cc in coords_wrt(zbJ,Minv)];
    mFI := map<F->A| x:->DotProduct(Eltseq(x),zbI)>;
    mIF := map<A->F| x:-> F ! coords_wrt([x],Minv)[1]>;
    Q,qFQ := quo<F|rel>; //q:F->Q. Q is an "abstract" abelian group isomorphic to I/J.
    q:=map< A->Q | x:->qFQ(mIF(x)) , y:-> mFI(y@@qFQ) >;
    return Q,q;
end function;

/// Given a fractional ideal $I$ and the $\mathbb{Z}$-basis of an ideal or order $J$ such that $J \subseteq I$, returns the abelian group $Q=I/J$ together with the quotient map $q:A\to Q$ (with preimages), where $A$ is the algebra of $I$.
intrinsic Quotient(I::AlgEtQIdl, zbJ::SeqEnum[AlgEtQElt]) -> GrpAb, Map
{Given a fractional ideal I and the ZBasis of an ideal or order J such that J subset I, returns the abelian group Q=I/J together with the quotient map q:A->Q (with preimages), where A is the algebra of I.}
    A:=Algebra(I);
    require forall{ z : z in zbJ | Algebra(z) cmpeq A } : "The elements of zbJ must lie in the algebra of I.";
    Minv:=inclusion_matrix(I);
    zbI:=ZBasis(I); // the Z-basis of the same record as Minv
    return quotient_from_zbases(A,Minv,zbI,zbJ);
end intrinsic;

/// Given fractional ideals $I$ and $J$ such that $J \subseteq I$, returns the abelian group $Q=I/J$ together with the quotient map $q:A \to Q$ (with preimages), where $A$ is the algebra of $I$.
intrinsic Quotient(I::AlgEtQIdl, J::AlgEtQIdl) -> GrpAb, Map
{Given fractional ideals I and J such that J subset I, returns the abelian group Q=I/J together with the quotient map q:A->Q (with preimages), where A is the algebra of I.}
    return Quotient(I,ZBasis(J));
end intrinsic;

/// Given an order $S$ and the $\mathbb{Z}$-basis of an ideal or order $J$ such that $J \subseteq S$, returns the abelian group $Q=S/J$ together with the quotient map $q:A\to Q$ (with preimages), where $A$ is the algebra of $S$.
intrinsic Quotient(S::AlgEtQOrd, zbJ::SeqEnum[AlgEtQElt]) -> GrpAb, Map
{Given an order S and the ZBasis of an ideal or order J such that J subset S, returns the abelian group Q=S/J together with the quotient map q:A->Q (with preimages), where A is the algebra of S.}
    A:=Algebra(S);
    require forall{ z : z in zbJ | Algebra(z) cmpeq A } : "The elements of zbJ must lie in the algebra of S.";
    Minv:=inclusion_matrix(S);
    zbS:=ZBasis(S); // the Z-basis of the same record as Minv
    return quotient_from_zbases(A,Minv,zbS,zbJ);
end intrinsic;

/// Given an order $S$ and integral fractional $S$-ideal $I$, returns the abelian group $S/I$ and the quotient map $q:S \to S/I$ (with preimages). Important: the domain of $q$ is the parent algebra of $S$, since the elements of $S$ are expressed as elements of $A$. We stress that the output is a group and does not have a multiplication. This can be obtained by first taking preimages, doing the multiplication, and then applying the projection.
intrinsic ResidueRing(S::AlgEtQOrd,I::AlgEtQIdl) -> GrpAb , Map
{Given an order S and integral fractional S-ideal I, returns the abelian group S/I and the quotient map q:S -> S/I (with preimages). Important: the domain of q is the Algebra of S, since the elements of S are expressed as elements of A. We stress that the output is a group and does not have a multiplication. This can be obtained by first taking preimages, doing the multiplication, and then applying the projection.}
    require is_ideal_of(I,S) : "I must be an ideal of S.";
    return Quotient(S,ZBasis(I));
end intrinsic;

/// Given a prime $P$ of $S$, returns a finite field $F$ isomorphic to $S/P$ and a surjection (with inverse) $A \to F$, where $A$ is the algebra of $S$ (the elements of $S$ are expressed as elements of $A$).
intrinsic ResidueField(P::AlgEtQIdl) -> FldFin, Map
{Given a prime P of S, returns a finite field F isomorphic to S/P and a surjection (with inverse) A->F, where A is the algebra of S (the elements of S are expressed as elements of A).}
    if not assigned P`ResidueField then
        require IsPrime(P) : "P must be a prime.";
        S := Order(P);
        A := Algebra(S);
        Q,q := ResidueRing(S,P); // q:A->Q, where Q=S/P is an abelian group isomorphic to GF(p)^d
        p := MinimalInteger(P); // P meet Z = pZ
        d := Ilog(p,#Q); // #Q = [S:P] = p^d
        Fp := GF(p);
        // We look for a in S whose image generates S/P over GF(p), that is, such that the images of
        // 1,a,...,a^(d-1) are linearly independent over GF(p). Most elements of S/P have this
        // property: at least half of them [KP, Lemma 3.4]. With the minimal polynomial of the image
        // of a below, this is the method of [KP, Section 3] for residue fields. We try the Z-basis
        // of S first: its elements are small, which keeps the preimages under the output map small.
        // If needed, we try all the elements of S/P.
        powers := function(a) // returns 1,a,...,a^d, and their images in S/P = GF(p)^d as the rows
                              // of a matrix
            pows := [ One(A) ];
            for i in [1..d] do
                Append(~pows,pows[i]*a);
            end for;
            return Matrix(Fp,[ Eltseq(q(z)) : z in pows ]), pows;
        end function;
        found := false;
        for b in ZBasis(S) do
            M,pows := powers(b);
            if Rank(RowSubmatrix(M,1,d)) eq d then
                found := true;
                break b;
            end if;
        end for;
        if not found then
            for y in Q do
                M,pows := powers(y@@q);
                if Rank(RowSubmatrix(M,1,d)) eq d then
                    found := true;
                    break y;
                end if;
            end for;
            // Here a and its powers can be large: we replace them with small elements with the same
            // images in S/P.
            pows := [ ShortElementModulo(z,P) : z in pows ];
        end if;
        assert found;
        B := RowSubmatrix(M,1,d);
        c := Solution(B,M[d+1]); // a^d = c[1] + c[2]*a + ... + c[d]*a^(d-1) in S/P
        // the minimal polynomial of the image of a
        g := Polynomial(Fp,[ -c[i] : i in [1..d] ] cat [ 1 ]);
        // We send a to a root r of g in F: this gives an isomorphism S/P -> F.
        F := FiniteField(#Q);
        r := Roots(PolynomialRing(F)!g)[1][1];
        R := Matrix(Fp,[ Eltseq(r^i) : i in [0..d-1] ]); // the coordinates of 1,r,...,r^(d-1) in F
                                                         // over GF(p)
        BR := B^-1*R; // from the coordinates in S/P = GF(p)^d to the coordinates in F
        Rinv := R^-1; // from the coordinates in F to the coordinates with respect to
                      // 1,r,...,r^(d-1)
        toF := function(x)
            return F!Eltseq(Vector(Fp,Eltseq(q(x)))*BR);
        end function;
        fromF := function(z)
            // z = e[1] + e[2]*r + ... + e[d]*r^(d-1) is lifted to e[1] + e[2]*a + ... +
            // e[d]*a^(d-1), with 0 <= e[i] < p
            e := Eltseq(Vector(Fp,Eltseq(z))*Rinv);
            return &+[ (Integers()!e[i])*pows[i] : i in [1..d] ];
        end function;
        // The third entry, <pows,Rinv>, is the data of fromF, for QuotientVS: there the lift of
        // a vector of F^n is a sum of the products of the pows[i] with fixed elements, computed
        // with one matrix product instead of n calls of fromF (see QuotientVS).
        P`ResidueField:=<F, map< A -> F | x:->toF(x), z:->fromF(z) >, <pows,Rinv> >;
    end if;
    return P`ResidueField[1], P`ResidueField[2];
end intrinsic;

/// Returns an element of the order $S$ of the given prime $P$ that maps to the primitive element of the residue field $S/P$, that is, a generator of the multiplicative group $(S/P)^*$.
intrinsic PrimitiveElementResidueField(P::AlgEtQIdl)->AlgEtQElt
{Returns an element of the order S of the prime P that maps to the primitive element of the residue field S/P, that is, a generator of the multiplicative group (S/P)^*.}
    if not assigned P`PrimitiveElementResidueField then
        F,f:=ResidueField(P);
        P`PrimitiveElementResidueField:=PrimitiveElement(F)@@f;
    end if;
    return P`PrimitiveElementResidueField;
end intrinsic;

/// Let $I$, $J$ be orders or fractional ideals, $P$ a fractional $R$-ideal such that:
/// - $P$ is prime of some order $R$, with residue field $K$;
/// - $J \subseteq I$ and $I/J$ is a vector space $V$ over $K$, say of dimension $d$.
/// The intrinsic returns the $K$-vector space $K^d=V$ and the natural surjection $I \to V$ (with preimages).
intrinsic QuotientVS(I::AlgEtQOrd, J::AlgEtQOrd, P::AlgEtQIdl) -> ModRng, Map
{Let I, J be orders or fractional ideals, P a fractional R-ideal such that:
 - P is prime of some order R, with residue field K;
 - J subset I and I/J is a vector space V over K, say of dimension d.
 The function returns the KModule K^d=V and the natural surjection I->V (with preimages).}
    S := Order(P);
    IS:=S!!OneIdeal(I); JS:=S!!OneIdeal(J); // S*I and S*J: equal to I and J if and only if they are
                                            // S-modules
    require Index(IS) eq Index(I) : "I must be an S-module, where S is the order of P.";
    require Index(JS) eq Index(J) : "J must be an S-module, where S is the order of P.";
    return QuotientVS(IS,JS,P);
end intrinsic;

///ditto
intrinsic QuotientVS(I::AlgEtQOrd, J::AlgEtQIdl, P::AlgEtQIdl) -> ModRng, Map
{Let I, J be orders or fractional ideals, P a fractional R-ideal such that:
 - P is prime of some order R, with residue field K;
 - J subset I and I/J is a vector space V over K, say of dimension d.
 The function returns the KModule K^d=V and the natural surjection I->V (with preimages).}
    S := Order(P);
    IS:=S!!OneIdeal(I); JS:=S!!J; // S*I and S*J: equal to I and J if and only if they are S-modules
    require Index(IS) eq Index(I) : "I must be an S-module, where S is the order of P.";
    require Index(JS) eq Index(J) : "J must be an S-module, where S is the order of P.";
    return QuotientVS(IS,JS,P);
end intrinsic;

///ditto
intrinsic QuotientVS(I::AlgEtQIdl, J::AlgEtQOrd, P::AlgEtQIdl) -> ModRng, Map
{Let I, J be orders or fractional ideals, P a fractional R-ideal such that:
 - P is prime of some order R, with residue field K;
 - J subset I and I/J is a vector space V over K, say of dimension d.
 The function returns the KModule K^d=V and the natural surjection I->V (with preimages).}
    S := Order(P);
    IS:=S!!I; JS:=S!!OneIdeal(J); // S*I and S*J: equal to I and J if and only if they are S-modules
    require Index(IS) eq Index(I) : "I must be an S-module, where S is the order of P.";
    require Index(JS) eq Index(J) : "J must be an S-module, where S is the order of P.";
    return QuotientVS(IS,JS,P);
end intrinsic;

fp_quotient_data:=function(I,J,Fp)
// Given lattices J c I (orders or fractional ideals) and the prime field Fp = F_p, the F_p-vector
// space I/(p*I+J), from the coordinates of ZBasis(J) in ZBasis(I) modulo p. Returns:
// - np: the images u_t of the zbI[np[t]], for zbI = ZBasis(I), form a basis of I/(p*I+J), so the
//   lift of a vector v is sum_t v_t*zbI[np[t]], with v_t in [0..p-1];
// - Proj: the matrix over F_p sending the coordinates modulo p in ZBasis(I) of an element of I to
//   its coordinates in the basis u_t.
// With E the reduced echelon form of the coordinates of ZBasis(J) modulo p, np are the columns
// without a pivot. Proj sends the unit vector of a column in np to the corresponding unit vector,
// and the one of the pivot of the i-th row of E to minus the entries of that row at the columns np.
    Minv:=inclusion_matrix(I); // see coords_wrt
    N:=#ZBasis(I);
    E:=EchelonForm(Matrix(Fp,#ZBasis(J),N,[ Integers()!c : c in &cat coords_wrt(ZBasis(J),Minv) ]));
    piv:=[]; // the pivot columns of the non-zero rows of E
    for i in [1..Nrows(E)] do
        c:=Depth(E[i]);
        if c eq 0 then
            break;
        end if;
        Append(~piv,c);
    end for;
    np:=[ c : c in [1..N] | not c in piv ];
    Proj:=ZeroMatrix(Fp,N,#np);
    for t in [1..#np] do
        Proj[np[t],t]:=1;
    end for;
    for i in [1..#piv], t in [1..#np] do
        Proj[piv[i],t]:=-E[i,np[t]];
    end for;
    return np,Proj;
end function;

quotient_vs_data:=function(I,J,P)
// Given fractional ideals J c I over an order containing S = Order(P), with P*I c J, returns the
// K-vector space V = I/J, for the residue field K of P, the map q: I -> V (with preimages), as
// QuotientVS does, and the function act which gives the matrix over K of the multiplication on V
// by an element t with t*I c I and t*J c J, acting on the right: q(x*t) = q(x)*act(t) (e.g. T/P as
// an algebra in MinimalOverOrdersAtPrime, or the action of T on I/PI in wkicm_bar_with_P_P in
// WkClasses.m). I and J need not be ideals of S (e.g. ideals of (P:P) in wkicm_bar_with_P_P).
    // I/J by linear algebra over F_p, with K = S/P = F_p[r], [K:F_p] = f, and r = k(a) for the
    // element a of S fixed by ResidueField (see its data pows and Rinv):
    // - p*I c J, since p is in P, so I/J = F_p^N/W, where N = #ZBasis(I) and W is spanned by the
    //   coordinates of ZBasis(J) in ZBasis(I) modulo p. The reduced echelon form of W gives a
    //   basis of I/J over F_p, the images u_t of the elements of ZBasis(I) at the non-pivot
    //   columns np (#np = d*f), and the projection F_p^N -> F_p^(d*f) (the matrix Proj).
    // - The K-structure: a acts on I/J as the F_p-linear map Ma (from the representation matrix of
    //   a on ZBasis(I)). A K-basis b_1,...,b_d is chosen greedily among the u_t: each new b_j is
    //   outside the K-span of the previous ones, which is spanned over F_p by the a^i*b_l, i < f.
    //   The rows a^i*b_j, in the order (j,i), form the change of basis C.
    // - The image of x in I: its coordinates in ZBasis(I) modulo p, times Proj and C^-1, give the
    //   coefficients w_ji with x = sum_j (sum_i w_ji*a^i)*b_j modulo J, so its j-th coordinate in
    //   V = K^d is sum_i w_ji*r^i.
    // - The preimage of y in V: the coordinates of y_j in the basis 1,r,...,r^(f-1) of K over F_p
    //   (Eltseq(y_j)*Rinv, see ResidueField), times C, give the coordinates over F_p in the basis
    //   u_t, lifted to the integer combination with coefficients in [0..p-1] of the elements of
    //   ZBasis(I) at the columns np.
    // Both maps are a few products of matrices over F_p and no arithmetic in the algebra: the
    // preimages are used very often (e.g. MinimalOverOrdersAtPrime, wkicm_bar_with_P_P in
    // WkClasses.m). The basis of V depends only on ZBasis(I), ZBasis(J) and a.
    K,k:=ResidueField(P);
    A:=Algebra(I);
    // From ResidueField: pows = [1,a,a^2,...], elements of S, and Rinv, the matrix sending the
    // coordinates of an element of K (Eltseq) to its coordinates in the basis 1,r,...,r^(f-1).
    pows,Rinv:=Explode(P`ResidueField[3]);
    Fp:=BaseRing(Rinv);
    f:=Nrows(Rinv); // [K:F_p]
    Minv:=inclusion_matrix(I); // see coords_wrt
    zbI:=ZBasis(I); // the Z-basis of the same record as Minv
    N:=#zbI;
    to_Fp:=func< cs | Vector(Fp,[ Integers()!c : c in cs ]) >; // integer coordinates modulo p
    // the images u_t of the zbI[np[t]] form an F_p-basis of I/J, and Proj (see fp_quotient_data):
    // p*I c J
    np,Proj:=fp_quotient_data(I,J,Fp);
    df:=#np; // the dimension of I/J over F_p
    d:=df div f; // over K
    V:=KModule(K,d);
    if d eq 0 then
        // J = I and V is the zero space: the maps below would form empty sums, which fail
        return V, map<A->V | x:->Zero(V), y:->Zero(A) >, func< t | ZeroMatrix(K,0,0) >;
    end if;
    // the K-basis and the change of basis C (rows a^i*b_j)
    if f eq 1 then
        C:=IdentityMatrix(Fp,df); // K = F_p: the u_t are the K-basis
    else
        Ra:=RepresentationMatrix(pows[2],I); // integer: a is in S and I is an S-ideal
        Ma:=Matrix([ to_Fp(Eltseq(Ra[np[t]]))*Proj : t in [1..df] ]); // a on the basis u_t
        Vdf:=VectorSpace(Fp,df); // I/J in the basis u_t
        rows:=[]; // the a^i*b_j found so far, in the basis u_t
        span:=sub<Vdf|>; // their F_p-span: the K-span of the b_j found so far
        for t in [1..df] do
            if #rows eq df then
                break;
            end if;
            u:=Vdf.t; // u_t, the next b_j if it is not in the span
            if u in span then
                continue;
            end if;
            line:=[ u ]; // u, a*u, ..., a^(f-1)*u
            for i in [2..f] do
                Append(~line,line[i-1]*Ma);
            end for;
            rows cat:=line;
            span:=sub<Vdf|span,line>;
        end for;
        assert #rows eq df;
        C:=Matrix(rows);
    end if;
    Cinv:=C^-1;
    PC:=Proj*Cinv; // F_p^N -> coefficients w_ji, in the order (j,i)
    r:=f eq 1 select One(K) else k(pows[2]); // the image of a in K
    // FW: the map I -> V on the coordinates in ZBasis(I), reduced in K: PC gives the w_ji, and the
    // column (i,j) of B sends them to sum_i w_ji*r^i, the j-th coordinate in V
    B:=ZeroMatrix(K,df,d);
    for j in [1..d], i in [1..f] do
        B[(j-1)*f+i,j]:=r^(i-1);
    end for;
    FW:=ChangeRing(PC,K)*B;
    // Lq: the integer coordinates in ZBasis(I) of the lifts of the V.j computed by the preimage
    // map below (the coordinates of 1 in the basis 1,r,... of K are 1,0,...: the row (j-1)*f+1
    // of C)
    Lq:=ZeroMatrix(Integers(),d,N);
    for j in [1..d], t in [1..df] do
        Lq[j,np[t]]:=Integers()!C[(j-1)*f+1,t];
    end for;
    // Lnp: the coordinates in A of the lifts zbI[np[t]] of the u_t (rows)
    Lnp:=MatrixAtoQ([ zbI[c] : c in np ]);
    mIV:=function(x)
        // x is in I: its coordinates are integers
        return V!Eltseq(Vector(K,[ Integers()!c : c in coords_wrt([x],Minv)[1] ])*FW);
    end function;
    mVI:=function(y)
        ys:=Eltseq(y); // the coordinates y_j in K
        // the w_ji of all the y_j, times C: the coordinates of y in the basis u_t
        w:=Vector(Fp,&cat[ Eltseq(Vector(Fp,Eltseq(ys[j]))*Rinv) : j in [1..d] ])*C;
        // the lift: the combination of the zbI[np[t]] with these coordinates, taken in [0..p-1]
        return MatrixQtoA(A,Matrix(Rationals(),1,df,[ Integers()!c : c in Eltseq(w) ])*Lnp)[1];
    end function;
    // The j-th row of act(t) is q(l_j*t), for the lift l_j of V.j whose coordinates in ZBasis(I)
    // are the j-th row of Lq. The absolute coordinates of the l_j are the rows of LqA =
    // (1/dI)*Lq*MI, computed once (MI as in zb_dM, for the Z-basis of Minv and zbI, which Lq refers
    // to); those of the l_j*t are the rows of LqA*R, for the matrix R of t in the absolute basis
    // (RepresentationMatrix), and their coordinates in ZBasis(I) are the rows of LqA*R*Minv,
    // integral since t*I c I. Reduced in K and times FW they give act(t): two products with only
    // #rows(Lq) rows for each t, no product of elements, no evaluation of q (this is
    // several times faster than with the square matrix of t on ZBasis(I), see
    // representation_matrix). The same with integer matrices (int_rep_matrices,
    // inclusion_matrix_int) was slightly slower in some computations.
    dI,MI:=zb_dM(I);
    LqA:=(1/dI)*ChangeRing(Lq*MI,Rationals());
    act:=function(t)
        X:=LqA*RepresentationMatrix(t)*Minv;
        return ChangeRing(ChangeRing(X,Integers()),K)*FW; // ChangeRing fails if t*I is not in I
    end function;
    return V, map<A->V | x:->mIV(x), y:->mVI(y) >, act;
end function;

///ditto
intrinsic QuotientVS(I::AlgEtQIdl, J::AlgEtQIdl, P::AlgEtQIdl) -> ModRng, Map
{Let I, J be orders or fractional ideals, P a fractional R-ideal such that:
 - P is prime of some order R, with residue field K;
 - J subset I and I/J is a vector space V over K, say of dimension d.
 The function returns the KModule K^d=V and the natural surjection I->V (with preimages).}
    S := Order(P);
    require is_ideal_of(I,S) and is_ideal_of(J,S) : "The ideals must be defined over the order of P.";
    require J subset I : "J must be a subset of I.";
    // P*I c J is checked only at assertion level 2: forming P*I costs an ideal product at every
    // call. Without it an invalid input can give a wrong map silently (see the TESTS block).
    if GetAssertions() ge 2 then
        require P*I subset J : "I/J must be a vector space over R/P.";
    end if;
    K:=ResidueField(P);
    d := Ilog(#K,Integers() ! (Index(J)/Index(I))); // d = dim(I/J) over (S/P)
    require (#K)^d eq Integers()!(Index(J)/Index(I)) : "I/J must be a vector space over the residue field of P.";
    V,m:=quotient_vs_data(I,J,P);
    assert Dimension(V) eq d;
    return V,m;
end intrinsic;

/* TESTS

    printf "### Testing Quotients:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=(x^4+16);
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    icm:=ICM(E);
    pp:=SingularPrimes(E);
    for P in pp do
        r:=ResidueField(P);
        _:=PrimitiveElementResidueField(P);
        assert #r eq #Quotient(OneIdeal(E),P);
        assert #r eq #ResidueRing(E,P);
        assert #r eq #QuotientVS(OneIdeal(E),P,P);
        printf ".";
    end for;

    for I in icm do
        _:=Quotient(OneIdeal(E),MakeIntegral(I));
        for P in pp do
            PI:=P*I;
            n:=#Quotient(I,PI);
            assert n eq #QuotientVS(I,PI,P);
            printf ".";
        end for;
    end for;

    // ResidueField for residue fields of size 13^4 and 2^4: 13 and 2 are inert in Q(zeta_5).
    // The map O->F is a ring homomorphism, with kernel P and with preimages.
    K:=EtaleAlgebra(x^4+x^3+x^2+x+1);
    O:=MaximalOrder(K);
    for p in [13,2] do
        P:=p*OneIdeal(O);
        F,f:=ResidueField(P);
        assert #F eq p^4;
        assert f(One(K)) eq One(F);
        assert forall{ b : b in ZBasis(P) | f(b) eq Zero(F) };
        for i in [1..10] do
            a:=Random(O : ZeroDivisorsAllowed:=true);
            b:=Random(O : ZeroDivisorsAllowed:=true);
            assert f(a*b) eq f(a)*f(b) and f(a+b) eq f(a)+f(b);
            z:=Random(F);
            assert (z@@f) in O and f(z@@f) eq z;
        end for;
        assert IsPrimitive(f(PrimitiveElementResidueField(P)));
        printf ".";
    end for;

    // the maps of Quotient and QuotientVS stay correct when the stored Z-basis of I is replaced
    // later, as ZBasisLLL(I) does when the basis is not LLL-reduced
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    I:=Ideal(E,[Random(E,100) : i in [1..3]]);
    P:=PrimesAbove(Ideal(E,[A!3]))[1];
    J:=I*P;
    Q,q:=Quotient(I,J);
    V,v:=QuotientVS(I,J,P);
    zb:=ZBasis(I);
    // another one
    ReplaceZBasis(I,[ zb[1] ] cat [ zb[i]+(i+1)*zb[1] : i in [2..#zb] ] : Force:=true);
    assert forall{ y : y in Q | q(y@@q) eq y } and forall{ z : z in ZBasis(J) | q(z) eq Zero(Q) };
    assert forall{ y : y in V | v(y@@v) eq y } and forall{ z : z in ZBasis(J) | v(z) eq Zero(V) };
    printf ".";

    // the arguments must be modules over the order of P, and I/J a vector space over its residue
    // field
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); R:=Order([3*i]);
    failed:=false; try _:=QuotientVS(O,R,PrimesAbove(3*OneIdeal(O))[1]); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=QuotientVS(OneIdeal(O),6*OneIdeal(O),PrimesAbove(5*OneIdeal(O))[1]); catch e failed:=true; end try; assert failed;
    // P*I not in J, although [I:J] is a power of #(S/P): S/Q for the other prime Q above 5 in Q(i).
    // Without the check (at assertion level 1) the map is wrong silently (it is the reduction
    // modulo P, not zero on Q); at level 2 the require gives the error.
    Ai:=EtaleAlgebra(x^2+1); Si:=MaximalOrder(Ai);
    pp:=PrimesAbove(5*OneIdeal(Si));
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    msg:="";
    try
        _:=QuotientVS(OneIdeal(Si),pp[2],pp[1]);
    catch e
        msg:=Join(Split(e`Object," \n")," ");
    end try;
    assert "must be a vector space over R/P" in msg;
    printf ".";

    // I/I is the zero vector space over the residue field of P, also when the arguments are orders:
    // the elements of I go to 0, and the preimage of 0 is in I (it used to fail with an empty sum)
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    I:=RestrictToSuborder(OneIdeal(MaximalOrder(A)),E); // an E-ideal which is not invertible
    for P in SingularPrimes(E) cat PrimesAbove(3*OneIdeal(E)) do
        for pair in [* <I,I>, <E,E>, <E,OneIdeal(E)>, <OneIdeal(E),E> *] do
            V,v:=QuotientVS(pair[1],pair[2],P);
            assert Dimension(V) eq 0;
            assert forall{ z : z in ZBasis(pair[1]) | v(z) eq Zero(V) };
            z:=Zero(V)@@v;
            assert z in pair[1] and v(z) eq Zero(V);
        end for;
        printf ".";
    end for;
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    S:=EquationOrder(A); P:=PrimesAbove(2*OneIdeal(S))[1]; J:=Ideal(EquationOrder(B),[B!2,PrimitiveElement(B)+1]);
    failed:=false; try _:=ResidueRing(S,J); catch e failed:="I must be an ideal of S." in words(e); end try; assert failed;
    failed:=false; try _:=QuotientVS(OneIdeal(S),J,P); catch e failed:="The ideals must be defined over the order of P." in words(e); end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

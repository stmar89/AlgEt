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
declare verbose IntermediateIdeals, 2;

import "Lattices.m" : MatrixAtoQ, MatrixQtoA, representation_matrix, crQZ, crZQ, zb_dM,
                      inclusion_matrix, hnf, sum_of_lattices_hnf, lattice_hnf;
import "Quotients.m" : fp_quotient_data;
import "Idl.m" : is_ideal_of;

minimal_intermediate_hnfs:=function(I,J,Rs : primes:=[])
// Given fractional S-ideals J c I and the matrices Rs (in the basis of the algebra, see
// RepresentationMatrix) of ring generators of S, returns the minimal (with respect to inclusion)
// S-ideals K with J c K c I, K ne J, as their HNFs: a list Hs of integer matrices and a sequence
// ds of integers, where Hs[i] is the HNF of ds[i] times the matrix of a Z-basis of the i-th K (as
// in lattice_hnf). No ideal is created: the recursions below discard the K found twice before
// creating them. Only the primes p in primes are visited, if it is not empty; otherwise those
// dividing [I:J]. The K come prime by prime, and for each p in the order of MinimalSubmodules.
// LEMMA: Let M be a finite non-zero S-module (eg I/J). Let N be a minimal submodule of M
// (non-zero, possibly N=M). Then there exists a prime number p dividing #M such that pN=0.
// In particular, N is a submodule of the kernel Mp of the multiplication-by-p map on M.
// PROOF: pN is a submodule of N. Since N is minimal pN=N or pN=0.
// The first case occurs if p does not divide the order of N.
// The second occurs if p divides the order of N.
// QED
// The kernel of p on I/J is L/J, with L = I meet (1/p)*J. It is computed without L: with zbJ =
// ZBasis(J) and C the matrix of the coordinates of zbJ in ZBasis(I), the element (1/p)*y*zbJ, for
// y in Z^n, is in I if and only if y*C = 0 modulo p, and it is in J if and only if y = 0 modulo
// p. So L/J is the F_p-vector space W of the y modulo p with y*C = 0, and an element a of S acts
// on it as the matrix of a on zbJ (integral, since J is an S-ideal) modulo p.
    MinvJ:=inclusion_matrix(J); // it computes ZBasis(J), if needed
    dJ,MJ:=zb_dM(J);
    n:=Ncols(MJ);
    MJq:=(1/dJ)*crZQ(MJ); // the matrix of zbJ
    C:=crQZ(MJq*inclusion_matrix(I));
    if #primes eq 0 then
        primes:=PrimeDivisors(Abs(Determinant(C))); // [I:J] = |det(C)|
    end if;
    RJs:=[ crQZ(MJq*R*MinvJ) : R in Rs ]; // the matrices of the ring generators on zbJ
    Hs:=[* *]; ds:=[ Integers() | ];
    for p in primes do
        Fp:=FiniteField(p);
        B:=EchelonForm(KernelMatrix(ChangeRing(C,Fp))); // its rows are an F_p-basis of W
        k:=Nrows(B);
        if k eq 0 then // p does not divide [I:J]
            continue;
        end if;
        // B is in reduced echelon form: the coordinates in the basis B of a vector of W are its
        // entries at the pivot columns pc. So the matrix of a on W is B*R modulo p at the columns
        // pc, for R the matrix of a on zbJ.
        pc:=[ Depth(B[i]) : i in [1..k] ];
        matrices:=[ ColumnSubmatrix(B*ChangeRing(R,Fp),pc) : R in RJs ];
        matrices:=Setseq(Seqset(matrices)); //possibly there are repetiions.
        W:=RModule(matrices);
        pId:=p*IdentityMatrix(Integers(),n);
        for N in MinimalSubmodules(W) do
            // K/J = N: K = J + (1/p)*Y*zbJ, for the rows of Y spanning N, in reduced echelon form
            // and lifted to [0..p-1]. Then K = (1/p)*T*zbJ, where T has the rows of Y at the rows
            // of their pivots and p times the unit vector at the other rows: T is upper triangular
            // and its rows span p*Z^n+Y*Z^m. No products with ZBasis(S) are needed.
            Y:=EchelonForm(Matrix(Fp,[ Eltseq(W!b) : b in Basis(N) ])*B);
            Yz:=ChangeRing(Y,Integers()); // the entries in [0..p-1]
            T:=pId;
            for i in [1..Nrows(Y)] do
                T[Depth(Y[i])]:=Yz[i];
            end for;
            Append(~Hs,hnf(T*MJ)); // K = (1/(p*dJ))*T*MJ
            Append(~ds,p*dJ);
        end for;
    end for;
    return Hs,ds;
end function;

p_part:=function(I,J,n,p)
// Given fractional S-ideals J c I with n = [I:J] and a prime p, returns the S-ideal Ip with J c Ip
// c I such that Ip/J is the p-part of I/J: Ip = J + m*I, for m = n/p^Valuation(n,p), since the
// multiplication by m is an automorphism of the p-part of I/J and kills the other parts. If p is
// the only prime dividing n, then Ip = I.
    m:=n div p^Valuation(n,p);
    if m eq 1 then
        return I;
    end if;
    dI,MI:=zb_dM(I); // it computes the Z-basis of I, if needed
    dJ,MJ:=zb_dM(J);
    d:=LCM(dI,dJ);
    return Ideal(Order(I),hnf(VerticalJoin((d div dJ)*MJ,(m*(d div dI))*MI)),d : ZSpan, HNF);
end function;

intermediate_ideals_at_p:=function(Ip,J,p,Rs)
// Given fractional S-ideals J c Ip with [Ip:J] a power of the prime p, and the matrices Rs of ring
// generators of S (see minimal_intermediate_hnfs), returns the sequence of all the S-ideals K with
// J c K c Ip, starting with J. They are found level by level from J: the ideals of length t+1
// (the length of K/J) are the minimal ones over the ideals of length t (a module of finite length
// has a maximal submodule of length one less), so no ideal is found at two different levels. An
// ideal of length t+1 is found once for each of its maximal ideals containing J: the copies are
// recognized from their HNFs before an ideal is created. The key of a K is the HNF of D*K, for D =
// p times the denominator of Ip: an integer matrix, since K c Ip, and the denominator d (as in
// lattice_hnf) of a K found from M, p times the one of M, divides D (as M c Ip), so it is (D/d)*H,
// for H the HNF of d*K. It costs less than the hash of K (see hash_from_hnf), which normalizes d.
    S:=Order(J);
    D:=p*zb_dM(Ip); // it computes the Z-basis of Ip, if needed
    out:=[ J ];
    level:=[ J ];
    while #level gt 0 do
        seen:=AssociativeArray(PowerSequence(Integers()));
        next:=[];
        for M in level do
            Hs,ds:=minimal_intermediate_hnfs(Ip,M,Rs : primes:=[p]);
            for i in [1..#ds] do
                assert D mod ds[i] eq 0;
                h:=Eltseq(ds[i] eq D select Hs[i] else (D div ds[i])*Hs[i]);
                if not IsDefined(seen,h) then
                    seen[h]:=true;
                    Append(~next,Ideal(S,Hs[i],ds[i] : ZSpan, HNF));
                end if;
            end for;
        end for;
        out cat:=next;
        level:=next;
        vprintf IntermediateIdeals,2 : "IntermediateIdeals: p = %o, %o new ideals, %o in total\n",p,#next,#out;
    end while;
    return out;
end function;

combine_p_parts:=function(J,parts)
// Given a fractional S-ideal J, and for some primes p a sequence parts[i] of S-ideals K containing
// J with [K:J] a power of p (a different p for each i), returns the sequence of the sums of one
// ideal from each parts[i], starting with the sum of their first ideals. An S-ideal K containing
// J with [K:J] finite is the sum of the ideals K meet Ip, whose quotients by J are the p-parts of
// K/J (see p_part): so the sums of the intermediate ideals of the Ip are the intermediate ideals
// of I, each one once. A sum with J (the object) is the other summand, as an object.
    add:=function(K1,K2)
        if IsIdentical(K1,J) then
            return K2;
        elif IsIdentical(K2,J) then
            return K1;
        end if;
        H,d:=sum_of_lattices_hnf([K1,K2]);
        return Ideal(Order(J),H,d : ZSpan, HNF);
    end function;
    out:=[ J ];
    for part in parts do
        out:=[ add(K1,K2) : K2 in part, K1 in out ];
    end for;
    return out;
end function;

coprime_part:=function(c,ps)
// the part of the positive integer c coprime to the primes in ps
    for p in ps do
        c:=c div p^Valuation(c,p);
    end for;
    return c;
end function;

maximal_intermediate_ideals:=function(I,J,n)
// Given fractional S-ideals J c I with J ne I, and a non-negative integer n, returns the maximal
// (with respect to inclusion) S-ideals K with J c K c I, K ne I, such that [I:K] divides n, or all
// of them if n = 0 (_MaximalIntermediateIdeals). I/K is simple, so [I:K] = p^f for a prime p (see
// below): only the primes p dividing n are visited, and only the K with p^f dividing n are
// created. This is for _IntermediateIdealsOfIndex, which at each step needs only the K whose index
// divides a given integer. The K come prime by prime, in increasing order of p, and for each p in
// the order of MaximalSubmodules, which depends on the random state. If Index(I) is known, then
// Index(K) = Index(I)*p^f is set: it saves the determinant of each K.
    S:=Order(I);
    // If J c K c I is maximal then I/K is a simple module, that is, isomorphic to S/P for some
    // prime P of S. In particular, if p is the characteristic of S/P, then p*I c K c I.
    // Note that I/pI is an Fp-vector space.
    A:=Algebra(I);
    zbI:=ZBasis(I);
    zbJ:=ZBasis(J);
    max_ideals:={@ Universe({@ I @}) | @}; // not a null set: with n ne 0 it can stay empty
    // the matrices of ring generators of S on ZBasis(I): integral, since I is an S-ideal
    Rs:=[ crQZ(representation_matrix(zS,I)) : zS in Generators(S) ];
    for p in PrimeDivisors(Integers()!(Index(J)/Index(I))) do // the primes dividing [I:J]
        if n ne 0 and n mod p ne 0 then
            continue;
        end if;
        mp_in_I:=[ p*z : z in zbI ] cat zbJ; // Z-spans p*I+J
        // Qp = I/(p*I+J), an F_p-vector space: the images of the zbI[np[t]] form a basis, and Proj
        // gives the coordinates in it (see fp_quotient_data)
        Fp:=FiniteField(p);
        np,Proj:=fp_quotient_data(I,J,Fp);
        rk:=#np;
        // the K with [I:K] = p^f are needed only for f le e (f le rk always)
        e:=n eq 0 select rk else Valuation(n,p);
        // The S-module structure of Qp is realized over Fp: to find the (maximal) sub-S-modules, it
        // is enough to look at Qp as module over Fp[ai], for ring generators ai of S. The matrix of
        // ai on Qp has rows the coordinates of the ai*zbI[np[t]]: the rows np of the matrix of ai
        // on ZBasis(I), modulo p, times Proj.
        matrices:=[ ChangeRing(Matrix(Integers(),[ Eltseq(R[c]) : c in np ]),Fp)*Proj : R in Rs ];
        matrices:=Setseq(Seqset(matrices)); //possibly there are repetiions.
        Qp_Rmod:=RModule(matrices);
        max_Rmod:=MaximalSubmodules(Qp_Rmod);
        // K/(p*I+J) = max, so K is the Z-span of mp_in_I and lifts of a basis of max: no products
        // with ZBasis(S) are needed. [I:K] = [Qp:max] = p^(rk-Dimension(max)). The lift of a vector
        // v of Qp is sum_t v_t*zbI[np[t]] (Lnp: the coordinates in A of the zbI[np[t]]).
        Lnp:=MatrixAtoQ([ zbI[c] : c in np ]);
        lift:=func< vs | #vs eq 0 select [A|] else
                    MatrixQtoA(A,Matrix(Rationals(),[ [ Integers()!c : c in Eltseq(v) ] : v in vs ])*Lnp) >;
        for max in max_Rmod do
            f:=rk-Dimension(max);
            if f le e then
                H,d:=lattice_hnf(mp_in_I cat lift([ Qp_Rmod!b : b in Basis(max) ]));
                K:=Ideal(S,H,d : ZSpan, HNF);
                if assigned I`Index then
                    assert2 Index(K) eq I`Index*p^f; // computed from the Z-basis of K
                    K`Index:=I`Index*p^f;
                end if;
                Include(~max_ideals,K);
            end if;
        end for;
    end for;
    return max_ideals;
end function;

// The intermediate ideals are computed one prime at a time, and combined with combine_p_parts.
// The (K:K) = S are recognized one prime at a time too: (K:K) = S if and only if, for every prime
// l, the l-part of [(K:K):S] is trivial, and that l-part depends only on the localization of K at
// l. With n = [I:J], the localization of K at a prime p dividing n is the one of K meet Ip (see
// p_part), and at a prime l not dividing n it is the one of J (and of I). So (K:K) = S if and only
// if [(J:J):S] is coprime to n and, for every p dividing n, the p-part of [(Kp:Kp):S] is trivial,
// for Kp = K meet Ip: only the multiplicator rings of the intermediate ideals of the Ip are needed.
// The output ideals get S as their multiplicator ring.
// Possible future improvement: the p-part of [(Kp:Kp):S] is nontrivial if and only if t*Kp c Kp
// for some minimal overorder S[t] of S whose conductor (S:S[t]) is a prime above p (an overorder of
// S with nontrivial p-part, such as the p-part of (Kp:Kp), contains one). That is one product and
// one inclusion per minimal overorder instead of (Kp:Kp), here and in trivial_extension: the
// multiplicator rings take about 13% of the timing test IntermediateIdeals_7.3 (2026-12-03). It
// pays only when the minimal overorders of S at p are known (attribute S`MinimalOverOrders, see
// MinimalOverOrdersAtPrime): the intrinsics of this file do not compute them.

intermediate_ideals:=function(I,J,mr)
// Given fractional S-ideals J c I, returns all the S-ideals K with J c K c I (_IntermediateIdeals)
// if mr is false, and those with (K:K) = S if mr is true
// (_IntermediateIdealsWithPrescribedMultiplicatorRing).
    S:=Order(I);
    n:=Integers()!(Index(J)/Index(I)); // [I:J]
    ps:=PrimeDivisors(n);
    if mr and coprime_part(Index(MultiplicatorRing(J),S),ps) ne 1 then
        return {@ Universe({@ J @}) | @};
    end if;
    Rs:=[ RepresentationMatrix(a) : a in Generators(S) ]; // see minimal_intermediate_hnfs
    parts:=[];
    for p in ps do
        part:=intermediate_ideals_at_p(p_part(I,J,n,p),J,p,Rs);
        vprintf IntermediateIdeals,1 : "IntermediateIdeals: %o ideals at p = %o\n",#part,p;
        if mr then
            part:=[ K : K in part | Valuation(Index(MultiplicatorRing(K),S),p) eq 0 ];
            if #part eq 0 then
                return {@ Universe({@ J @}) | @};
            end if;
        end if;
        Append(~parts,part);
    end for;
    out:=combine_p_parts(J,parts);
    if mr then
        for i in [1..#out] do
            K:=out[i];
            if not assigned K`MultiplicatorRing then
                K`MultiplicatorRing:=S;
            end if;
        end for;
    end if;
    return {@ K : K in out @};
end function;

trivial_extension_at_p:=function(Ip,J,O)
// Given fractional S-ideals J c Ip with [Ip:J] a power of a prime, and an overorder O of S,
// returns the sequence of the S-ideals K with J c K c Ip and O*K = O*Ip, starting with Ip. They
// are found level by level from Ip, as maximal ideals: if O*K ne O*Ip, then the same holds for all
// the ideals contained in K, which are not visited. An ideal is found only at the level of the
// length of Ip/K (see intermediate_ideals_at_p).
    IpO:=ExtendToOverorder(Ip,O : Check:=false);
    out:={@ Ip @};
    level:={@ Ip @};
    while #level gt 0 do
        level:=&join[ maximal_intermediate_ideals(M,J,0) : M in level ];
        level:={@ K : K in level | ExtendToOverorder(K,O : Check:=false) eq IpO @};
        out join:=level;
        vprintf IntermediateIdeals,2 : "IntermediateIdeals: %o new ideals with trivial extension, %o in total\n",#level,#out;
    end while;
    return IndexedSetToSequence(out);
end function;

trivial_extension:=function(I,J,O,mr)
// Given fractional S-ideals J c I and an order O with S c O c (I:I), returns the S-ideals K with J
// c K c I and O*K = I (_IntermediateIdealsWithTrivialExtension), and (K:K) = S if mr is true
// (_IntermediateIdealsWithTrivialExtensionAndPrescribedMultiplicatorRing). As in
// intermediate_ideals, one prime p dividing [I:J] at a time: O*K and I agree locally at p if and
// only if O*Kp = O*Ip, for Kp = K meet Ip (they agree at the other primes, where Kp and Ip agree
// with J), and at the primes not dividing [I:J] O*K = O*J = O*I = I locally.
    S:=Order(I);
    n:=Integers()!(Index(J)/Index(I)); // [I:J]
    ps:=PrimeDivisors(n);
    if mr and coprime_part(Index(MultiplicatorRing(I),S),ps) ne 1 then
        return {@ Universe({@ J @}) | @};
    end if;
    parts:=[];
    for p in ps do
        part:=trivial_extension_at_p(p_part(I,J,n,p),J,O);
        vprintf IntermediateIdeals,1 : "IntermediateIdeals: %o ideals with trivial extension at p = %o\n",#part,p;
        if mr then
            part:=[ K : K in part | Valuation(Index(MultiplicatorRing(K),S),p) eq 0 ];
            if #part eq 0 then
                return {@ Universe({@ J @}) | @};
            end if;
        end if;
        Append(~parts,part);
    end for;
    if #ps eq 0 then // J = I
        out:=[ I ];
    else
        out:=combine_p_parts(J,parts);
        // out[1] is the sum of the first ideals of the parts: if they are the Ip, it is I, and the
        // output contains I itself, as when the ideals were found from I down
        if #out gt 0 and out[1] eq I then
            out[1]:=I;
        end if;
    end if;
    if mr then
        for i in [1..#out] do
            K:=out[i];
            if not assigned K`MultiplicatorRing then
                K`MultiplicatorRing:=S;
            end if;
        end for;
    end if;
    return {@ K : K in out @};
end function;
///# Intermediate fractional ideals
/// Let $I$ and $J$ be orders or fractional ideals in an étale algebra over $\mathbb{Q}$ satisfying $J \subseteq I$.
/// Since the quotient $I/J$ is finite, there are finitely many fractional ideals $K$ (over a fixed order) such that $J \subseteq K \subseteq I$.
/// The following intrinsic allow to compute them.
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns the minimal (with respect to inclusion) fractional $S$-ideals $K$ such that $J \subsetneq K \subseteq I$. Note that $J$ is never in the output.
intrinsic _MinimalIntermediateIdeals(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns the minimal (with respect to inclusion) fractional S-ideals K such that J subsetneq K subseteq I.
 Note that J is never in the output.}
    assert2 J subset I; // not a require: it costs an inclusion test, and these are called
                        // recursively
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    if J eq I then
        return {@ @};
    else
        // the sub-S-modules of an S-module over F_p are those over F_p[ai], for ring generators ai
        // of S (see minimal_intermediate_hnfs)
        Hs,ds:=minimal_intermediate_hnfs(I,J,[ RepresentationMatrix(a) : a in Generators(S) ]);
        min_ideals:={@ Ideal(S,Hs[i],ds[i] : ZSpan, HNF) : i in [1..#ds] @};
        // each K is an S-ideal: the ring generators of S have integral matrices on its Z-basis
        assert2 forall{ K : K in min_ideals | J subset K and K subset I and
                        forall{ a : a in Generators(S) | CanChangeRing(representation_matrix(a,K),Integers()) } };
        return min_ideals;
    end if;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$. They are produced recursively from the minimal ones. The output includes $I$ and $J$.
intrinsic _IntermediateIdeals(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns all the fractional S-ideals K such that J subseteq K subseteq I.
 They are produced recursively from the minimal ones.
 The output includes I and J.}
    require J subset I : "The ideal J needs to be inside I";
    require is_ideal_of(J,Order(I)) : "The ideals must be over the same order";
    return intermediate_ideals(I,J,false);
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$ and $(K:K)=S$. They are produced recursively from the minimal ones. The output includes $I$, if $(I:I)=S$, and $J$, if $(J:J)=S$.
intrinsic _IntermediateIdealsWithPrescribedMultiplicatorRing(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns all the fractional S-ideals K such that J subseteq K subseteq I and (K:K)=S.
They are produced recursively from the minimal ones.
The output includes I, if (I:I)=S, and J, if (J:J)=S.}
    require J subset I : "The ideal J needs to be inside I";
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    return intermediate_ideals(I,J,true);
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns the maximal (with respect to inclusion) fractional $S$-ideals $K$ such that $J \subseteq K \subsetneq I$. Note that $I$ is never in the output, while $J$ is in the output if and only if the $S$-module $I/J$ is simple, in which case the output consists only of $J$.
intrinsic _MaximalIntermediateIdeals(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns the maximal (with respect to inclusion) fractional S-ideals K such that J subseteq K subsetneq I.
 Note I is never in the output, while J is in the output if and only if the S-module I/J is simple, in which case the output consists only of J.
 }
    assert2 J subset I; // not a require: it costs an inclusion test, and these are called
                        // recursively
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    if J eq I then
        return {@ @};
    else
        return maximal_intermediate_ideals(I,J,0);
    end if;
end intrinsic;
// This combines the four intrinsics above
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$. There are 3 boolean parameters, and no more than one can be turned to `true`. If the parameter `Maximal` is `true` then the only the maximal intermediate ideals are returned. In particular, the output will not contain $I$. If the parameter `Minimal` is set to `true` then only the minimal intermediate ideals are returned. In particular the output will not contain $J$. If the parameter `PrescribedMultiplicatorRing` is set to `true` then the output will contain only the intermediate ideal $K$ satisfying $(K:K)=S$.
intrinsic IntermediateIdeals(I::AlgEtQIdl, J::AlgEtQIdl :
    Maximal := false,
    Minimal := false,
    PrescribedMultiplicatorRing := false) -> SetIndx[AlgEtQIdl]
    {Given fractional S-ideals I and J such that J subseteq I, returns all the fractional S-ideals K such that J subseteq K subseteq I.
    If Maximal is true, then the output contains only the maximal intermediate ideals.
    If Minimal is true, then the output contains only the minimal intermediate ideals.
    If PrescribedMultiplicatorRing is true, then the output contains only K such that (K:K)=S.
    Note that the output may contain I or J.
    The output is produced by recursively computing maximal or minimal intermediate ideals.}
    require not (Maximal and Minimal) : "Maximal and Minimal cannot be true at the same time";
    require not (Maximal and PrescribedMultiplicatorRing) : "Maximal and PrescribedMultiplicatorRing cannot be true at the same time";
    require not (Minimal and PrescribedMultiplicatorRing) : "Minimal and PrescribedMultiplicatorRing cannot be true at the same time";
    if Maximal then
        return _MaximalIntermediateIdeals(I,J);
    elif Minimal then
        return _MinimalIntermediateIdeals(I,J);
    elif PrescribedMultiplicatorRing then
        return _IntermediateIdealsWithPrescribedMultiplicatorRing(I,J);
    else
        return _IntermediateIdeals(I,J);
    end if;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ and an order $O$ such that
/// - $S \subseteq O$,
/// - $J \subseteq I$, and
/// - $O \subseteq (I:I)$,
/// returns all the fractional $S$-ideals $K$ such that
/// - $J \subseteq K \subseteq I$, and
/// - $O\cdot K = I$.
/// Note that the output always contains $I$.
/// The output is produced by recursively computing maximal intermediate ideals.
intrinsic _IntermediateIdealsWithTrivialExtension(I::AlgEtQIdl,J::AlgEtQIdl, O::AlgEtQOrd)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J and an order O such that
- S subseteq O,
- J subseteq I, and
- O subseteq (I:I),
returns all the fractional S-ideals K such that
- J subseteq K subseteq I, and
- O!!K = I.
Note that the output always contains I. The output is produced by recursively computing maximal intermediate ideals.}
    require J subset I : "The ideal J needs to be inside I";
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    require S subset O : "O is not an overorder of Order(I)";
    IO:=ExtendToOverorder(I,O : Check:=false);
    require RestrictToSuborder(IO,S : Check:=false) eq I : "I is not an O-ideal";
    return trivial_extension(I,J,O,false);
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ and an order $O$ such that
/// - $S \subseteq O$,
/// - $J \subseteq I$, and
/// - $O \subseteq (I:I)$,
/// returns all the fractional $S$-ideals $K$ satisfying
/// - $J \subseteq K \subseteq I$,
/// - $O\cdot K = I$, and
/// - $(K:K) = S$.
/// In particular, the output contains $I$ if and only if $O = (I:I) = S$. The output is produced by recursively computing maximal intermediate ideals.
intrinsic _IntermediateIdealsWithTrivialExtensionAndPrescribedMultiplicatorRing(I::AlgEtQIdl,J::AlgEtQIdl, O::AlgEtQOrd)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J and an order O such that
- S subseteq O,
- J subseteq I, and
- O subseteq (I:I),
returns all the fractional S-ideals K satisfying
- J subseteq K subseteq I,
- O!!K = I, and
- (K:K) = S.
In particular, the output contains I if and only if O = (I:I) = S. The output is produced by recursively computing maximal intermediate ideals.}
    require J subset I : "The ideal J needs to be inside I";
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    require S subset O : "O is not an overorder of Order(I)";
    require O subset MultiplicatorRing(I) : "I is not an O-ideal";
    return trivial_extension(I,J,O,true);
end intrinsic;
// This combines the two intrinsics above
/// Given fractional $S$-ideals $I$ and $J$ and an order $O$ such that
/// - $S \subseteq O$,
/// - $J \subseteq I$, and
/// - $O \subseteq (I:I)$,
/// returns all the fractional $S$-ideals $K$ such that
/// - $J \subseteq K \subseteq I$, and
/// - $O!!K = I$, and
/// If `PrescribedMultiplicatorRing` is `true`, then the output contains only $K$ such that $(K:K)=S$.
/// Note that the output may contain $I$.
/// The output is produced by recursively computing maximal intermediate ideals.
intrinsic IntermediateIdeals(I::AlgEtQIdl, J::AlgEtQIdl, O::AlgEtQOrd : PrescribedMultiplicatorRing := false) -> SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J and an order O such that
- S subseteq O,
- J subseteq I, and
- O subseteq (I:I),
returns all the fractional S-ideals K such that
- J subseteq K subseteq I, and
- O!!K = I, and
If PrescribedMultiplicatorRing is true, then the output contains only K such that (K:K)=S.
Note that the output may contain I.
The output is produced by recursively computing maximal intermediate ideals.}
    if PrescribedMultiplicatorRing then
        return _IntermediateIdealsWithTrivialExtensionAndPrescribedMultiplicatorRing(I, J, O);
    else
        return _IntermediateIdealsWithTrivialExtension(I, J, O);
    end if;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ satisfying $J \subseteq I$, and a positive integer $N$, returns all the fractional $S$-ideals $K$ such that:
/// - $J \subseteq K \subseteq I$, and
/// - $[I:K]=N$.
/// The output is produced by recursively computing the maximal ones.
intrinsic _IntermediateIdealsOfIndex(I::AlgEtQIdl,J::AlgEtQIdl,N::RngIntElt)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J satisfying J subseteq I, and a positive integer N, returns all the fractional S-ideals K such that
- J subseteq K subseteq I, and
- [I:K]=N.
The output is produced by recursively computing the maximal ones.}
    require J subset I : "The ideal J needs to be inside I";
    require N gt 0 : "N must be a strictly positive integer";
    S:=Order(I);
    require is_ideal_of(J,S) : "The ideals must be over the same order";
    // early exits
    if N eq 1 then
        return {@ I @};
    end if;
    if Index(I,J) eq N then
        return {@ J @};
    elif (Index(I,J) mod N) ne 0 then
        output:={@ Universe({@ I @}) | @}; //empty set
        return output;
    end if;
    // we start the recursion
    queue:={@ I @};
    output:={@ @};
    done:={@ @};
    while #queue gt 0 do
        // If K c M c I then [I:K] = [I:M]*[M:K]. So, if [I:K] does not divide N (for example, if
        // [I:K] gt N), then no K' c K has [I:K'] = N, and we want K neither in the output nor in
        // the queue. Hence, for each M of the queue, only the maximal K c M (containing J) with
        // [M:K] dividing N/[I:M] are computed: [M:K] is a power of a prime p, and only the p
        // dividing N/[I:M] are visited. If [I:K] divides N and K is maximal in M, then [M:K] =
        // [I:K]/[I:M] divides N/[I:M]: pot_new consists of the ideals of index dividing N of the
        // join of the _MaximalIntermediateIdeals(M,J).
        // No K of index N is lost: in a chain I = K_0 > K_1 > ... > K_r = K, with K_(i+1) maximal
        // in K_i (it contains J), each [I:K_i] divides [I:K] = N and is lt N for i lt r:
        // K_1,...,K_(r-1) enter the queue.
        pot_new:=&join[maximal_intermediate_ideals(M,J,N div Index(I,M)) : M in queue ];
        output join:={@ K : K in pot_new | Index(I,K) eq N @};
        done join:=queue;
        queue := {@ M : M in pot_new diff done | Index(I,M) lt N @};
    end while;
    return output;
end intrinsic;

///ditto
intrinsic IntermediateIdeals(I::AlgEtQIdl, J::AlgEtQIdl, N::RngIntElt) -> SetIndx[AlgEtQIdl]
{ " } // "
    // this is unique IntermediateIdeals intrinsic with this signature
    return _IntermediateIdealsOfIndex(I, J, N);
end intrinsic;
/* TESTS
    printf "### Testing IntermediateIdeals:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=x^3-100*x^2-100*x-100;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    O:=MaximalOrder(K);
    EO:=RestrictToSuborder(OneIdeal(O),E);
    ff:=Conductor(E);
    // _MinimalIntermediateIdeals
    mm:=IntermediateIdeals(EO, ff : Minimal:=true);
    printf ".";
    assert forall{I:I in mm | {@ I @} eq IntermediateIdeals(I,ff : Minimal:=true)};
    printf ".";
    // _IntermediateIdeals
    nn:=IntermediateIdeals(EO,ff);
    printf ".";
    assert mm subset nn;
    assert EO in nn;
    assert ff in nn;
    printf ".";
    // _IntermediateIdealsWithPrescribedMultiplicatorRing
    nn:=IntermediateIdeals(EO, ff : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),ExtendToMaximalOrder(ff) : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    assert ExtendToMaximalOrder(ff) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,OneIdeal(E) : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(E),ff : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    // _MaximalIntermediateIdeals
    mm:=IntermediateIdeals(EO,ff : Maximal:=true);
    assert forall{I:I in mm | {@ I @} eq IntermediateIdeals(EO,I : Maximal:=true)};
    printf ".";
    // _IntermediateIdealsWithTrivialExtension
    nn:=IntermediateIdeals(EO,ff,O);
    assert EO in nn;
    assert OneIdeal(E) in nn;
    printf ".";
    // _IntermediateIdealsWithTrivialExtensionAndPrescribedMultiplicatorRing
    nn:=IntermediateIdeals(EO,ff,O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,OneIdeal(E),O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),ExtendToMaximalOrder(ff),O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    printf ".";
    f:=x^4+291*x^3-988*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    O:=MaximalOrder(K);
    EO:=RestrictToSuborder(OneIdeal(O),E);
    ff:=Conductor(E);
    // _MinimalIntermediateIdeals
    mm:=IntermediateIdeals(EO,ff : Minimal:=true);
    printf ".";
    assert forall{I:I in mm | {@ I @} eq IntermediateIdeals(I,ff : Minimal:=true)};
    printf ".";
    nn:=IntermediateIdeals(EO,ff);
    printf ".";
    // [EO:ff] = 2^6*3^2*5^2: 57, 6 and 8 ideals at 2, 3 and 5, combined (as in the timing test
    // IntermediateIdeals_7.1)
    assert #nn eq 2736;
    assert mm subset nn;
    assert EO in nn;
    assert ff in nn;
    printf ".";
    // _IntermediateIdealsOfIndex: the ideals of index N are those of nn of index N. The search
    // meets ideals M with [EO:M] lt N not dividing N (e.g. of index 8 for N = 12, of index 4 or 9
    // for N = 30), which it does not keep in its queue: no ideal of index N is lost.
    for N in [12,30] do
        ii:=IntermediateIdeals(EO,ff,N);
        jj:={@ K : K in nn | Index(EO,K) eq N @};
        assert #ii eq #jj and forall{ K : K in ii | K in jj };
    end for;
    printf ".";
    nn:=IntermediateIdeals(EO,ff : PrescribedMultiplicatorRing:=true);
    assert #nn eq 120;
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),ExtendToMaximalOrder(ff) : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    assert ExtendToMaximalOrder(ff) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,OneIdeal(E) : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(E),ff : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    mm:=IntermediateIdeals(EO,ff : Maximal:=true);
    assert forall{I:I in mm | {@ I @} eq IntermediateIdeals(EO,I : Maximal:=true)};
    printf ".";
    nn:=IntermediateIdeals(EO,ff,O);
    assert #nn eq 480;
    assert EO in nn;
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,ff,O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,OneIdeal(E),O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),ExtendToMaximalOrder(ff),O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    printf ".";
    // The variants against their definitions, on fresh copies of the ideals (the outputs of the
    // variants with PrescribedMultiplicatorRing get S as multiplicator ring). The ideals are found
    // one prime at a time and combined, except for J = 2*EO and 3*EO: [EO:ff] = 2^2*5^2, [EO:6*EO]
    // = 2^3*3^3. For J = 2*EO, 3*EO and 6*EO, (J:J) = O is not E at 5 ([O:E] = 2*5), which does not
    // divide [EO:J]: no K has (K:K) = E.
    f:=x^3-100*x^2-100*x-100;
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    O:=MaximalOrder(A);
    EO:=RestrictToSuborder(OneIdeal(O),E);
    for J in [ Conductor(E), 2*EO, 3*EO, 6*EO ] do
        nn:=IntermediateIdeals(EO,J);
        fresh:=[ Ideal(E,ZBasis(K)) : K in nn ];
        assert #{ myHash(K) : K in fresh } eq #nn;
        assert forall{ i : i in [1..#nn] | myHash(fresh[i]) eq myHash(nn[i]) }; // E-ideals
        assert forall{ K : K in fresh | J subset K and K subset EO };
        // the recursion from the minimal ideals, all the primes at once
        rec:={@ J @};
        level:={@ J @};
        while #level gt 0 do
            level:=&join[ IntermediateIdeals(EO,M : Minimal:=true) : M in level ];
            rec join:=level;
        end while;
        assert #rec eq #nn and forall{ K : K in rec | K in nn };
        hs:=func< X | { myHash(K) : K in X } >;
        mins:=[ K : K in fresh | K ne J and not exists{ L : L in fresh | L ne J and L ne K and L subset K } ];
        assert hs(IntermediateIdeals(EO,J : Minimal:=true)) eq hs(mins);
        maxs:=[ K : K in fresh | K ne EO and not exists{ L : L in fresh | L ne EO and L ne K and K subset L } ];
        assert hs(IntermediateIdeals(EO,J : Maximal:=true)) eq hs(maxs);
        mr:=IntermediateIdeals(EO,J : PrescribedMultiplicatorRing:=true);
        assert hs(mr) eq hs([ K : K in fresh | MultiplicatorRing(K) eq E ]);
        assert (#mr eq 0) eq (J ne Conductor(E));
        te:=[ K : K in fresh | ExtendToMaximalOrder(K) eq ExtendToMaximalOrder(EO) ];
        assert hs(IntermediateIdeals(EO,J,O)) eq hs(te);
        assert hs(IntermediateIdeals(EO,J,O : PrescribedMultiplicatorRing:=true)) eq hs([ K : K in te | MultiplicatorRing(K) eq E ]);
    end for;
    // For E = Z[4i] in Q(i), (J:J) = O for J = 2*EO, and [O:E] = 4: the condition at the primes not
    // dividing [EO:J] holds, but every E-ideal K between 2*EO and EO has 2*O*K c K, so (K:K)
    // contains Z+2*O = Z[2i]: the part at 2 has no ideal.
    A:=EtaleAlgebra(x^2+16);
    E:=EquationOrder(A);
    O:=MaximalOrder(A);
    EO:=RestrictToSuborder(OneIdeal(O),E);
    assert #IntermediateIdeals(EO,2*EO) eq 5;
    assert #IntermediateIdeals(EO,2*EO : PrescribedMultiplicatorRing:=true) eq 0;
    assert #IntermediateIdeals(EO,2*EO,O : PrescribedMultiplicatorRing:=true) eq 0;
    printf ".";
    // the order O must be contained in (I:I) (the check was the other way round)
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); E:=Order([3*i]);
    I:=RestrictToSuborder(OneIdeal(O),E);
    _:=IntermediateIdeals(I,3*I,E : PrescribedMultiplicatorRing:=true); // E c (I:I) = O: valid
    failed:=false; try _:=IntermediateIdeals(OneIdeal(E),Conductor(E),O : PrescribedMultiplicatorRing:=true); catch e failed:=true; end try; assert failed;
    printf ".";
    // _IntermediateIdealsOfIndex computes in each M only the maximal K c M with [M:K] dividing
    // N/[I:M]. In E = Z[3w], with w^2+w+1 = 0, the prime above 2 has index 4 (2 is inert in Z[w]
    // and E is maximal at 2): it is skipped when 4 does not divide N/[I:M], e.g. at the first
    // step for N = 6 and 18, which have no ideals of index N. The ideals of index N are those of
    // IntermediateIdeals(I,N*I) of index N.
    A:=EtaleAlgebra(x^2+x+1); w:=PrimitiveElement(A); E:=Order([3*w]);
    I:=OneIdeal(E);
    for N in [6,12,18,36] do
        ii:=IntermediateIdeals(I,N*I,N);
        jj:={@ K : K in IntermediateIdeals(I,N*I) | Index(I,K) eq N @};
        assert #ii eq #jj and forall{ K : K in ii | K in jj };
        assert (#ii eq 0) eq (N in [6,18]);
    end for;
    printf ".";
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras. At level 1: at level 2 the
    // inclusion J subset I, asserted first, refuses it with its own message.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    I:=OneIdeal(EquationOrder(A)); J:=2*OneIdeal(EquationOrder(B));
    msg:="The ideals must be over the same order";
    SetAssertions(1);
    failed:=false; try _:=IntermediateIdeals(I,J : Minimal); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=IntermediateIdeals(I,J : Maximal); catch e failed:=msg in words(e); end try; assert failed;
    SetAssertions(2);
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

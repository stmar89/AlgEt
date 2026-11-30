/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////
freeze;
declare verbose IntermediateIdeals, 2;

import "Ord.m" : MatrixAtoQ, MatrixQtoA, representation_matrix, crQZ;
import "Quotients.m" : fp_quotient_data;
import "Idl.m" : CreateAlgEtQIdl;

lift_map:=function(A,Q,q)
// Given the quotient q:I->Q=I/J of fractional ideals in A, returns a function sending a sequence
// of elements of Q to a sequence of elements of I mapping onto them: the integer combinations of
// fixed lifts of the generators of Q, computed with one matrix product (instead of a preimage
// under q for each element).
    L:=MatrixAtoQ([ Q.j@@q : j in [1..Ngens(Q)] ]);
    return func< ys | #ys eq 0 select [A|] else MatrixQtoA(A,Matrix(Rationals(),[ Eltseq(y) : y in ys ])*L) >;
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
        // K/(p*I+J) = max, so K is the Z-span of mp_in_I and lifts of a basis of max: no
        // products with ZBasis(S) are needed. [I:K] = [Qp:max] = p^(rk-Dimension(max)). The lift
        // of a vector v of Qp is sum_t v_t*zbI[np[t]] (Lnp: the coordinates in A of the zbI[np[t]]).
        Lnp:=MatrixAtoQ([ zbI[c] : c in np ]);
        lift:=func< vs | #vs eq 0 select [A|] else
                    MatrixQtoA(A,Matrix(Rationals(),[ [ Integers()!c : c in Eltseq(v) ] : v in vs ])*Lnp) >;
        for max in max_Rmod do
            f:=rk-Dimension(max);
            if f le e then
                K:=CreateAlgEtQIdl(S, mp_in_I cat lift([ Qp_Rmod!b : b in Basis(max) ]) : ZSpan:=true);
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
    require S eq Order(J) : "The ideals must be over the same order";
    if J eq I then
        return {@ @};
    else
        Q,q:=Quotient(I,J);
        lift:=lift_map(Algebra(I),Q,q);
        zbJ:=ZBasis(J);
        min_ideals:={@ @};
        // Following code is based on the following Lemma.
        // LEMMA: Let M be a finite non-zero S-module (eg I/J). Let N be a minimal submodule of M
        // (non-zero, possibly N=M). Then there exists a prime number p dividing #M such that pN=0.
        // In particular, N is a submodule of the kernel Mp of the multiplication-by-p map on M.
        // PROOF: pN is a submodule of N. Since N is minimal pN=N or pN=0.
        // The first case occurs if p does not divide the order of N.
        // The second occurs if p divides the order of N.
        // QED
        for p in PrimeDivisors(#Q) do
            mp:=hom<Q->Q | x:->p*x>;
            Qp:=Kernel(mp);
            rk:=Ngens(Qp);
            assert #Qp eq p^rk;
            Fp:=FiniteField(p);
            // Note: Qp = Fp^rk as a vector space
            // So its S-module structure can be realized over Fp.
            // More precisely, given generators ai of S over Z, to find the (minimal) sub-S-modules,
            // it is enough to look at Qp as module over Fp[ai]. In matrices we store the matrix
            // representations of the action of the ZBasis of S on Qp.
            // ring generators of S suffice
            matrices:=[Matrix(Fp,[ Eltseq(Qp!(q(zS*(Qp.j@@q)))) : j in [1..Ngens(Qp)]]) : zS in Generators(S) ];
            matrices:=Setseq(Seqset(matrices)); //possibly there are repetiions.
            Qp_Rmod:=RModule(matrices);
            min_Rmod:=MinimalSubmodules(Qp_Rmod);
            // K/J = min, so K is the Z-span of ZBasis(J) and lifts of a basis of min: no products
            // with ZBasis(S) are needed
            min_ideals join:={@ CreateAlgEtQIdl(S, zbJ cat lift([ Q!(Qp!Eltseq(Qp_Rmod!b)) : b in Basis(min) ]) : ZSpan:=true)
                                    : min in min_Rmod @};
        end for;
        return min_ideals;
    end if;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$. They are produced recursively from the minimal ones. The output includes $I$ and $J$.
intrinsic _IntermediateIdeals(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns all the fractional S-ideals K such that J subseteq K subseteq I.
 They are produced recursively from the minimal ones.
 The output includes I and J.}
    require J subset I : "The ideal J needs to be inside I";
    require Order(I) eq Order(J) : "The ideals must be over the same order";
    queue:={@ J @};
    output:={@ J @};
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[_MinimalIntermediateIdeals(I,elt) : elt in queue ];
        output join:=pot_new;
        done join:=queue;
        queue := pot_new diff done;
    end while;
    return output;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns all the fractional $S$-ideals $K$ such that $J \subseteq K \subseteq I$ and $(K:K)=S$. They are produced recursively from the minimal ones. The output includes $I$, if $(I:I)=S$, and $J$, if $(J:J)=S$.
intrinsic _IntermediateIdealsWithPrescribedMultiplicatorRing(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns all the fractional S-ideals K such that J subseteq K subseteq I and (K:K)=S.
They are produced recursively from the minimal ones.
The output includes I, if (I:I)=S, and J, if (J:J)=S.}
    require J subset I : "The ideal J needs to be inside I";
    S:=Order(I);
    require S eq Order(J) : "The ideals must be over the same order";
    queue:={@ J @};
    if MultiplicatorRing(J) eq S then
        output:={@ J @};
    else
        output:={@  @};
    end if;
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[_MinimalIntermediateIdeals(I,elt) : elt in queue ];
        output join:={@ K : K in pot_new | not K in done and MultiplicatorRing(K) eq S @};
        done join:=queue;
        queue := pot_new diff done;
    end while;
    return output;
end intrinsic;
/// Given fractional $S$-ideals $I$ and $J$ such that $J \subseteq I$, returns the maximal (with respect to inclusion) fractional $S$-ideals $K$ such that $J \subseteq K \subsetneq I$. Note that $I$ is never in the output, while $J$ is in the output if and only if the $S$-module $I/J$ is simple, in which case the output consists only of $J$.
intrinsic _MaximalIntermediateIdeals(I::AlgEtQIdl,J::AlgEtQIdl)->SetIndx[AlgEtQIdl]
{Given fractional S-ideals I and J such that J subseteq I, returns the maximal (with respect to inclusion) fractional S-ideals K such that J subseteq K subsetneq I.
 Note I is never in the output, while J is in the output if and only if the S-module I/J is simple, in which case the output consists only of J.
 }
    assert2 J subset I; // not a require: it costs an inclusion test, and these are called
                        // recursively
    S:=Order(I);
    require S eq Order(J) : "The ideals must be over the same order";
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
    require S eq Order(J) : "The ideals must be over the same order";
    require S subset O : "O is not an overorder of Order(I)";
    IO:=O!!I;
    require S!!IO eq I : "I is not an O-ideal";
    queue:={@ I @};
    output:={@ I @};
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[_MaximalIntermediateIdeals(elt,J) : elt in queue ];
        pot_new:={@ K : K in pot_new | O!!K eq IO @}; //we keep only the ones with trivial extension
        output join:={@ K : K in pot_new | not K in done @};
        done join:=queue;
        // Note: if O!!K is not IO, then all the submodules of K will also not have trivial
        // extension IO. Hence we don't need to continue the recursion on K.
        queue := pot_new diff done;
    end while;
    return output;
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
    require S eq Order(J) : "The ideals must be over the same order";
    require S subset O : "O is not an overorder of Order(I)";
    IO:=O!!I;
    require O subset MultiplicatorRing(I) : "I is not an O-ideal";
    queue:={@ I @};
    if MultiplicatorRing(I) eq S then
        output:={@ I @};
    else
        output:={@ @};
    end if;
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[_MaximalIntermediateIdeals(elt,J) : elt in queue ];
        pot_new:={@ K : K in pot_new | O!!K eq IO @}; //we keep only the ones with trivial extension
        output join:={@ K : K in pot_new | not K in done and MultiplicatorRing(K) eq S @};
        done join:=queue;
        // Note: if O!!K is not IO, then all the submodules of K will also not have trivial
        // extension IO. Hence we don't need to continue the recursion on K.
        queue := pot_new diff done;
    end while;
    return output;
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
    require S eq Order(J) : "The ideals must be over the same order";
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
    EO:=E!!OneIdeal(O);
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
    nn:=IntermediateIdeals(OneIdeal(O),O!!ff : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    assert O!!ff in nn;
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
    nn:=IntermediateIdeals(OneIdeal(O),O!!ff,O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    printf ".";
    f:=x^4+291*x^3-988*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    O:=MaximalOrder(K);
    EO:=E!!OneIdeal(O);
    ff:=Conductor(E);
    // _MinimalIntermediateIdeals
    mm:=IntermediateIdeals(EO,ff : Minimal:=true);
    printf ".";
    assert forall{I:I in mm | {@ I @} eq IntermediateIdeals(I,ff : Minimal:=true)};
    printf ".";
    nn:=IntermediateIdeals(EO,ff);
    printf ".";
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
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),O!!ff : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    assert O!!ff in nn;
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
    assert EO in nn;
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,ff,O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(EO,OneIdeal(E),O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(E) in nn;
    printf ".";
    nn:=IntermediateIdeals(OneIdeal(O),O!!ff,O : PrescribedMultiplicatorRing:=true);
    assert OneIdeal(O) in nn;
    printf ".";
    // the order O must be contained in (I:I) (the check was the other way round)
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); E:=Order([3*i]);
    I:=E!!OneIdeal(O);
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
    SetAssertions(1);
    printf " all good!";
*/

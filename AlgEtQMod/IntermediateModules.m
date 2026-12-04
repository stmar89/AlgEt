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
// References cited in this file:
// [Mod] S. Marseglia, "Modules over orders, conjugacy classes of integral matrices, and abelian
//       varieties over finite fields", Res. Number Theory 11 (2025).

freeze;

declare verbose IntermediateModules, 2;

import "../AlgEtQ/Lattices.m" : MatrixAtoQ, MatrixQtoA;
import "Modules.m" : CreateAlgEtQMod;

lift_map:=function(V,Q,q)
// Given the quotient q:I->Q=I/J of modules in V, returns a function sending a sequence of elements
// of Q to a sequence of elements of I mapping onto them: the integer combinations of fixed lifts of
// the generators of Q, computed with one matrix product (as in IntermediateIdeals.m).
    L:=MatrixAtoQ([ Q.j@@q : j in [1..Ngens(Q)] ]);
    return func< ys | #ys eq 0 select [V|] else MatrixQtoA(V,Matrix(Rationals(),[ Eltseq(y) : y in ys ])*L) >;
end function;

/// Given $S$-modules $J \subseteq I$, returns the minimal (with respect to inclusion) $S$-modules $M$ such that $J \subsetneq M \subseteq I$. Note that $J$ is never in the output.
intrinsic MinimalIntermediateModules(I::AlgEtQMod,J::AlgEtQMod)->SetIndx[AlgEtQMod]
{Given S-modules J subset I, returns the minimal (with respect to inclusion) S-modules M such that J subsetneq M subset I. Note that J is never in the output.}
    assert2 J subset I; // not a require: it costs an inclusion test, and these are called
                        // recursively
    S:=Order(I);
    require S eq Order(J) : "The modules must be over the same order.";
    if J eq I then 
        return {@ @};
    else
        _,m:=UniverseAlgebra(I);
        Q,q:=Quotient(I,J);
        lift:=lift_map(Codomain(m),Q,q);
        zbJ:=ZBasis(J);
        min_mods:={@ @};
        // Following code is based on the following Lemma.
        // LEMMA: Let M be a finite S-module (eg I/J). Let N be a minimal submodule of M. 
        // Then there exists a prime number p dividing #M such that pN=0.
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
            // representations of the action of the generators of S on Qp (ring generators of S
            // suffice).
            matrices:=[Matrix(Fp,[ Eltseq(Qp!(q(m(zS)*(Qp.j@@q)))) : j in [1..Ngens(Qp)]]) : zS in Generators(S) ];
            matrices:=Setseq(Seqset(matrices)); // possibly there are repetitions.
            Qp_Rmod:=RModule(matrices);
            min_Rmod:=MinimalSubmodules(Qp_Rmod);
            // K/J = min, so K is the Z-span of ZBasis(J) and lifts of a basis of min: no products
            // with ZBasis(S) are needed
            min_mods join:={@ CreateAlgEtQMod(S,m, zbJ cat lift([ Q!(Qp!Eltseq(Qp_Rmod!b)) : b in Basis(min) ]) : ZSpan:=true)
                                    : min in min_Rmod @};
        end for;
        return min_mods;
    end if;
end intrinsic;

/// Given $S$-modules $J \subseteq I$, returns all the $S$-modules $K$ such that $J \subseteq K \subseteq I$. They are produced recursively starting from the minimal ones.
intrinsic IntermediateModules(I::AlgEtQMod,J::AlgEtQMod)->SetIndx[AlgEtQMod]
{Given S-modules J subset I, returns all the S-modules K such that J subset K subset I. They are produced recursively starting from the minimal ones.}
    V,m:=UniverseAlgebra(I);
    VJ,mJ:=UniverseAlgebra(J);
    require Order(I) eq Order(J) : "The modules must be over the same order.";
    require V eq VJ and forall{b : b in Basis(Algebra(Order(I))) | m(b) eq mJ(b)} : "The modules must be compatible.";
    require J subset I : "The module J must be contained in I.";
    queue:={@ J @};
    output:={@ J @};
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[MinimalIntermediateModules(I,elt) : elt in queue ];
        output join:=pot_new;
        done join:=queue;
        queue := pot_new diff done;
    end while;
    return output;
end intrinsic;

/// Given $S$-modules $J \subseteq I$, returns the maximal (with respect to inclusion) $S$-modules $K$ such that $J \subseteq K \subsetneq I$. Note that $I$ is never in the output, while $J$ is in the output if and only if the $S$-module $I/J$ is simple, in which case the output consists only of $J$.
intrinsic MaximalIntermediateModules(I::AlgEtQMod,J::AlgEtQMod)->SetIndx[AlgEtQMod]
{Given S-modules J subset I, returns the maximal (with respect to inclusion) S-modules K such that J subset K subsetneq I. Note that I is never in the output, while J is in the output if and only if the S-module I/J is simple, in which case the output consists only of J.}
    assert2 J subset I; // not a require: it costs an inclusion test, and these are called
                        // recursively
    S:=Order(I);
    require S eq Order(J) : "The modules must be over the same order.";
    if J eq I then
        return {@ @}; // as for the ideals: I is never in the output
    else
        // If J c K c I is maximal then I/K is a simple module, that is, isomorphic to S/P for some
        // prime P of S. In particular, if p is the characteristic of S/P, then p*I c K c I.
        // Note that I/pI is an Fp-vector space. The maximal K are found with the MeatAxe, as in
        // [Mod, Remark 3.3].
        _,m:=UniverseAlgebra(I);
        Q,q:=Quotient(I,J);
        lift:=lift_map(Codomain(m),Q,q);
        zbJ:=ZBasis(J);
        max_submod:={@ @};
        for p in PrimeDivisors(#Q) do
            mp:=[ p*(Q.j) : j in [1..Ngens(Q)] ];
            mp_in_I:=lift(mp) cat zbJ; // Z-spans p*I+J
            Qp,qp:=quo<Q|mp>;
            rk:=Ngens(Qp);
            assert #Qp eq p^rk;
            Fp:=FiniteField(p);
            // Note: Qp = Fp^rk as a vector space
            // So its S-module structure can be realized over Fp.
            // More precisely, given generators ai of S over Z, to find the (minimal) sub-S-modules,
            // it is enough to look at Qp as module over Fp[ai]. In matrices we store the matrix
            // representations of the action of the generators of S on Qp (ring generators of S
            // suffice).
            matrices:=[Matrix(Fp,[ Eltseq(qp(q(m(zS)*(Qp.j@@qp@@q)))) : j in [1..Ngens(Qp)]]) : zS in Generators(S) ];
            matrices:=Setseq(Seqset(matrices)); // possibly there are repetitions.
            Qp_Rmod:=RModule(matrices);
            max_Rmod:=MaximalSubmodules(Qp_Rmod);
            // K/(p*I+J) = max, so K is the Z-span of mp_in_I and lifts of a basis of max: no
            // products with ZBasis(S) are needed
            max_submod join:={@ CreateAlgEtQMod(S,m, mp_in_I cat lift([ (Qp!Eltseq(Qp_Rmod!b))@@qp : b in Basis(max) ]) : ZSpan:=true)
                                    : max in max_Rmod @};
        end for;
        return max_submod;
    end if;
end intrinsic;

/// Given $S$-modules $J \subseteq I$ and an overorder $O$ of $S$ such that $I$ is an $O$-module (that is, $IO=I$), returns all the $S$-modules $N$ such that $J \subseteq N \subseteq I$ and $NO=I$. They are produced recursively starting from the maximal ones, as in Remark 3.3 of S. Marseglia, "Modules over orders, conjugacy classes of integral matrices, and abelian varieties over finite fields", Res. Number Theory 11 (2025).
intrinsic IntermediateModulesWithTrivialExtension(I::AlgEtQMod,J::AlgEtQMod,O::AlgEtQOrd)->SetIndx[AlgEtQMod]
{Given S-modules J subset I and an overorder O of S such that I is an O-module (that is, IO=I), returns all the S-modules N such that J subset N subset I and NO=I. They are produced recursively starting from the maximal ones, as in Remark 3.3 of S. Marseglia, "Modules over orders, conjugacy classes of integral matrices, and abelian varieties over finite fields", Res. Number Theory 11 (2025).}
    V,m:=UniverseAlgebra(I);
    VJ,mJ:=UniverseAlgebra(J);
    S:=Order(I);
    require S eq Order(J) : "The modules must be over the same order.";
    require V eq VJ and forall{b : b in Basis(Algebra(S)) | m(b) eq mJ(b)} : "The modules must be compatible.";
    require J subset I : "The module J must be contained in I.";
    require S subset O : "The order O must contain the order of I."; 
    IO:=O!!I;
    require S!!IO eq I : "I must be an O-module.";
    queue:={@ I @};
    output:={@ I @};
    done:={@ @};
    while #queue gt 0 do
        pot_new:=&join[MaximalIntermediateModules(elt,J) : elt in queue ];
        pot_new:={@ K : K in pot_new | O!!K eq IO @}; // only the ones with trivial extension.
        output join:=pot_new;
        done join:=queue;
        // Note: if O!!K is not IO then every submodule of K will also not have trivial extension.
        // Hence such K's can be excluded from the recursion [Mod, Remark 3.3].
        queue := pot_new diff done;
    end while;
    return output;
end intrinsic;

/* TESTS
    // see also all_tests_AlgEtQMod.m

    printf "### Testing IntermediateModules:";
    //AttachSpec("../spec");
    //AttachSpec("../specMod");
    //AttachSpec("../specMtrx");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    K1:=NumberField(x^2+5);
    K:=EtaleAlgebra([K1]);
    E:=EquationOrder(K);
    V1:=EtaleAlgebra([K1,K1]);
    V2:=EtaleAlgebra([K1,K1]); // isomorphic to V1, but a different algebra
    m1:=NaturalAction(K,V1);
    m2:=NaturalAction(K,V2);
    M1:=Module(E,m1,[ V1!<K1!1,K1!0>, V1!<K1!0,K1!1> ]);
    N1:=Module(E,m1,[ V1!<K1!2,K1!0>, V1!<K1!0,K1!2> ]);
    N2:=Module(E,m2,[ V2!<K1!2,K1!0>, V2!<K1!0,K1!2> ]);
    IM:=IntermediateModules(M1,N1);
    assert M1 in IM and N1 in IM and forall{ L : L in IM | N1 subset L and L subset M1 };
    printf ".";
    // modules in different algebras are not compatible
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    test:=false;
    try
        _:=IntermediateModules(M1,N2);
    catch err
        test:="must be compatible" in Join(Split(err`Object," \n")," ");
    end try;
    assert test;
    printf ".";
    // as for the ideals, I is never among its maximal intermediate modules
    assert #MaximalIntermediateModules(M1,M1) eq 0 and #MinimalIntermediateModules(M1,M1) eq 0;
    assert forall{ L : L in MaximalIntermediateModules(M1,N1) | L ne M1 };
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/

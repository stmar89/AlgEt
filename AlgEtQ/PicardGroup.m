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
// [HPP] F. Hess, S. Pauli, M. E. Pohst, "Computing the multiplicative group of residue class
//       rings", Math. Comp. 72 (2003).
// [ICM] S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101
//       (2020).
// [KP] J. Klüners, S. Pauli, "Computing residue class rings and Picard groups of orders", J.
//      Algebra 292 (2005).



freeze;

declare verbose AlgEtQPicardGroup, 3;
declare verbose ResidueRingUnits, 3;

// Who writes what:
//  - PicardGroup and UnitGroup: the intrinsics with the same names, as <group, map, GRH>, where GRH
//    says whether GRH was assumed (see valid_for). The helpers that compute them return values and
//    store nothing. For a maximal order, PicardGroup stores <group, map, GRH, small_log>, where
//    small_log is the discrete logarithm without SmallRepresentative (see picard_group_maximal),
//    used by the Picard groups of the non-maximal orders; the other readers use the first three
//    entries.
//  - conductor_sequence: the function conductor_sequence (see conductor_sequence_fmt).
import "Lattices.m" : all_in, crQZ, crZQ, MatrixAtoQ;
import "Idl.m" : all_but_one, is_ideal_of;

declare attributes AlgEtQOrd: PicardGroup,
                              UnitGroup,
                              conductor_sequence;

// Who writes what:
//  - residue_class_ring_unit_subgroup_generators: ResidueRingUnitsSubgroupGenerators;
//  - ResidueRingUnits: the intrinsic ResidueRingUnits, as <group, map>;
//  - SmallPowers: small_power; small_prod_cache: small_prod_of_powers; compact_powers:
//    compact_power.
declare attributes AlgEtQIdl: residue_class_ring_unit_subgroup_generators,
                              ResidueRingUnits,
                              SmallPowers,
                              small_prod_cache,
                              compact_powers;

///# Picard group and unit group
/// Let $R$ be an order in an étale algebra $A$ over $\mathbb{Q}$ with maximal order $\mathcal{O}_A$.
/// We say that two fractional $R$-ideals $I$ and $J$ are `isomorphic` if there exists a unit $a\in A$ such that $I=aJ$. Observe that this happens if and only if $I$ and $J$ are isomorphic as $R$-modules.
/// We refer to the isomorphism class $[I]$ of $I$ as its `ideal class`.
///
/// The set of ideal classes of invertible fractional $R$-ideals forms a group under the operation induced by ideal multiplication. This group is called the `Picard group` of $R$ and denoted $\mathrm{Pic}(R)$.
///
/// If $K_1\times \ldots \times K_n$ are the components of $A$ then $\mathrm{Pic}(\mathcal{O}_A) = \prod_{i=1}^n\mathrm{Cl}(\mathcal{O}_{K_i})$, where $\mathrm{Cl}(\mathcal{O}_{K_i})$ is the class group of the number field $K_i$.
/// Also, the unit group $\mathcal{O}_A^\times$ of $\mathcal{O}_A$ satisfies $\mathcal{O}_A^\times = \mathcal{O}_{K_1}^\times \times \ldots \times \mathcal{O}_{K_n}^\times$.
///
/// The Picard group and the unit group of the order $R$ can be computed using the well-known exact sequence (see Remark 3.8 of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020), and, for orders in number fields, Theorem 5.6 and Proposition 6.2 of J. Klüners, S. Pauli, "Computing residue class rings and Picard groups of orders", J. Algebra 292 (2005)):
/// ```math
/// 1 \to R^\times \to \mathcal{O}_A^\times \to \dfrac{\left( \mathcal{O}_A/\mathfrak{f} \right)^\times}{\left( R/\mathfrak{f} \right)^\times} \to \mathrm{Pic}(R)\to \mathrm{Pic}(\mathcal{O}_A) \to 1,
/// ```
/// where $\mathfrak{f}$ is the conductor of $R$, the first, second and third map are the natural maps, the fourth is induced by $a \mapsto (a\mathcal{O}_A \cap R)$ and the last one is induced by the extension map $I \mapsto I\mathcal{O}_A$.
///
/// The middle term of the sequence, $R^\times$ and $\mathrm{Pic}(R)$ are computed as in Sections 7 and 8 of the paper of Klüners and Pauli, whose methods extend word by word to étale algebras (see Remark 3.8 of the paper of Marseglia): $(R/\mathfrak{f})^\times$ is computed as a subgroup of $(\mathcal{O}_A/\mathfrak{f})^\times$, $R^\times$ as the kernel of the third map, and $\mathrm{Pic}(R)$ from the sequence, with the fourth map. The group $(\mathcal{O}_A/\mathfrak{f})^\times$ is the product of the groups of the components of $\mathcal{O}_A$, computed by `RayResidueRing` (see F. Hess, S. Pauli, M. E. Pohst, "Computing the multiplicative group of residue class rings", Math. Comp. 72 (2003)).
///
/// The intrinsic `IsIsomorphic` uses that two fractional ideals $I$ and $J$ are isomorphic if and only if they are weakly equivalent (see the chapter on weak equivalence classes) and $(I:J)$ is a principal ideal of their multiplicator ring (Corollary 4.5 of the paper of Marseglia).
///
/// The following intrinsics allow one to compute all the elements of the sequence.
/// If one wants to perform the computation under the GRH bound one has to use the parameter `GRH`: the class groups of the number fields are otherwise computed unconditionally (`Proof:="Full"`), also after `SetClassGroupBounds("GRH")`.



into_order:=function(S, J)
// Given an order S and a fractional ideal J in the same algebra, returns a function which sends an
// element x of S + J to an element of S congruent to x modulo J, and any other element to itself.
// Let C be the matrix whose rows are the absolute coordinates of the Z-bases of S and of J, times
// their common denominator d, and U*C = H its HNF: the first n rows of H (n the dimension) are a
// Z-basis of S + J, and the other rows are zero. If d*x = c*H, then x = (c*U)*C/d, and the first n
// entries of c*U are the coordinates, with respect to the Z-basis of S, of an element of S which
// is congruent to x modulo J. The Z-basis of S is kept here: the stored one can be replaced later
// (see ZBasisLLL).
    zS:=ZBasis(S);
    n:=#zS;
    C:=VerticalJoin(MatrixAtoQ(zS),MatrixAtoQ(ZBasis(J)));
    d:=LCM([ Denominator(e) : e in Eltseq(C) ]);
    H,U:=HermiteForm(crQZ(d*C)); // U*crQZ(d*C) eq H
    Hinv:=crZQ(RowSubmatrix(H,1,n))^-1;
    U:=crZQ(RowSubmatrix(U,1,n));
    return function(x)
        c:=d*Vector(Rationals(),AbsoluteCoordinates(x))*Hinv;
        if exists{ e : e in Eltseq(c) | Denominator(e) ne 1 } then
            return x; // x is not in S + J
        end if;
        return DotProduct(Eltseq(c*U)[1..n],zS);
    end function;
end function;

/// Given an order $S$ and an integral $S$-ideal $I$ which is the intersection of $S$ with an ideal of the maximal order $\mathcal{O}$, that is, $I = S \cap I\mathcal{O}$ (for example, an ideal of $\mathcal{O}$ contained in $S$, such as the conductor of $S$, or a prime of $S$), returns the group $(S/I)^\times$ and a map to the algebra, which sends each element of $(S/I)^\times$ to a representative in $S$. If $S$ is maximal, the group is computed component by component by `RayResidueRing`. If $S$ is not maximal, then $(S/I)^\times$ is returned as a subgroup of $(\mathcal{O}/I\mathcal{O})^\times$, and the map is defined on $(\mathcal{O}/I\mathcal{O})^\times$.
intrinsic ResidueRingUnits(S::AlgEtQOrd,I::AlgEtQIdl) -> GrpAb,Map
{Given an order S and an integral S-ideal I which is the intersection of S with an ideal of the maximal order O, that is, I = S meet IO (for example, an ideal of O contained in S, such as the conductor of S, or a prime of S), returns the group (S/I)^* and a map to the algebra, which sends each element of (S/I)^* to a representative in S. If S is maximal, the group is computed component by component by RayResidueRing. If S is not maximal, then (S/I)^* is returned as a subgroup of (O/IO)^*, and the map is defined on (O/IO)^*.}
    // the attribute is stored in I, hence for Order(I) only: the order is checked also on cached
    // calls
    require is_ideal_of(I,S) : "I must be an S-ideal.";
    if not assigned I`ResidueRingUnits then
        require I subset OneIdeal(S) : "I must be an integral S-ideal.";
        // The maximal order is needed below in both cases (its components, or O itself): computed
        // first, so that IsMaximal is only a comparison (see IsMaximal).
        _:=MaximalOrder(Algebra(S));
        // What is needed is I = S meet IO, which makes the map (S/I)^* -> (O/IO)^* injective (see
        // below). The first check, I an ideal of O (its multiplicator ring is O) contained in S,
        // implies the second one, and it is the typical case (PicardGroup and IsPrincipal call
        // ResidueRingUnits(O,FO), for the extension FO of the conductor, whose multiplicator ring
        // is stored): it only reads stored attributes, so it is almost free, while the second
        // check computes an intersection.
        known_O_ideal:=assigned I`MultiplicatorRing and IsMaximal(I`MultiplicatorRing);
        require known_O_ideal or OneIdeal(S) meet (S!!ExtendToMaximalOrder(I)) eq I : "I must be the intersection of S with an ideal of the maximal order.";
        maximal_order_case:=function(S,I)
        // if S is maximal: (S/I)^* is the product of the groups (O_L/I_L)^* of the components, each
        // computed by Magma's RayResidueRing. For the methods see [HPP]: by the end of [HPP,
        // Section 6], Magma combines those of [HPP, Sections 3 and 4].
            vprintf ResidueRingUnits,2 : "ResidueRingUnits, maximal_order_case\n";
            test,I_asProd:=IsProductOfIdeals(I);
            assert test;
            A:=Algebra(S);
            n:=#I_asProd;
            _,embs:=Components(A);
            ray_res_rings:=[];
            ray_res_rings_maps:=[**];
            for i in [1..n] do
                vprintf ResidueRingUnits,2 : "ResidueRingUnits, maximal_order_case: %o-th/%o component...",i,n;
                IL:=I_asProd[i];
                OL:=Order(IL);
                assert IsMaximal(OL);
                vprintf ResidueRingUnits,2 : "...RayResidueRing...";
                R,r:=RayResidueRing(IL);
                vprintf ResidueRingUnits,2 : "...done\n";
                assert2 forall{ i : i,j in [1..Ngens(R)] | r(R.i+R.j) - r(R.i)*r(R.j) in IL };
                assert2 forall{ i : i in [1..Ngens(R)] | r(R.i) in OL };
                Append(~ray_res_rings,R);
                Append(~ray_res_rings_maps,r);
            end for;
            D,mRD,mDR:=DirectSum(ray_res_rings);
            vprintf ResidueRingUnits,2 : "ResidueRingUnits, maximal_order_case: DirectSum done\n";

            map_ResRing_S:=function(x)
                return &+[embs[i](ray_res_rings_maps[i](mDR[i](x))) : i in [1..n]];
            end function;

            map_S_ResRing:=function(y)
                comp:=Components(y);
                assert #ray_res_rings_maps eq #comp;
                return &+[mRD[i](comp[i]@@ray_res_rings_maps[i]) : i in [1..n]];
            end function;

            map:=map<D -> A | x:->map_ResRing_S(x) , y:->map_S_ResRing(y) >;
            vprintf ResidueRingUnits,2 : "ResidueRingUnits, maximal_order_case: map done\n";
            assert2 forall{ gen : gen in Generators(D) | (map(gen))@@map eq gen };
            assert2 forall{ gen : gen in Generators(D) | (map(gen)) in S };
            assert2 forall{ i : i,j in [1..Ngens(D)] | map(D.i+D.j) - map(D.i)*map(D.j) in I};
            return D,map;
        end function;

        if IsMaximal(S) then
            D,map:=maximal_order_case(S,I);
            I`ResidueRingUnits:=<D,map>;
        else
            OO:=MaximalOrder(Algebra(S));
            IOO:=ExtendToMaximalOrder(I);
            // (OO/IOO)^* from the intrinsic, which stores it in IOO = I`ExtensionToMaximalOrder
            // (see ExtendToMaximalOrder): for the conductor F, PicardGroup and IsPrincipal ask for
            // the same group, ResidueRingUnits(O,FO) with FO = ExtendToMaximalOrder(F), so
            // RayResidueRing is computed once
            O_I,map:=ResidueRingUnits(OO,IOO);
            // (S/I)^* is the subgroup of (OO/IOO)^* generated by the classes of the generators of
            // (S/I)^*: the map (S/I)^* -> (OO/IOO)^* is injective since IOO meet S = I (required
            // above; [KP, Proposition 7.1], there locally at a prime). This is the second method of
            // [KP, Section 7] to compute (S/I)^*.
            gens:=ResidueRingUnitsSubgroupGenerators(I);
            assert2 forall{ g : g in gens | map(g@@map)-g in IOO };
            gens:=[ g@@map : g in gens ];
            D:=sub<O_I | gens >;
            if not known_O_ideal and Index(IOO) ne Index(I) then
                // I is not an ideal of OO: the representatives in OO given by map are congruent
                // modulo IOO, and not modulo I, to elements of S, and they need not be in S. For
                // the elements of D they are replaced by elements of S (see into_order), which are
                // then made small modulo I.
                to_S:=into_order(S,IOO);
                mOO:=map;
                map:=map< O_I -> Algebra(S) | x:->ShortElementModulo(to_S(mOO(x)),I), y:->y@@mOO >;
            end if;
            I`ResidueRingUnits:=<D,map>;
        end if;
        assert2 forall{ gen : gen in Generators(D) | (map(gen))@@map eq gen };
        assert2 forall{ gen : gen in Generators(D) | map(gen) in S };
        assert2 forall{ i : i,j in [1..Ngens(D)] | map(D.i+D.j) - map(D.i)*map(D.j) in I};
    end if;
    return Explode(I`ResidueRingUnits);
end intrinsic;

///ditto
intrinsic ResidueRingUnits(I::AlgEtQIdl) -> GrpAb,Map
{Given an integral ideal I of an order S which is the intersection of S with an ideal of the maximal order O, that is, I = S meet IO (for example, an ideal of O contained in S, such as the conductor of S, or a prime of S), returns the group (S/I)^* and a map to the algebra, which sends each element of (S/I)^* to a representative in S. If S is maximal, the group is computed component by component by RayResidueRing. If S is not maximal, then (S/I)^* is returned as a subgroup of (O/IO)^*, and the map is defined on (O/IO)^*.}
    return ResidueRingUnits(Order(I),I);
end intrinsic;

/// Given an integral $S$-ideal $F$ which is the intersection of $S$ with an ideal of the maximal order $\mathcal{O}$ of the algebra, that is, $F = S \cap F\mathcal{O}$ (for example, an ideal of $\mathcal{O}$ contained in $S$, such as the conductor of $S$, or a prime of $S$), returns a set of elements of $S$ whose classes generate $(S/F)^\times$. They are computed prime by prime.
intrinsic ResidueRingUnitsSubgroupGenerators(F::AlgEtQIdl) -> SetEnum[AlgEtQElt]
{Given an integral S-ideal F which is the intersection of S with an ideal of the maximal order O of the algebra, that is, F = S meet FO (for example, an ideal of O contained in S, such as the conductor of S, or a prime of S), returns a set of elements of S whose classes generate (S/F)^*. They are computed prime by prime.}
    if not assigned F`residue_class_ring_unit_subgroup_generators then
        S:=Order(F);
        A:=Algebra(S);
        // the maximal order is needed below: computed first, so that IsMaximal is only a comparison
        // (see IsMaximal)
        O:=MaximalOrder(A);
        Fm:=ExtendToMaximalOrder(F);
        // What the method below needs is F = S meet FO, with FO = Fm = F*O: see the exponent m
        // below. The first check, F an ideal of O (its multiplicator ring is O) contained in S,
        // implies the second one, and it is the typical case (PicardGroup and IsPrincipal call this
        // intrinsic with the conductor, whose multiplicator ring is stored): it only reads stored
        // attributes, so it is almost free, while the second check computes an intersection.
        require (F subset OneIdeal(S) and assigned F`MultiplicatorRing and IsMaximal(F`MultiplicatorRing)) or OneIdeal(S) meet (S!!Fm) eq F : "F must be the intersection of its order with an ideal of the maximal order.";
        // The method of [KP, Section 7]: (S/F)^* is the product of the groups (S_P/F_P)^* for the
        // primes P of S containing F ([KP, Theorem 4.1]), and (S_P/F_P)^* is generated by a lift of
        // a generator of (S/P)^* and by generators of (1+P)/(1+P^2), (1+P^2)/(1+P^4), ..., up to a
        // power P^m contained in F locally at P ([KP, Lemma 4.3 (ii)] and the text after [KP, Lemma
        // 7.4]). By [KP, Lemma 4.3 (iii)], (1+P^b)/(1+P^(2b)) is isomorphic to P^b/P^(2b), hence it
        // is generated by the elements 1+x for x in a Z-basis of P^b (the chain P, P^2, P^4, ... of
        // the quadratic method of [HPP, Section 4]). Each generator is chosen congruent to 1 modulo
        // the powers of the other primes, by the Chinese remainder theorem, as in [KP, Algorithm
        // 4.4]. All of them are computed in S, from ideals of S: they are elements of S.
        l:=Factorization(Fm);
        // the primes of S below the primes of O in the factorization, which are the primes of S
        // containing F (F is in P if and only if Fm is in a prime of O above P): PrimeBelow returns
        // the stored primes of S, already marked as prime, so their residue fields are computed
        // once (and IsPrime is not needed)
        l2:=[ <PrimeBelow(S,x[1]),x[2]>: x in l];
        primes:={x[1]:x in l2};
        // The exponent m of P, the second entry of its pair: the largest exponent in Fm = F*O of a
        // prime of O above P. Then P^m*O is contained in Fm locally at P: m is at least the largest
        // ceil(m_Q/e_Q) over the primes Q of O above P, with m_Q and e_Q the exponents of Q in Fm
        // and in P*O, which is the smallest such exponent (the proof of [KP, Lemma 7.4]). Hence P^m
        // is contained in S meet Fm = F locally at P.
        primes:=[<x, Maximum([y[2]: y in l2 |y[1] eq x])>:x in primes];
        primes_powers:=[ p[1]^p[2] : p in primes ];
        // rests[i] is the intersection of the prime powers other than the i-th (they are coprime,
        // so meet is the product, and it is faster), from the prefixes and the suffixes: see
        // all_but_one
        rests:=all_but_one(primes_powers,func< I,J | I meet J >,OneIdeal(S));
        elts:={};
        for i->a in primes do
            a1a2:=primes_powers[i];
            idp:=a[1];
            rest:=rests[i];
            //Compute primitive elt for residue field
            c:=PrimitiveElementResidueField(idp);
            e1:=ChineseRemainderTheorem(a1a2,rest,One(A),Zero(A));
            // e2 = 1-e1 is 0 modulo a1a2 and 1 modulo rest: no second CRT is needed
            e2:=One(A)-e1;
            c:=c*e1+e2;
            // the previous is equivalent to the following, but faster since we can 'reuse' e1 and
            // e2 later.
            //c:=ChineseRemainderTheorem(a1a2,rest,c,One(A));
            assert2 c - ChineseRemainderTheorem(a1a2,rest,c,One(A)) in a1a2*rest;
            assert2 c - One(A) in rest;
            Include(~elts,c);
            b:=1;
            while b lt a[2] do
                M:=ZBasis(idp);
                M:=[1+x:x in M];
                for elt in M do
                    c:=elt*e1+e2;
                    // equivalent to:
                    //c:=ChineseRemainderTheorem((a1a2),rest,elt,One(A));
                    assert2 c - ChineseRemainderTheorem(a1a2,rest,elt,One(A)) in a1a2*rest;
                    Include(~elts,c);
                end for;
                b:=b*2;
                idp:=idp^2;
            end while;
        end for;
        assert2 forall{x : x in elts | x in S and not x in F};
        F`residue_class_ring_unit_subgroup_generators:=elts;
        vprintf AlgEtQPicardGroup, 2 :"residue_class_ring_unit_subgroup_generators:\n  elts = %o\n",PrintSeqAlgEtQElt(Setseq(elts));
    end if;
    return F`residue_class_ring_unit_subgroup_generators;
end intrinsic;

class_group_internal:=function(OL, proof)
// ClassGroup of the maximal order OL of a number field, with the parameter Proof (proof = "GRH" or
// "Full"). The orders of quadratic fields (type RngQuad, e.g. MaximalOrder(QuadraticField(d))) do
// not accept the parameter: Magma computes their class groups with binary quadratic forms.
    if Type(OL) eq RngQuad then
        return ClassGroup(OL);
    end if;
    return ClassGroup(OL : Proof := proof);
end function;


//------------
// Helpers: caches and GRH, closest vectors, invertible ideals
//------------

valid_for:=function(cached_GRH, GRH)
// Whether a stored result, computed with the parameter GRH equal to cached_GRH, can be returned
// when GRH is asked: a result computed without assuming GRH holds also under GRH, while one
// computed under GRH is computed again when it is asked without GRH.
    return GRH or not cached_GRH;
end function;

closest_vector_data:=function(M)
// Given an integer matrix M with linearly independent rows, returns <L,T>, where L is the lattice
// spanned by the rows of M with the LLL-reduced basis T*M: see closest_vector_coefficients.
    Lmat,T:=LLL(M); // Lmat = T*M
    return <LatticeWithBasis(Lmat),T>;
end function;

closest_vector_coefficients:=function(lat, v)
// Given <L,T> as returned by closest_vector_data(M), and a vector v, returns the integer
// coefficients c such that c*M is a closest vector to v in the lattice spanned by the rows of M.
    return Eltseq(Vector(Coordinates(ClosestVector(lat[1],v)))*lat[2]);
end function;

two_generated_invertible:=function(I, S)
// Given an invertible fractional S-ideal I, marks it as invertible with multiplicator ring S,
// stores two generators of it (see TwoGeneratingSet), and returns it.
    assert2 IsInvertible(I); // test using colon ideal
    I`IsInvertible:=true;
    I`MultiplicatorRing:=S;
    TwoGeneratingSet(I);
    return I;
end function;

//------------
// Small representatives of power products
//------------

small_power:=function(I, e)
// Given an invertible ideal I and a non-zero integer e, returns an ideal in the same ideal class as
// I^e, with a small Z-basis: every intermediate ideal is replaced by a small representative, so
// that the Z-bases do not blow up. The output is stored in the associative array I`SmallPowers,
// together with the powers met along the way (I^(e-1) for e odd, I^(e div 2) for e even, ..., and a
// small representative of I^-1 with key -1 for e negative): the representatives of many ideal
// classes, as needed for example by ICM, use the same powers of the generators of the Picard group
// over and over. At most 2*n powers are stored if the exponents are smaller than n.
    if e eq 1 then
        return I;
    end if;
    if not assigned I`SmallPowers then
        I`SmallPowers:=AssociativeArray();
    end if;
    is_def,J:=IsDefined(I`SmallPowers,e);
    if not is_def then
        if e eq -1 then
            J:=SmallRepresentative(I^-1);
        elif e lt 0 then
            return $$($$(I,-1),-e); // stored in the small representative of I^-1
        elif IsOdd(e) then
            J:=SmallRepresentative($$(I,e-1)*I);
        else
            H:=$$(I,e div 2);
            J:=SmallRepresentative(H*H);
        end if;
        J`IsInvertible:=true;
        I`SmallPowers[e]:=J;
    end if;
    return J;
end function;

small_prod_of_powers:=function(S, gens, exps)
// Given invertible S-ideals gens and integers exps, returns an ideal in the same ideal class as
// &*[gens[i]^exps[i]], with a small Z-basis: the powers are computed by small_power, which stores
// them in the ideals of gens, and each product is replaced by a small representative.
// The product is built from the last generator to the first, and the partial products
//      sufs[j] = a small representative of the class of &*[gens[i]^exps[i] : i in [j..#gens]]
// of the last call are stored in the last ideal of gens (attribute small_prod_cache): a call whose
// exponents agree with the previous ones from some position on starts from there. Magma enumerates
// the elements of an abelian group with the first coordinate changing fastest, so computing a
// representative for every class of a Picard group (as ICM does) costs about one product per class.
// The output might be a stored ideal (for example gens[i], if the only non-zero exponent is exps[i]
// = 1).
    assert #gens eq #exps;
    n:=#gens;
    if forall{ e : e in exps | e eq 0 } then
        return OneIdeal(S);
    end if;
    sufs:=[ OneIdeal(S) : j in [1..n+1] ]; // sufs[n+1] is the empty product
    j0:=n+1; // sufs[j] is known for j ge j0
    if assigned gens[n]`small_prod_cache then
        cgens,cexps,csufs:=Explode(gens[n]`small_prod_cache);
        if cgens eq gens then
            while j0 gt 1 and exps[j0-1] eq cexps[j0-1] do
                j0-:=1;
            end while;
            for j in [j0..n] do
                sufs[j]:=csufs[j];
            end for;
        end if;
    end if;
    for j in [j0-1..1 by -1] do
        e:=exps[j];
        if e eq 0 then
            sufs[j]:=sufs[j+1];
        else
            B:=small_power(gens[j],e);
            if forall{ i : i in [j+1..n] | exps[i] eq 0 } then
                sufs[j]:=B;
            else
                sufs[j]:=SmallRepresentative(sufs[j+1]*B);
            end if;
        end if;
    end for;
    last:=gens[n];
    last`small_prod_cache:=<gens,exps,sufs>;
    res:=sufs[1];
    res`IsInvertible:=true;
    return res;
end function;

//------------
// The maximal order
//------------

principal_by_short_element:=function(I)
// The cheap test, which often succeeds: whether I has a single generator, or is generated by a
// short element. If so, returns true and the generator; otherwise false, and I may still be
// principal. Nothing is stored: the intrinsic IsPrincipal stores the generator in I`Generators.
// If the order S of I is a product of orders in the number fields of the algebra (the orthogonal
// idempotents are in S), as the maximal order is, then I is the product of its components
// I_i = e_i*I, the projections of I, and the short element is built component by component: in
// each component, the element of smallest norm in an LLL-reduced basis of I_i. A short element of
// the whole algebra would be a combination of the zero-divisors e_i*z, whose components are
// almost never all generators (in an example in K x K x K, it generated none of the ideals met in
// 20 discrete logarithms). An element g of I generates I if and only if |N(g)| = [S:I].
    if #Generators(I) eq 1 then
        return true,Generators(I)[1];
    end if;
    S:=Order(I);
    A:=Algebra(S);
    is_prod:=assigned S`IsProductOfOrders select S`IsProductOfOrders[1]
                                         else all_in(OrthogonalIdempotents(A),S);
    if is_prod then
        nf,embs,projs:=Components(A);
        zb:=ZBasis(I);
        elt:=Zero(A);
        for i in [1..#nf] do
            // an LLL-reduced basis of I_i: the projections of zb span it, and LLL moves the
            // dependencies to zero rows
            M:=Matrix(Rationals(),[ Eltseq(projs[i](z)) : z in zb ]);
            d:=Denominator(M);
            rows:=[ r : r in Rows(LLL(Matrix(Integers(),d*M))) | not IsZero(r) ];
            cands:=[ nf[i]![ c/d : c in Eltseq(r) ] : r in rows ];
            _,j:=Min([ Abs(Norm(c)) : c in cands ]);
            elt+:=embs[i](cands[j]);
        end for;
    else
        elt:=ShortElement(I);
    end if;
    if Abs(Norm(elt)) eq Index(S,I) then // elt is in I
        assert2 elt*S eq I;
        return true,elt;
    end if;
    return false,_;
end function;

is_principal_maximal_components:=function(II, GRH)
// Given a fractional ideal II of the maximal order, returns whether it is principal and, if so, a
// generator (not stored, see IsPrincipal). The test is done in each component of the algebra, for a
// small representative of the class of II.
    assert IsMaximal(Order(II)); // this function should be called only for ideals of the maximal
                                 // order
    I,a:=SmallRepresentative(II); //a*II=I
    vprintf AlgEtQPicardGroup, 3:"is_principal_maximal_components:\n  ZBasis(II) = %o\n  ZBasis(I) = %o\n",
                                    PrintSeqAlgEtQElt(ZBasis(II)),PrintSeqAlgEtQElt(ZBasis(I));
    test,I_asProd:=IsProductOfIdeals(I);
    assert test; // this function should be called only for ideals of the maximal order, hence I is
                 // a product
    S:=Order(I);
    A:=Algebra(S);
    nf,embs:=Components(A);
    gen:=Zero(A);
    // the optional parameter Proof for the ClassGroup call, which by default is "Full"
    proof := GRH select "GRH" else "Full";
    for i in [1..#I_asProd] do
        IL:=I_asProd[i];
        OrdIL:=Order(IL);
        assert IsMaximal(OrdIL);
        // The class group is computed first: to prevent a bug of the in-built function IsPrincipal
        // (which might have been corrected by now...), and to use the GRH bound, since IsPrincipal
        // does not accept varargs.
        OL,oL:=class_group_internal(OrdIL, proof);
        testL,genL:=IsPrincipal(IL);
        assert2 (Zero(OL) eq (IL@@oL)) eq testL;
        if not testL then
            return false,_;
        end if;
        gen:=gen+embs[i](nf[i] ! genL);
    end for;
    assert2 gen*S eq I;

    gen:=gen/a;
    vprintf AlgEtQPicardGroup, 3:"is_principal_maximal_components:\n  [gen,a] = %o\n",PrintSeqAlgEtQElt([gen,a]);
    return true,gen;
end function;

is_principal_maximal:=function(II, GRH)
// Given a fractional ideal II of the maximal order, returns whether it is principal and, if so, a
// generator: first the cheap test, then the test in the components.
    test,gen:=principal_by_short_element(II);
    if test then
        return true,gen;
    end if;
    return is_principal_maximal_components(II,GRH);
end function;

picard_group_maximal:=function(O, GRH)
// Given the maximal order O, returns the Picard group of O, which is the direct sum of the class
// groups of the components, and the map from it to small representatives of the ideal classes, with
// preimages. Also returns the discrete logarithm without SmallRepresentative, for ideals of O which
// are already small.
    A:=Algebra(O);
    assert IsMaximal(O); // this function should be used only for maximal orders
    test,O_asProd:=IsProductOfOrders(O);
    assert test; //O must be a product of orders
    nf,embs:=Components(A);
    assert #nf eq #O_asProd;
    groups_maps_fields_maps:=[**];
    // the optional parameter Proof for the ClassGroup call, which by default is "Full"
    proof := GRH select "GRH" else "Full";
    for i in [1..#O_asProd] do
        OL:=O_asProd[i];
        GL,gL:=class_group_internal(OL, proof);
        assert2 forall{y : y in [gL(z) : z in GL] | MultiplicatorRing(y) eq OL};
        //this is a detector for bugs for the PicardGroup function.
        Append(~groups_maps_fields_maps,<GL,gL,nf[i],embs[i]>);
    end for;
    assert #groups_maps_fields_maps eq #nf;
    G,g,Gproj:=DirectSum([T[1] : T in groups_maps_fields_maps]);

    if #G eq 1 then
        from_G_to_ideals:=function(x)
            return OneIdeal(O);
        end function;
        from_ideals_to_G:=function(y)
            //the function is used only for max orders. no need to assert invertibility of y.
            error if not is_ideal_of(y,O), "The ideal must be an ideal of S.";
            return Zero(G);
        end function;
        codomain:=Parent(OneIdeal(O));
        return G,map<G -> codomain | x:-> from_G_to_ideals(x) , y:->from_ideals_to_G(y) >,
                                                                        func< y | Zero(G) >;
    end if;
    // the components of the unit ideal span O; each one alone does not span a fractional ideal, so
    // they are put together in one ideal (a single zero-divisor is not accepted by Ideal: for a
    // component Q)
    assert2 Ideal(O,&cat[ [ T[4](y) : y in Basis(T[2](Zero(T[1])),T[3]) ] : T in groups_maps_fields_maps ])
                                                                                        eq OneIdeal(O);
    geninO:=[]; //this will contain the ideals of O corresponding to the generators of G
    for i in [1..#Generators(G)] do
        gen:=G.i;
        gens_inA:=[];
        for i in [1..#groups_maps_fields_maps] do
            T:=groups_maps_fields_maps[i];
            gLi:=T[2];
            idLi:=gLi(Gproj[i](gen));
            gens_inA:=gens_inA cat[T[4](g) : g in Basis(idLi,T[3])];
        end for;
        // a small representative, which is invertible, hence 2-generated
        gen_O:=two_generated_invertible(SmallRepresentative(Ideal(O,gens_inA)),O);
        Append(~geninO,gen_O);
    end for;
    assert #geninO eq #Generators(G);
    rep_idinA:= function(x)
        vprint AlgEtQPicardGroup, 2: "picard_group_maximal: rep_idinA\n";
        coeff:=Eltseq(x);
        return small_prod_of_powers(O, geninO, coeff);
    end function;
    // the class of id, computed on the components without reducing id first: for ideals which are
    // already small (see picard_discrete_log), the SmallRepresentative of inverse_map is wasted.
    // The callers check that id is an ideal of O.
    small_log:=function(id)
        test,id_asprod:=IsProductOfIdeals(id);
        assert test;
        return &+[g[i](id_asprod[i]@@groups_maps_fields_maps[i,2]) : i in [1..#id_asprod]];
    end function;
    inverse_map:=function(id)
        vprint AlgEtQPicardGroup, 2: "picard_group_maximal: inverse_map\n";
        // an ideal of another order was accepted silently (when A is a field) or failed later
        error if not is_ideal_of(id,O), "The ideal must be an ideal of S.";
        assert2 IsInvertible(id);
        // same ideal class, but integral and with a small Z-basis
        return small_log(SmallRepresentative(id));
    end function;
    Codomain:=Parent(rep_idinA(Zero(G)));
    mapGtoO:=map<G -> Codomain | rep:-> rep_idinA(rep) , y:->inverse_map(y) >;
    assert2 forall{a : a in Generators(G)| (mapGtoO(a))@@mapGtoO eq a};
    vprintf AlgEtQPicardGroup, 2:"picard_group_maximal:\n  geninO = %o\n",[PrintSeqAlgEtQElt(ZBasis(I)) : I in geninO];
    return G,mapGtoO,small_log;
end function;

unit_group_maximal:=function(O, GRH)
// Given the maximal order O, returns its unit group, the direct sum of the unit groups of the
// components, and the map to the algebra, with preimages.
    assert IsMaximal(O); //this function should be used only for maximal orders
    test,O_asProd:=IsProductOfOrders(O);
    assert test; //the order must be a product
    A:=Algebra(O);
    nf,embs:=Components(A);
    U_asProd:=[];
    u_asProd:=[**];
    for OL in O_asProd do
        U,u:=UnitGroup(OL : GRH:=GRH );
        Append(~U_asProd,U);
        Append(~u_asProd,u);
    end for;
    Udp,udp,proj_Udp:=DirectSum(U_asProd);
    gensinA:=[&+[embs[j](u_asProd[j](proj_Udp[j](Udp.i))) : j in [1..#U_asProd]] : i in [1..#Generators(Udp)] ];

    rep_inA:=function(rep)
        vprint AlgEtQPicardGroup, 2: "unit_group_maximal: rep_inA\n";
        coeff:=Eltseq(rep);
        return &*[gensinA[i]^coeff[i] : i in [1..#coeff]];
    end function;

    disc_log:=function(x)
        vprint AlgEtQPicardGroup, 2: "unit_group_maximal: disc_log\n";
        comp_x:=Components(A ! x);
        x_in_Udp:=&*[ udp[i](comp_x[i]@@u_asProd[i]) : i in [1..#comp_x] ];
        return x_in_Udp;
    end function;

    maptoA:=map<Udp -> A | rep :-> rep_inA(rep) , y :-> disc_log(y) >;
    vprintf AlgEtQPicardGroup, 2:"unit_group_maximal:\n  gensinA = %o\n",PrintSeqAlgEtQElt(gensinA);
    return Udp,maptoA;
end function;

//------------
// The exact sequence of a non-maximal order
//------------

// For a non-maximal order S with conductor F and maximal order O, with FO = F*O, the data of the
// exact sequence ([ICM, Remark 3.8]; for orders in number fields, [KP, Theorem 5.6], whose middle
// term is B by [KP, Proposition 6.2] and the Chinese remainder theorem)
//      1 -> S^* -> O^* --h--> B = (O/FO)^*/(S/F)^* -> Pic(S) -> Pic(O) -> 1,
// computed once by conductor_sequence and shared by UnitGroup and IsPrincipal (and by
// TotRealTotPos.m). PicardGroup reads R, (S/F)^* and UO from the same stored results, but not the
// record: see picard_group_non_maximal.
//  - O, F, FO; R, r: (O/FO)^* = ResidueRingUnits(O,FO); Sgens:
//    ResidueRingUnitsSubgroupGenerators(F), elements of S whose classes generate (S/F)^*;
//  - UO, uO: UnitGroup(O); B, b: the quotient of R by the classes of Sgens; h : UO -> B; K: the
//    kernel of h, which is S^* (UnitGroup(S) returns it);
//  - for reduce_mod_units_of_S: free, the indices of the free generators of UO; Kfree, the free
//    generators of K, as elements of UO; Klat (only if free is not empty), the lattice of their
//    exponents on the free generators of UO, with an LLL-reduced basis (see closest_vector_data);
//  - GRH: whether GRH was assumed.
conductor_sequence_fmt:=recformat< O, F, FO, R, r, Sgens, UO, uO, B, b, h, K, free, Kfree, Klat, GRH >;

conductor_sequence:=function(S, GRH)
// Returns the record conductor_sequence_fmt of the non-maximal order S, stored in S.
    if not assigned S`conductor_sequence or not valid_for(S`conductor_sequence`GRH,GRH) then
        // UO before the residue ring units, as UnitGroup(S) always did: both can make random
        // choices, so this order fixes the generators returned by UnitGroup(S)
        A:=Algebra(S);
        O:=MaximalOrder(A);
        UO,uO:=UnitGroup(O : GRH:=GRH );
        F:=Conductor(S);
        FO:=ExtendToMaximalOrder(F);
        R,r:=ResidueRingUnits(O,FO);
        Sgens:=ResidueRingUnitsSubgroupGenerators(F);
        B,b:=quo<R | [ a@@r : a in Sgens ]>;
        h:=hom<UO -> B | [ b(uO(UO.i)@@r) : i in [1..Ngens(UO)] ]>;
        K:=Kernel(h);
        data:=rec< conductor_sequence_fmt | O:=O, F:=F, FO:=FO, R:=R, r:=r, Sgens:=Sgens, UO:=UO, uO:=uO, B:=B,
                                            b:=b, h:=h, K:=K, GRH:=GRH >;
        data`free:=[ i : i in [1..Ngens(UO)] | Order(UO.i) eq 0 ];
        data`Kfree:=[ UO!K.i : i in [1..Ngens(K)] | Order(K.i) eq 0 ];
        assert #data`Kfree eq #data`free; // K has finite index in UO
        if #data`free gt 0 then
            data`Klat:=closest_vector_data(Matrix(Integers(),[ [ Eltseq(k)[i] : i in data`free ] :
                                                                                    k in data`Kfree ]));
        end if;
        S`conductor_sequence:=data;
    end if;
    return S`conductor_sequence;
end function;

reduce_mod_units_of_S:=function(u, data)
// Given u in UO and the record data = conductor_sequence(S), returns u-k with k in K = Kernel(h)
// (the units of S) such that the exponents of u-k on the free generators of UO are small: k is the
// element of K whose exponents are a closest vector to the ones of u.
    if #data`free eq 0 then
        return u;
    end if;
    v:=Vector([ Eltseq(u)[i] : i in data`free ]);
    c:=closest_vector_coefficients(data`Klat,v);
    k:=&+[ c[i]*data`Kfree[i] : i in [1..#c] ];
    assert2 data`h(k) eq Zero(data`B);
    return u-k;
end function;

is_principal_non_maximal:=function(I1, GRH)
// Given an invertible fractional ideal I1 of a non-maximal order S, returns whether it is principal
// and, if so, a generator (not stored, see IsPrincipal). The cheap test
// (principal_by_short_element) is not repeated.
    S:=Order(I1);
    A:=Algebra(S);
    O:=MaximalOrder(A);
    F:=Conductor(S);
    FO:=ExtendToMaximalOrder(F);
    cop,I:=CoprimeRepresentative(I1,F);
    IO:=ExtendToMaximalOrder(I);
    is_princ_IO,gen_IO:=is_principal_maximal(IO,GRH);
    if not is_princ_IO then
        return false,_;
    end if;
    IO`Generators:=[gen_IO]; // as IsPrincipal does
    R,r:=ResidueRingUnits(O,FO);
    if Order(R) eq 1 then
        // (O/FO)^* is trivial, so every generator of IO generates I
        assert2 gen_IO*S eq I;
        return true,gen_IO*cop^-1;
    end if;
    // I = cop*I1 is integral and coprime to F, so gen_IO, which lies in IO = I*O, is in O and is a
    // unit modulo FO. Every generator of I generates IO, so it is x = gen_IO/u for some u in O^*.
    // Conversely, such an x generates I iff its class in (O/FO)^* lies in (S/F)^*: at a prime P of
    // S not containing F we have S_P = O_P, so x*S_P = x*O_P = I_P; at a prime P with F c P we have
    // I_P = S_P, and x*S_P = S_P iff x is in S_P^*, iff x is in S_P (x is a unit of O_P, and S_P^*
    // = S_P meet O_P^* because O_P is integral over S_P), iff x mod F_P is in S_P/F_P. Writing B =
    // (O/FO)^*/(S/F)^* additively, the class of x in B is b(gen_IO) - h(u), where h : O^* -> B is
    // induced by the reduction modulo FO. Hence I is principal iff b(gen_IO) = h(u) for some u in
    // O^*, and then gen_IO/u is a generator of I.
    data:=conductor_sequence(S,GRH);
    is_princ,u:=HasPreimage(data`b(gen_IO@@r),data`h);
    if not is_princ then
        return false,_;
    end if;
    // u is determined modulo Kernel(h) = S^*. An arbitrary preimage can have huge exponents,
    // which makes the unit data`uO(u) (a product of powers of the fundamental units of O) huge.
    // The next call prevents this.
    u:=reduce_mod_units_of_S(u,data);
    gen_I:=gen_IO*(A ! data`uO(u))^-1;
    gen_I1:=gen_I*cop^-1;
    assert2 gen_I1*S eq I1;
    return true,gen_I1;
end function;

unit_group_non_maximal:=function(S, GRH)
// Given a non-maximal order S, returns its unit group, the kernel K of h : O^* -> B (see
// conductor_sequence), as in [KP, Section 8], and the map to the algebra, with preimages.
    data:=conductor_sequence(S,GRH);
    UO:=data`UO; uO:=data`uO; B:=data`B; m:=data`h;
    P:=data`K;
    // The units of S are computed only when the map is evaluated, from their exponents on the
    // generators of O^*. When the index [O^*:S^*] is huge, these exponents are huge, already for
    // the generators of P, and such a unit cannot be written down as an element of A: for the
    // equation order of (x^5-x-1)(x^4+x^2+529)(x^3-2000) the generators of P have exponents up to
    // 10^25 (10^10 after an LLL reduction). So UnitGroup(S) computes only P, which is enough for
    // the inverse map and for the structure of S^*.
    map_P_to_S:=function(rep)
        vprint AlgEtQPicardGroup, 2: "UnitGroup: map_P_to_S\n";
        u:=UO!rep;
        // Magma computes x^n only for |n| < 2^30: a power of a non-torsion unit with such an
        // exponent would have billions of digits anyway.
        max_exp:=Max([ Abs(c) : c in Eltseq(u) ]);
        if max_exp ge 2^30 then
            error Sprintf("This unit of the order is too large to be computed: its exponents on the generators of the unit group of the maximal order have up to %o digits. This happens when the index of the unit group of the order in the one of the maximal order is huge.", #Sprint(max_exp));
        end if;
        elt:=uO(u);
        assert2 elt in S and elt^-1 in S;
        return elt;
    end function;

    map_S_to_P:=function(y)
        vprint AlgEtQPicardGroup, 2: "UnitGroup: map_S_to_P\n";
        assert2 y in S and y^-1 in S;
        assert2 m(y@@uO) eq Zero(B);
        elt := P ! (y@@uO);
        return elt;
    end function;
    p:=map<P -> Algebra(S) | x:->map_P_to_S(x), y:->map_S_to_P(y)  >;
    vprintf AlgEtQPicardGroup, 2:"UnitGroup:\n  exponents of the generators on the ones of O^* = %o\n",[ Eltseq(UO!P.i) : i in [1..Ngens(P)] ];
    return P,p;
end function;


//------------
// The Picard group of a non-maximal order
//------------

// The data of the Picard group of a non-maximal order S, computed by picard_group_non_maximal and
// used by the representatives (picard_representative) and the discrete logarithm
// (picard_discrete_log):
//  - S, its maximal order O, its conductor F, FO = F*O, and the map r of (O/FO)^* = R;
//  - GO, gO: PicardGroup(O), or the trivial group with no generators if Pic(O) is trivial (then gO
//    is not used); gO_small_log: the discrete logarithm of gO for ideals which are already small,
//    stored with gO in O`PicardGroup (see PicardGroup); gens_GO_in_O: ideals of O, coprime to FO,
//    in the classes of the generators of GO; gens_GO_in_S: the invertible S-ideals gens_GO_in_O
//    meet S, with two generators;
//  - H: the free abelian group on the generators of GO; D = R + H, with the injections mRD, mHD and
//    the projections mDR, mDH;
//  - P, mDP: Pic(S), the quotient of D by the relations: the classes of (S/F)^*, the images of O^*,
//    and the glue relations (the classes of the generators of GO, to the power of their orders, are
//    principal);
//  - generators_ideals: small representatives of the classes of the generators of P, with two
//    generators;
//  - GRH: whether GRH was assumed.
picard_fmt:=recformat< S, O, F, FO, r, GO, gO, gO_small_log, gens_GO_in_S, gens_GO_in_O, H, D, mRD, mHD, mDR, mDH, P, mDP,
                       generators_ideals, GRH >;

picard_glue_generators:=function(S, O, FO, GO, gO)
// For every generator of GO = Pic(O): an ideal cI of O in its class, coprime to FO (see
// CoprimeRepresentative), and the invertible S-ideal cI meet S, with two generators. Returns the
// two sequences.
    // The primes of FO, so that CoprimeRepresentative tests each candidate x with memberships of
    // the x*g, g in Generators(I), in them, instead of forming x*I and the sum x*I+FO (see
    // CoprimeRepresentative): the candidates, hence the outputs, are the same. Otherwise FO gets
    // its primes only later, when ResidueRingUnitsSubgroupGenerators factors it. They are cheap:
    // the primes of O above the rational primes dividing MinimalInteger(FO) are built once per
    // algebra (see PrimesAbove), and each one is tested on the generators of FO.
    _:=PrimesAbove(FO);
    gens_GO_in_S:=[]; //coprime with FO, in S and then meet S
    gens_GO_in_O:=[]; //coprime with FO, in O
    for i in [1..#Generators(GO)] do
        I:=gO(GO.i); //already made small in picard_group_maximal
        c,cI:=CoprimeRepresentative(I,FO);
        Append(~gens_GO_in_S,two_generated_invertible(RestrictToSuborder(cI,S : Check:=false) meet S,S));
        Append(~gens_GO_in_O,cI); //used in the glue relations
    end for;
    return gens_GO_in_S,gens_GO_in_O;
end function;

picard_small_generators:=function(D, mDH, P, mDP)
// Returns preimages in D of the generators of P = D/Kernel(mDP), with small coefficients. The
// coefficients of a preimage on the free part H can be very large, which gives representatives with
// horrible Z-bases: each preimage g is moved by an element of the free part of the kernel close to
// it (see closest_vector_coefficients), the coefficients c on the generators of finite order N are
// replaced by c-N when this is smaller, and g itself is kept if it was smaller.
    gens_P_in_D:=[P.i@@mDP : i in [1..#Generators(P)]];
    ker:=Kernel(mDP);
    ker_gens_inD:=[D!ker.i:i in [1..Ngens(ker)]];
    ker_free_gens_inD:=[g:g in ker_gens_inD|Order(g) eq 0];
    if #ker_free_gens_inD eq 0 then
        return gens_P_in_D;
    end if;
    basis_mat:=Matrix([Eltseq(mDH(g)):g in ker_free_gens_inD]);
    lat:=closest_vector_data(basis_mat);
    vprintf AlgEtQPicardGroup, 2: "PicardGroup: basis_mat = \n%o\n",basis_mat;
    orders_Di:=[Order(D.i) : i in [1..Ngens(D)]];
    gens_P_in_D_small:=[];
    for g in gens_P_in_D do
        elt:=Vector(Eltseq(-mDH(g)));
        vprintf AlgEtQPicardGroup, 2: "PicardGroup: ClosestVector to %o...",elt;
        c:=closest_vector_coefficients(lat,elt);
        vprintf AlgEtQPicardGroup, 2: "done\n";
        g_small:=g+&+[c[i]*ker_free_gens_inD[i]:i in [1..#c]];
        // replace coeffs c of finite order N with N-c if better size
        c_small:=Eltseq(g_small);
        N_c_small:=[c_small[i]-orders_Di[i]:i in [1..#c_small]];
        c_better:=[orders_Di[i] ne 0 and (Abs(N_c_small[i]) lt Abs(c_small[i])) select N_c_small[i] else c_small[i]
                                                                                        : i in [1..#c_small]];
        g_small:=&+[c_better[i]*D.i:i in[1..Ngens(D)]];
        assert g-g_small in ker;
        vprintf AlgEtQPicardGroup, 2: "PicardGroup: g,g_small = %o\t%o\n",g,g_small;
        if &+[Abs(c):c in Eltseq(g)] lt &+[Abs(c):c in Eltseq(g_small)] then
            Append(~gens_P_in_D_small,g);
        else
            Append(~gens_P_in_D_small,g_small);
        end if;
    end for;
    return gens_P_in_D_small;
end function;

picard_representative:=function(data, rep)
// Given the record data of picard_fmt and an element rep of P, returns a small representative of
// the class rep.
    vprint AlgEtQPicardGroup, 3: "PicardGroup: picard_representative\n";
    return small_prod_of_powers(data`S, data`generators_ideals, Eltseq(rep));
end function;

class_in_R:=function(x, FO, r)
// Given an element x of the algebra which is a unit at the primes above FO, returns its class in
// R = (O/FO)^* (the map r). The element x need not be in O, while r accepts only elements of O:
// D = O meet x^-1*O is the ideal of the elements e of O with e*x in O; it is coprime to FO, since x
// is a unit at the primes above FO. With e in D and e = 1 modulo FO, e*x is in O and has the same
// class as x in R.
    O:=Order(FO);
    if x in O then
        return x@@r;
    end if;
    A:=Algebra(O);
    D:=OneIdeal(O) meet ((1/x)*OneIdeal(O));
    e:=ChineseRemainderTheorem(D,FO,Zero(A),One(A));
    return (e*x)@@r;
end function;

compact_rep:=function(X, FO, r)
// Given an invertible ideal X of the maximal order O, coprime to FO, returns K = a*X, small,
// integral and coprime to FO, with two short generators, and the class of a in R = (O/FO)^* (the
// map r). Since X and K are coprime to FO, a is a unit at the primes above FO, so its class is
// defined. With MakeSmall, a is a short element of X^-1 also when X is already integral and coprime
// to FO, as the products in compact_power are.
    a,K:=CoprimeRepresentative(X,FO : MakeSmall:=true);
    // K is small, but its generators a*x, for x in Generators(X), can be big: two short ones
    // instead, so that too_big sees that K is small (Short: also when K has at most two generators)
    K`IsInvertible:=true;
    K`MultiplicatorRing:=Order(FO);
    TwoGeneratingSet(K : Short:=true);
    return K,class_in_R(a,FO,r);
end function;

max_bits:=function(X)
// The largest number of bits of a numerator or of a denominator of the absolute coordinates of the
// generators of the ideal X. The ideals formed in compact_power and compact_power_product have few
// generators (the powers of a 2-generated invertible ideal are 2-generated, see '^' in Idl.m), so
// this costs little.
    return Max([ Max([ Max(Ilog2(Abs(Numerator(c))+1),Ilog2(Denominator(c))) : c in AbsoluteCoordinates(g) ])
                 : g in Generators(X) ]);
end function;

too_big:=function(X)
// Whether the ideal X is too big to be kept as it is in compact_power and compact_power_product:
// whether its generators have more than 256 bits (see max_bits). The bound was chosen
// experimentally: see the comment of compact_power.
    return max_bits(X) gt 256;
end function;

compact_power:=function(g, e, FO, r)
// Given an invertible ideal g of O coprime to FO and an integer e > 0, returns K and rho with g^e =
// mu^-1*K, K coprime to FO and not too big (see too_big), and rho the class of mu in R = (O/FO)^*.
// Repeated squaring, in which a product is replaced by compact_rep only when it is too big: so g^e
// itself, with mu = 1, when the exponent is small, and for big exponents the power, whose Z-basis
// and generators grow linearly with e, is never formed. Reducing at every step would cost a
// CoprimeRepresentative per step, and would make the final ideal of a principal power hard to test
// for principality: the cheap test of is_principal_maximal works on g^e when e is small, not on
// the reduced ideal (reducing at every step was much slower, for example for an order whose
// maximal order has class group (Z/5)^3). The powers met along the way are stored in
// g`compact_powers, for the next calls (the discrete logarithms use the same powers again and
// again), together with FO.
    if not assigned g`compact_powers or not IsIdentical(g`compact_powers[1],FO) then
        g`compact_powers:=<FO,AssociativeArray()>;
    end if;
    is_def,Kr:=IsDefined(g`compact_powers[2],e);
    if is_def then
        return Explode(Kr);
    end if;
    if e*max_bits(g) le 256 then
        // g^e = (a^e,b^e) for g = (a,b) is not too big: the exact power, with mu = 1 (it is stored
        // in g`KnownPowers)
        K:=g^e; rho:=Zero(Domain(r));
    elif e eq 1 then
        K,rho:=compact_rep(g,FO,r);
    else
        if IsEven(e) then
            K1,r1:=$$(g,e div 2,FO,r);
            X:=K1*K1; // = mu1^-2*g^e
            rho:=2*r1;
        else
            K1,r1:=$$(g,e-1,FO,r);
            K2,r2:=$$(g,1,FO,r);
            X:=K1*K2; // = (mu1*mu2)^-1*g^e
            rho:=r1+r2;
        end if;
        if too_big(X) then
            K,ra:=compact_rep(X,FO,r); // K = a*X
            rho+:=ra;
        else
            K:=X;
        end if;
    end if;
    cache:=g`compact_powers[2];
    cache[e]:=<K,rho>;
    g`compact_powers:=<FO,cache>;
    return K,rho;
end function;

compact_power_product:=function(start, gens, exps, FO, r)
// Given invertible ideals start and gens[i] of O, coprime to FO, and integers exps[i] >= 0, returns
// K and rho with start*&*[gens[i]^exps[i]] = mu^-1*K, K coprime to FO and not too big (see too_big
// and compact_power: a product is reduced only when it is too big), and rho the class of mu in
// R = (O/FO)^*.
    if too_big(start) then
        K,rho:=compact_rep(start,FO,r);
    else
        K:=start; rho:=Zero(Domain(r));
    end if;
    for i in [1..#gens] do
        if exps[i] ne 0 then
            Ki,ri:=compact_power(gens[i],exps[i],FO,r);
            X:=K*Ki;
            rho+:=ri;
            if too_big(X) then
                K,ra:=compact_rep(X,FO,r);
                rho+:=ra;
            else
                K:=X;
            end if;
        end if;
    end for;
    return K,rho;
end function;

picard_discrete_log:=function(data, id)
// Given the record data of picard_fmt and an invertible ideal id of S, returns the element of P
// which is its class.
    vprint AlgEtQPicardGroup, 3: "PicardGroup: picard_discrete_log\n";
    error if not is_ideal_of(id,data`S), "The ideal must be an ideal of S.";
    O:=data`O; F:=data`F; FO:=data`FO; r:=data`r;
    // replace id with a small representative of the same class: otherwise every step below
    // (inverses, coprime representatives, principality tests) is very slow for ideals with large
    // Z-bases
    id:=SmallRepresentative(id);
    crep:=1/(CoprimeRepresentative(id^-1,F)); // here we check if id is invertible; (crep*id)^-1 is
                                              // coprime with F
    idO:=ExtendToMaximalOrder(crep*id); //idO is coprime with FO
    if #data`GO eq 1 then
        // Pic(O) is trivial: ExtendToMaximalOrder(id) is not needed
        GOrep:=Zero(data`GO);
    else
        // idO and ExtendToMaximalOrder(id) have the same class, and the latter is small: its class
        // is computed without the SmallRepresentative of the inverse of gO
        GOrep:=data`gO_small_log(ExtendToMaximalOrder(id));
        assert2 GOrep eq idO@@data`gO;
    end if;
    // prod = idO^-1 * &*[ gens_GO_in_O[i]^GOrep[i] ] is principal and coprime to FO (no negative
    // exponents): its generator elt gives the class of idO in Pic(S). The product is never formed:
    // prod = mu^-1*K with K small (see compact_power_product), and elt = gK/mu with gK a generator
    // of K, so the class of elt in R = (O/FO)^* is the one of gK minus rho, the class of mu.
    K,rho:=compact_power_product(idO^-1,data`gens_GO_in_O,Eltseq(data`H!Eltseq(GOrep)),FO,r);
    isprinc,gK:=is_principal_maximal(K,data`GRH);
    assert isprinc;
    Rrep:=class_in_R(gK,FO,r)-rho; // gK is not in O if K is not integral
    return data`mDP(-data`mRD(Rrep)+data`mHD(data`H!Eltseq(GOrep))); //[I]=-[xO meet S]+GOrep
end function;

picard_group_non_maximal:=function(S, GRH)
// Given a non-maximal order S, returns its Picard group, from the exact sequence (see
// conductor_sequence), and the map from it to small representatives of the ideal classes, with
// preimages. As in [KP, Section 8], the class of an element x of (O/FO)^* is sent to the class of
// x*O meet S.
    A:=Algebra(S);
    O:=MaximalOrder(A);
    GO,gO:=PicardGroup(O : GRH:=GRH); //stored in O
    // the discrete logarithm of gO for small ideals, stored with gO (see PicardGroup)
    gO_small_log:=O`PicardGroup[4];
    F:=Conductor(S);
    FO:=ExtendToMaximalOrder(F);
    if #GO gt 1 then
        gens_GO_in_S,gens_GO_in_O:=picard_glue_generators(S,O,FO,GO,gO);
    else
        GO:=FreeAbelianGroup(0);
        gens_GO_in_S:=[];
        gens_GO_in_O:=[];
    end if;
    vprintf AlgEtQPicardGroup, 2:"PicardGroup:\n  gens_GO_in_S = %o\n  gens_GO_in_O = %o\n",
                        [PrintSeqAlgEtQElt(ZBasis(I)) : I in gens_GO_in_S],
                        [PrintSeqAlgEtQElt(ZBasis(I)) : I in gens_GO_in_O];

    // R, the generators of (S/F)^* and the units of O, from the stored results, in the order
    // PicardGroup always used: Magma can make random choices in these computations and in the
    // discrete logarithms in R, so this order fixes the generators of P below. For the same reason
    // the record conductor_sequence(S), which also computes the discrete logarithms of the units of
    // O in R, is not used here.
    R,r:=ResidueRingUnits(O,FO);
    Sgens:=ResidueRingUnitsSubgroupGenerators(F);
    UO,uO:=UnitGroup(O : GRH:=GRH );
    H:=FreeAbelianGroup(#Generators(GO));
    D, mRD, mHD, mDR, mDH := DirectSum(R,H);
    relDresidue:=[mRD(x@@r) : x in Sgens];
    relDunits:=[mRD(uO(x)@@r)  : x in Generators(UO)];
    // glue R and GO
    relDglue := [];
    assert #gens_GO_in_S eq #InvariantFactors(GO);
    for i in [1..#gens_GO_in_S] do
        n:=InvariantFactors(GO)[i];
        // g^n is principal, for g = gens_GO_in_O[i]: g^n = mu^-1*K with K small (see compact_power,
        // the power is never formed), and a generator of g^n is gK/mu with gK a generator of K,
        // whose class in R is the one of gK minus rho, the class of mu.
        K,rho:=compact_power(gens_GO_in_O[i],n,FO,r);
        is_princ, gK := is_principal_maximal(K,GRH);
        assert is_princ;
        Append(~relDglue,-mRD(class_in_R(gK,FO,r)-rho)+mHD(H.i*n));
    end for;
    P, mDP := quo<D|relDresidue cat relDunits cat relDglue>;
    vprintf AlgEtQPicardGroup, 2: "PicardGroup: D = %o\n",D;
    vprintf AlgEtQPicardGroup, 2: "PicardGroup: P = %o\n",P;
    vprintf AlgEtQPicardGroup, 2: "PicardGroup: ker(mDP) = %o\n",Kernel(mDP);
    gens_P_in_D:=picard_small_generators(D,mDH,P,mDP);
    if #P eq 1 then
        trivial_log:=function(id)
            // as in the maximal case: the ideal must be over S (and invertible)
            error if not is_ideal_of(id,S), "The ideal must be an ideal of S.";
            assert2 IsInvertible(id);
            return Zero(P);
        end function;
        return P,map<P->Parent(OneIdeal(S)) | rep:->OneIdeal(S), id:->trivial_log(id) >;
    end if;

    data:=rec< picard_fmt | S:=S, O:=O, F:=F, FO:=FO, r:=r, GO:=GO, gO:=gO, gO_small_log:=gO_small_log,
                            gens_GO_in_S:=gens_GO_in_S,
                            gens_GO_in_O:=gens_GO_in_O, H:=H, D:=D, mRD:=mRD, mHD:=mHD, mDR:=mDR, mDH:=mDH,
                            P:=P, mDP:=mDP, GRH:=GRH >;
    // the generators of P as small invertible ideals: [x O meet S] times the power product of the
    // gens_GO_in_S
    generators_ideals:=[];
    for igen->gen in gens_P_in_D do
        vprintf AlgEtQPicardGroup, 2: "PicardGroup: gens_P_in_D[%o] = %o...\n",igen,gen;
        id1:=RestrictToSuborder(O*(r(mDR(gen))),S : Check:=false) meet S;
        // only the ideal class matters
        id2:=small_prod_of_powers(S, gens_GO_in_S, Eltseq(mDH(gen)));
        // a small representative, which is invertible, hence 2-generated
        Append(~generators_ideals,two_generated_invertible(SmallRepresentative(id1*id2),S));
    end for;
    data`generators_ideals:=generators_ideals;
    cod:=Parent(picard_representative(data,Zero(P)));
    p:=map<P -> cod | rep:->picard_representative(data,rep), id:->picard_discrete_log(data,id) >;
    // as in the maximal case: the discrete logarithm inverts the representatives
    assert2 forall{ g : g in Generators(P) | p(g)@@p eq g };
    vprintf AlgEtQPicardGroup, 2:"PicardGroup: computation is concluded\n  generators_ideals = %o\n",
                        [PrintSeqAlgEtQElt(ZBasis(I)) : I in generators_ideals];
    return P,p;
end function;

//------------
// Intrinsics
//------------

intrinsic IsPrincipal(I1::AlgEtQIdl : GRH:=false )->BoolElt, AlgEtQElt
{Returns whether the given fractional ideal is a principal ideal (over its order of definition), and, if so, also a generator. The parameter GRH (default false) can be set to true to assume GRH.}
    if not IsInvertible(I1) then
        return false,_;
    end if;
    test,gen:=principal_by_short_element(I1);
    if not test then
        // The maximal order is needed in both cases (its components, or O itself): computed first,
        // so that IsMaximal is only a comparison (see IsMaximal).
        _:=MaximalOrder(Algebra(I1));
        if IsMaximal(Order(I1)) then
            test,gen:=is_principal_maximal_components(I1,GRH);
        else
            test,gen:=is_principal_non_maximal(I1,GRH);
        end if;
    end if;
    if not test then
        return false,_;
    end if;
    // the generator replaces the generators of I1
    I1`Generators:=[gen];
    return true,gen;
end intrinsic;

/// Returns the Picard group $\mathrm{Pic}(S)$ of the order $S$, which is not required to be maximal, and a map from the group to a set of representatives of the ideal classes. The parameter `GRH` (default false) can be set to true to assume GRH. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If $S$ is not maximal, the Picard group is computed from the Picard group and the unit group of the maximal order, and from the unit groups of the residue rings modulo the conductor.
intrinsic PicardGroup( S::AlgEtQOrd : GRH:=false ) -> GrpAb, Map
{Returns the Picard group of the order S, which is not required to be maximal, and a map from the group to a set of representatives of the ideal classes. The parameter GRH (default false) can be set to true to assume GRH. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If S is not maximal, the Picard group is computed from the Picard group and the unit group of the maximal order, and from the unit groups of the residue rings modulo the conductor.}
    if not assigned S`PicardGroup or not valid_for(S`PicardGroup[3],GRH) then
        // The maximal order is needed in both cases (the class groups of its components, or the
        // conductor): computed first, so that IsMaximal(S) is only a comparison (see IsMaximal).
        _:=MaximalOrder(Algebra(S));
        if IsMaximal(S) then
            // the 4th entry: see the top of the file
            P,p,small_log:=picard_group_maximal(S,GRH);
            S`PicardGroup:=<P,p,GRH,small_log>;
        else
            P,p:=picard_group_non_maximal(S,GRH);
            S`PicardGroup:=<P,p,GRH>;
        end if;
    end if;
    return S`PicardGroup[1],S`PicardGroup[2];
end intrinsic;

/// Given orders $S$ and $T$ such that $S \subseteq T$, returns the surjective extension map $\mathrm{Pic}(S) \to \mathrm{Pic}(T)$. The parameter `GRH`, default false, is passed to `PicardGroup`.
intrinsic ExtensionHomPicardGroups(S::AlgEtQOrd,T::AlgEtQOrd : GRH:=false)->Map
{Given orders S and T such that S subseteq T, returns the surjective extension map from PicardGroup(S) to PicardGroup(T). The parameter GRH, default false, is passed to PicardGroup.}
    require S subset T : "T must be an overorder of S.";
    PS,pS:=PicardGroup(S:GRH:=GRH);
    PT,pT:=PicardGroup(T:GRH:=GRH);
    if S eq T then
        return IdentityHomomorphism(PS);
    else
        return hom<PS->PT|[ExtendToOverorder(PS.i@pS,T : Check:=false)@@pT : i in [1..Ngens(PS)]]>;
    end if;
end intrinsic;

/// Returns the unit group of the order $S$ and a map from it to the algebra. The parameter `GRH` (default false) can be set to true to assume GRH. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If $S$ is not maximal, the unit group is computed, as a subgroup of the unit group of the maximal order, from the unit groups of the residue rings modulo the conductor. Then the map computes a unit only when it is evaluated, as a product of powers of the generators of the unit group of the maximal order; it raises an error if one of the exponents has absolute value at least $2^{30}$: such a unit is too large to be written down.
intrinsic UnitGroup(S::AlgEtQOrd : GRH:=false ) -> GrpAb, Map
{Returns the unit group of the order S and a map from it to the algebra. The parameter GRH (default false) can be set to true to assume GRH. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH. If S is not maximal, the unit group is computed, as a subgroup of the unit group of the maximal order, from the unit groups of the residue rings modulo the conductor. Then the map computes a unit only when it is evaluated, as a product of powers of the generators of the unit group of the maximal order; it raises an error if one of the exponents has absolute value at least 2^30: such a unit is too large to be written down.}
    if not assigned S`UnitGroup or not valid_for(S`UnitGroup[3],GRH) then
        // The maximal order is needed in both cases (the unit groups of its components, or the
        // conductor): computed first, so that IsMaximal(S) is only a comparison (see IsMaximal).
        _:=MaximalOrder(Algebra(S));
        if IsMaximal(S) then
            U,u:=unit_group_maximal(S,GRH);
        else
            U,u:=unit_group_non_maximal(S,GRH);
        end if;
        S`UnitGroup:=<U,u,GRH>;
    end if;
    return S`UnitGroup[1],S`UnitGroup[2];
end intrinsic;

/// Given two fractional ideals $I$ and $J$ over the same order, checks whether $I=x\cdot J$, for some unit $x$. If so, $x$ is also returned. The parameter `GRH` (default false) can be set to true to assume GRH. The ideals $I$ and $J$ are isomorphic if and only if they are weakly equivalent and $(I:J)$ is a principal ideal of their multiplicator ring.
intrinsic IsIsomorphic(I::AlgEtQIdl, J::AlgEtQIdl : GRH:=false ) -> BoolElt, AlgEtQElt
{Given two fractional ideals I and J over the same order, checks whether I=x*J, for some unit x. If so, x is also returned. The parameter GRH (default false) can be set to true to assume GRH. The ideals I and J are isomorphic if and only if they are weakly equivalent and (I:J) is a principal ideal of their multiplicator ring.}
    test,CIJ:=IsWeakEquivalent(I,J); // if so I=(I:J)*J and (I:J) is invertible in its
                                     // MultiplicatorRing ([ICM, Corollary 4.5])
    if test then
        test2,x:= IsPrincipal(CIJ : GRH:=GRH );
        if test2 then
            assert2 I eq x*J;
            return test2,x;
        else
            return false, _ ;
        end if;
    else
        return false , _ ;
    end if;
end intrinsic;


/* TESTS

    printf "### Testing PicardGroup and UnitGroup:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());

    // very fast
    f:=(x^4+16);
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    oo:=FindOverOrders(E);
    for S in oo do
        P,p:=PicardGroup(S);
        U,u:=UnitGroup(S);
        printf ".";
    end for;

    // IsPrincipal and UnitGroup for a non-maximal order: E = Z[2000^(1/3)], #Pic(E) = 24, [O^*:E^*]
    // = 40 ([KP, Example 9.1]). The principal ideals p(g)*p(-g) with their generators, and p(g) for
    // g ne 0.
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^3-2000);
    E:=EquationOrder(A);
    P,p:=PicardGroup(E : GRH:=true);
    assert #P eq 24;
    for i in [1..10] do
        g:=Random(P);
        J:=p(g)*p(-g);
        test,gen:=IsPrincipal(J : GRH:=true);
        assert test and gen*E eq J;
        assert IsPrincipal(p(g) : GRH:=true) eq (g eq Zero(P));
    end for;
    U,u:=UnitGroup(E : GRH:=true);
    UO,uO:=UnitGroup(MaximalOrder(A) : GRH:=true);
    assert forall{ i : i in [1..Ngens(U)] | u(U.i) in E and u(U.i)^-1 in E };
    assert #quo<UO | [ u(U.i)@@uO : i in [1..Ngens(U)] ]> eq 40;
    printf ".";

    // UnitGroup of an order whose unit group has huge index in the one of the maximal order:
    // [O^*:E^*] has 30 digits. UnitGroup(E) computes the group, and a unit only when the map is
    // evaluated: the torsion units and the discrete logarithm work, while the generators of
    // infinite order are too large to be written down.
    K:=NumberField(x^4+x^2+529);
    M:=NumberField(x^3-2000);
    A:=EtaleAlgebra([K,K,M]);
    E:=EquationOrder(A);
    U,u:=UnitGroup(E : GRH:=true);
    UO,uO:=UnitGroup(MaximalOrder(A) : GRH:=true);
    assert TorsionFreeRank(U) eq TorsionFreeRank(UO) and TorsionFreeRank(U) eq 3;
    assert #Sprint(Index(UO,U)) eq 30;
    for i in [ i : i in [1..Ngens(U)] | Order(U.i) ne 0 ] do
        y:=u(U.i);
        assert y in E and y^-1 in E and y@@u eq U.i;
    end for;
    assert (-One(A))@@u in U;
    i:=[ i : i in [1..Ngens(U)] | Order(U.i) eq 0 ][1];
    try
        _:=u(U.i);
        too_large:=false;
    catch err
        // Magma breaks long error messages into lines at its line width, which differs between
        // machines: the words of the messages are compared without the line breaks.
        too_large:=Position(Join(Split(err`Object," \n")," "),"too large to be computed") gt 0;
    end try;
    assert too_large;
    printf ".";

    // A representative for every class, as ICM computes them: the powers of the generators and the
    // partial products are stored and reused from one call to the next. Then some classes in a
    // random order.
    A:=EtaleAlgebra((x^2+5)*(x^2+20));
    E:=EquationOrder(A);
    P,p:=PicardGroup(E : GRH:=true);
    assert #P eq 320;
    elts:=[ g : g in P ];
    reps:=[ p(g) : g in elts ];
    assert forall{ I : I in reps | Order(I) eq E and I subset OneIdeal(E) };
    assert forall{ i : i in [1..#elts by 8] | reps[i]@@p eq elts[i] };
    for i in [1..20] do
        g:=Random(P);
        assert p(g)@@p eq g;
    end for;
    printf ".";

    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=x^4-1000*x^3-1000*x^2-1000*x-1000;
    SetAssertions(1);
    SetVerbose("AlgEtQPicardGroup",1);
    SetVerbose("AlgEtQIdl",1);
    SetVerbose("ShortEltSmallRep",1);
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    P,p:=PicardGroup(E : GRH:=true);
    U,u:=UnitGroup(E : GRH:=true);
    assert #P eq 3548000;
    printf ".";
    SetAssertions(1);

    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=x^8+16;
    A:=EtaleAlgebra(f);
    OA:=MaximalOrder(A);
    P:=PrimesAbove(2*OA)[1];
    E:=Order(ZBasis(P^2));
    assert not IsMaximal(E);
    P:=Conductor(E);
    assert IsPrime(P);
    assert #ResidueRingUnits(P) eq Index(E,P)-1;
    assert forall{ i : i in [1..20] | #ResidueRingUnits(Pi) eq Index(E,Pi) - Index(P,Pi) where Pi:=P^i};

    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=x^4-1000*x^3-1000*x^2-1000*x-1000;
    SetAssertions(1);
    SetVerbose("AlgEtQPicardGroup",1);
    SetVerbose("AlgEtQIdl",1);
    SetVerbose("ShortEltSmallRep",1);
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    P,p:=PicardGroup(E : GRH:=true);
    O:=MaximalOrder(A);
    // with GRH, as for P: a group computed without GRH would be a different one (see PicardGroup)
    C,c:=PicardGroup(O : GRH:=true);
    ext:=ExtensionHomPicardGroups(E,O : GRH:=true);
    for i in [1..100] do
        printf ".";
        x:=Random(P); y:=Random(P);
        assert ext(x+y) eq ext(x)+ext(y);
    end for;
    // When IsPrincipal returns true, the generator is stored as the only generator of the ideal, in
    // all the cases: the cheap test, maximal orders, and non-maximal orders with (O/FO)^* trivial
    // or not (Z+2O in Q(sqrt(-7)), where 2 splits, has (O/2O)^* trivial).
    _<z>:=PolynomialRing(Integers());
    K7:=EtaleAlgebra(z^2-z+2);
    O7:=MaximalOrder(K7);
    S7:=Order([ One(K7) ] cat [ 2*b : b in ZBasis(O7) ]);
    assert #ResidueRingUnits(O7,ExtendToMaximalOrder(Conductor(S7))) eq 1;
    for S in [ S7, O7, EquationOrder(EtaleAlgebra(z^3-2000)), MaximalOrder(EtaleAlgebra(z^3-2000)) ] do
        s:=1;
        for k in [1..8] do
            gs:=[];
            for j in [1..3] do
                cs:=[];
                for i in [1..AbsoluteDimension(Algebra(S))] do
                    s:=(48271*s) mod (2^31-1);
                    Append(~cs,(s mod 7)-3);
                end for;
                Append(~gs,DotProduct(cs,ZBasis(S)));
            end for;
            if IsZeroDivisor(gs[1]) then
                continue;
            end if;
            I:=Ideal(S,gs);
            test,g:=IsPrincipal(I : GRH:=true);
            if test then
                assert Generators(I) eq [g] and g*S eq I;
            end if;
        end for;
    end for;
    printf ".";

    // An algebra with a component Q and a non-trivial class group: PicardGroup of the maximal order
    // failed in an assert2, which made an ideal of O from the single basis element of the component
    // Q, a zero-divisor.
    _<z>:=PolynomialRing(Integers()); // x and y are elements of P above
    A:=EtaleAlgebra((z-1)*(z^2+5));
    P,p:=PicardGroup(MaximalOrder(A) : GRH:=true);
    assert Invariants(P) eq [2] and forall{ g : g in P | p(g)@@p eq g };
    P,p:=PicardGroup(EquationOrder(A) : GRH:=true);
    assert forall{ g : g in P | p(g)@@p eq g };
    printf ".";

    // The stored results of PicardGroup and UnitGroup remember GRH: a result computed under GRH is
    // computed again when it is asked without GRH, and a result computed without GRH is returned
    // also under GRH.
    A:=EtaleAlgebra(z^3-2000);
    E:=EquationOrder(A);
    P1:=PicardGroup(E : GRH:=true);
    P2:=PicardGroup(E);
    P3:=PicardGroup(E : GRH:=true);
    assert not IsIdentical(P1,P2) and IsIdentical(P2,P3) and Invariants(P1) eq Invariants(P2);
    U1:=UnitGroup(E : GRH:=true);
    U2:=UnitGroup(E);
    U3:=UnitGroup(E : GRH:=true);
    assert not IsIdentical(U1,U2) and IsIdentical(U2,U3) and Invariants(U1) eq Invariants(U2);
    printf ".";

    // compact_rep: the element a of CoprimeRepresentative(X,FO : MakeSmall) is in X^-1, which
    // contains O when X is integral, so it can have denominators. Its class in (O/FO)^* was taken
    // with r directly, which accepts only elements of O: PicardGroup of this overorder failed with
    // "Element is not in the codomain of the map".
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^6-3*x^5-3*x^4+65*x^3-48*x^2-768*x+4096);
    assert [ DefiningPolynomial(K) : K in Components(A) ] eq [ x^2-7*x+16, x^4+4*x^3+9*x^2+64*x+256 ];
    zb:=[ <[ 0, 0 ], [ -2/9, -1/6, 0, -1/18 ]>, <[ 0, 0 ], [ -1/9, 1/6, 0, -5/18 ]>,
          <[ 0, 0 ], [ 0, 1/6, 1/3, 1/6 ]>, <[ 0, 0 ], [ 2/9, -1/6, 1/3, -5/18 ]>,
          <[ 1, 0 ], [ 0, 0, 0, 0 ]>, <[ 0, 1 ], [ 0, 0, 0, 0 ]> ];
    S:=Order([ A!t : t in zb ]);
    P,p:=PicardGroup(S : GRH:=true);
    assert Invariants(P) eq [ 2, 8 ] and forall{ g : g in P | p(g)@@p eq g };
    printf ".";
    // ResidueRingUnits checks the order also when the result is cached
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); S:=Order([3*i]);
    F:=Conductor(S); _:=ResidueRingUnits(S,F);
    failed:=false; try _:=ResidueRingUnits(O,F); catch e failed:=true; end try; assert failed;
    assert #ResidueRingUnits(O,ExtendToMaximalOrder(F)) eq 8;
    printf ".";
    // ResidueRingUnitsSubgroupGenerators and ResidueRingUnits accept the integral S-ideals I with
    // I = S meet IO which are not ideals of O: the intersections of S with ideals of O, for example
    // the primes of S. The order of (S/I)^* is [S:I]*prod(1-1/[S:P]) over the primes P of S
    // containing I, and the classes of the generators generate a subgroup of (O/IO)^* of this
    // order, since (S/I)^* -> (O/IO)^* is injective. The representatives given by ResidueRingUnits
    // are in S. P^2 and 3S below are not of this form: they are rejected.
    n_units:=func< I | Index(OneIdeal(Order(I)),I)*&*[ Rationals() | 1-1/Index(OneIdeal(Order(I)),P) : P in PrimesAbove(I) ] >;
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); S:=Order([9*i]);
    E:=EquationOrder(EtaleAlgebra(x^4+16)); OE:=MaximalOrder(Algebra(E));
    tests:=[ <S,OneIdeal(S) meet (S!!(k*OneIdeal(O)))> : k in [2,3,6,18] ] cat
           [ <E,OneIdeal(E) meet (E!!(Q^k))> : Q in PrimesAbove(2*OE), k in [1..3] ];
    assert exists{ t : t in tests | Index(t[2]) ne Index(ExtendToMaximalOrder(t[2])) };
    for t in tests do
        T,I:=Explode(t);
        gens:=ResidueRingUnitsSubgroupGenerators(I);
        assert forall{ g : g in gens | g in T };
        R,r:=ResidueRingUnits(MaximalOrder(Algebra(T)),ExtendToMaximalOrder(I));
        assert #sub< R | [ g@@r : g in gens ] > eq n_units(I);
        D,m:=ResidueRingUnits(T,I);
        assert #D eq n_units(I);
        assert forall{ d : d in Setseq(Generators(D)) cat [ Random(D) : j in [1..5] ] | m(d) in T and m(d)@@m eq d };
    end for;
    P:=OneIdeal(S) meet (S!!(3*OneIdeal(O)));
    assert IsPrime(P);
    for I in [ P^2, 3*OneIdeal(S) ] do
        failed:=false; try _:=ResidueRingUnitsSubgroupGenerators(I); catch e failed:=true; end try; assert failed;
        failed:=false; try _:=ResidueRingUnits(I); catch e failed:=true; end try; assert failed;
    end for;
    printf ".";
    // ResidueRingUnits(E,F) stores (O/FO)^* in FO = ExtendToMaximalOrder(F), where PicardGroup
    // finds it.
    A:=EtaleAlgebra((x^2+5)*(x^2+20)); E:=EquationOrder(A); O:=MaximalOrder(A);
    F:=Conductor(E); FO:=ExtendToMaximalOrder(F);
    D,m:=ResidueRingUnits(E,F);
    assert assigned FO`ResidueRingUnits and IsIdentical(m,FO`ResidueRingUnits[2]);
    P,p:=PicardGroup(E : GRH:=true);
    assert forall{ g : g in Generators(P) | p(g)@@p eq g };
    // PicardGroup gives FO its primes, so that CoprimeRepresentative tests its candidates with
    // memberships: the same outputs as with a copy of FO without the primes (in a fresh algebra,
    // where FO has no primes before).
    A:=EtaleAlgebra((x^2+5)*(x^2+20)); E:=EquationOrder(A); O:=MaximalOrder(A);
    F:=Conductor(E); FO:=ExtendToMaximalOrder(F);
    assert not assigned FO`PrimesAbove and not assigned FO`Factorization;
    P,p:=PicardGroup(E : GRH:=true);
    assert assigned FO`PrimesAbove;
    GO,gO:=PicardGroup(O : GRH:=true);
    FO2:=Ideal(O,ZBasis(FO));
    assert forall{ g : g in Generators(GO) | CoprimeRepresentative(gO(g),FO) eq CoprimeRepresentative(gO(g),FO2) };
    printf ".";
    // The discrete logarithm of a non-maximal order uses the one of Pic(O) without
    // SmallRepresentative, stored with Pic(O) in O`PicardGroup: it stays valid when Pic(O) is
    // computed again without GRH, and the new one is used by a Picard group computed without GRH.
    A:=EtaleAlgebra((x^2+5)*(x^2+20)); E:=EquationOrder(A); O:=MaximalOrder(A);
    P1,p1:=PicardGroup(E : GRH:=true);
    GO1:=PicardGroup(O : GRH:=true);
    GO2,gO2:=PicardGroup(O);
    assert not IsIdentical(GO1,GO2) and #O`PicardGroup eq 4 and not O`PicardGroup[3];
    assert forall{ g : g in Generators(P1) | p1(g)@@p1 eq g };
    P2,p2:=PicardGroup(E);
    assert forall{ g : g in Generators(P2) | p2(g)@@p2 eq g };
    assert forall{ g : g in Generators(GO2) | gO2(g)@@gO2 eq g and O`PicardGroup[4](gO2(g)) eq g };
    printf ".";
    // The discrete logarithms check that the ideal is an ideal of S, for maximal and non-maximal
    // orders, with trivial Picard group or not. Before, an ideal of another order was accepted
    // silently (maximal order of a field), or gave an "Assertion failed" or an unrelated error. An
    // ideal of an order equal to S, but a different object, is accepted.
    wrong_order:=function(J,p)
        try
            _:=J@@p;
        catch e
            return Position(Join(Split(e`Object," \n")," "),"The ideal must be an ideal of S.") gt 0;
        end try;
        return false;
    end function;
    A:=EtaleAlgebra(x^2+5); O:=MaximalOrder(A); F:=PrimitiveElement(A);
    B:=EtaleAlgebra(x^2+5); JB:=Ideal(EquationOrder(B),[B!2,PrimitiveElement(B)+1]);
    S:=Order([3*F]); T:=Order([2*F]);
    O2:=Order(ZBasis(O) : CheckIsKnownOrder:=false);
    S2:=Order(ZBasis(S) : CheckIsKnownOrder:=false);
    assert not IsIdentical(O,O2) and not IsIdentical(S,S2);
    P,p:=PicardGroup(O); // Z/2Z
    assert #P eq 2;
    assert wrong_order(Ideal(S,[A!3,F]),p) and wrong_order(Ideal(T,[A!2,F+1]),p) and wrong_order(JB,p);
    assert forall{ g : g in P | Ideal(O2,ZBasis(p(g)))@@p eq g };
    P,p:=PicardGroup(S); // (Z/2Z)^2
    assert #P eq 4;
    assert wrong_order(Ideal(O,[A!2,F+1]),p) and wrong_order(Ideal(T,[A!2,F+1]),p) and wrong_order(JB,p);
    assert forall{ g : g in P | Ideal(S2,ZBasis(p(g)))@@p eq g };
    // the same for an algebra which is not a field
    A:=EtaleAlgebra((x^2+5)*(x^2+1)); O:=MaximalOrder(A);
    P,p:=PicardGroup(O);
    assert #P eq 2 and wrong_order(Ideal(EquationOrder(A),[A!2,PrimitiveElement(A)+1]),p);
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); S:=Order([2*i]);
    P,p:=PicardGroup(O);
    assert #P eq 1 and wrong_order(Ideal(S,[A!2,i+1]),p);
    assert OneIdeal(Order(ZBasis(O) : CheckIsKnownOrder:=false))@@p eq Zero(P);
    P,p:=PicardGroup(S);
    assert #P eq 1 and wrong_order(Ideal(O,[i+1]),p);
    assert OneIdeal(Order(ZBasis(S) : CheckIsKnownOrder:=false))@@p eq Zero(P);
    printf ".";
    // ResidueRingUnits refuses an ideal of another algebra (B is a copy of A) with its own message,
    // not with the error of eq of orders of different algebras.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    J:=Ideal(EquationOrder(B),[B!2,PrimitiveElement(B)+1]);
    failed:=false; try _:=ResidueRingUnits(MaximalOrder(A),J); catch e failed:="I must be an S-ideal." in words(e); end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

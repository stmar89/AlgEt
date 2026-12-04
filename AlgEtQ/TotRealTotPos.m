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

// Who writes what:
//  - TotallyRealUnitGroup and TotallyRealPositiveUnitGroup: the intrinsics with the same names, as
//    <group, GRH, US>, where GRH says whether GRH was assumed (see valid_for in PicardGroup.m) and
//    US is the unit group of the order of which the group is a subgroup (see is_stored).
declare attributes AlgEtQ:TotallyRealSubAlgebra;
declare attributes AlgEtQOrd:TotallyRealUnitGroup;
declare attributes AlgEtQOrd:TotallyRealPositiveUnitGroup;

import "PicardGroup.m" : conductor_sequence, valid_for;
import "ComplexConj.m" : component_types;

units_of_S_in_units_of_O:=function(S, GRH)
// Given an order S, returns US,uS:=UnitGroup(S : GRH:=GRH) and the unit group UK,uK of the maximal
// order, such that US is a subgroup of UK. No unit of S is computed: for a non-maximal S,
// UnitGroup(S) is the kernel of a map from UK (see conductor_sequence in PicardGroup.m). This
// matters when the index of US in UK is huge: then the units of S have huge exponents on the
// generators of UK, and they cannot be written down as elements of the algebra.
    US,uS:=UnitGroup(S : GRH:=GRH);
    if IsMaximal(S) then
        return US,uS,US,uS;
    end if;
    data:=conductor_sequence(S,GRH); // already computed by UnitGroup(S)
    if not IsIdentical(US,data`K) then
        // US was computed under GRH, from a record that was replaced later by one computed
        // without GRH (e.g. by IsPrincipal without GRH): the unit group without GRH, computed
        // from the new record, holds also under GRH
        assert GRH and not data`GRH;
        US,uS:=UnitGroup(S);
    end if;
    assert IsIdentical(US,data`K); // US is the subgroup data`K of data`UO
    return US,uS,data`UO,data`uO;
end function;

totally_real_units_data:=function(S, GRH)
// Given an order S in an étale algebra K, returns the totally real subalgebra F of K with its
// embedding FtoK, the unit group UF,uF of the maximal order of F, US:=UnitGroup(S),
// and the unit group UK,uK of the maximal order of K, of which US is a subgroup (see
// units_of_S_in_units_of_O). The unit groups are computed with the parameter GRH. Shared by
// TotallyRealUnitGroup and TotallyRealPositiveUnitGroup.
    K:=Algebra(S);
    F,FtoK:=TotallyRealSubAlgebra(K);
    OF:=MaximalOrder(F); // computing OF is not optimal, and possibly avoidable
                         // on the other hand, to compute US, one needs OK
    UF,uF:=UnitGroup(OF : GRH:=GRH); // uF:UF->F
    US,_,UK,uK:=units_of_S_in_units_of_O(S,GRH); // US is a subgroup of UK
    return F,FtoK,UF,uF,US,UK,uK;
end function;

is_stored:=function(stored, S, GRH)
// Given the value stored in the attribute TotallyRealUnitGroup or TotallyRealPositiveUnitGroup of
// S, whether it can be returned when GRH is asked: if it is valid under GRH (see valid_for), and
// if it is a subgroup of the group returned by UnitGroup(S : GRH:=GRH). The latter changes when a
// unit group computed under GRH is computed again without GRH: the old subgroup is not a subgroup
// of the new group. UnitGroup is cheap here: a stored result valid for GRH implies that a stored
// unit group valid for GRH exists.
    return valid_for(stored[2],GRH) and IsIdentical(stored[3],UnitGroup(S : GRH:=GRH));
end function;

meet_in_US:=function(H, US, UK)
// Given subgroups H and US of UK, returns H meet US as a subgroup of US. The intersection is taken
// in UK, and written in US by coercion: no unit of S is computed.
    H_meet_US:=H meet US;
    return sub<US| [ US!(UK!H_meet_US.i) : i in [1..Ngens(H_meet_US)] ]>;
end function;

has_only_real_roots:=function(m)
// Given an irreducible polynomial m over Q (a minimal polynomial), returns whether all its complex
// roots are real. Exact: Magma's NumberOfRealRoots counts the real roots of a squarefree
// polynomial with integer coefficients. It must never get a polynomial with repeated roots (e.g.
// a characteristic polynomial) or a constant: Magma crashes on them.
    d:=Degree(m);
    if d eq 1 then
        return true; // rational elements are frequent: no call for them
    end if;
    mZ:=PolynomialRing(Integers())!(LCM([ Denominator(c) : c in Coefficients(m) ])*m);
    return NumberOfRealRoots(mZ) eq d;
end function;

has_alternating_coefficients:=function(m)
// Given a monic polynomial m of degree d, returns whether the coefficient of x^i has sign
// (-1)^(d-i) for every i (so none is zero). If so then m has no real root <= 0, since
// (-1)^d*m(-x) has positive coefficients. Conversely, a monic polynomial whose roots are all real
// and positive has such coefficients: up to these signs, they are the elementary symmetric
// functions of the roots. So a polynomial with only real roots has only positive roots if and only
// if its coefficients alternate in this way: no approximation of the roots is needed.
    d:=Degree(m);
    cf:=Coefficients(m);
    return forall{ i : i in [0..d] | Sign(cf[i+1]) eq (-1)^(d-i) };
end function;

real_signs:=function(F,us)
// Given a totally real étale algebra F and a sequence us of elements of F which are not
// zero-divisors, returns the matrix over F_2 whose i-th row has the signs (0 if positive, 1 if
// negative) of us[i] at the Dimension(F) homomorphisms F->RR: the ones of the first component, in
// the increasing order of the images of its primitive element, then the ones of the second, ...
// The signs are exact. Let L be a component, t its primitive element and f the minimal polynomial
// of t, of degree n. Rationals q_0<q_1<...<q_n are found, numerically, such that f changes sign
// between q_(j-1) and q_j. This is checked exactly, so each of these n intervals contains exactly
// one of the n roots of f; the precision is doubled until the check passes. For u=g(t) with g in
// Q[x], by the Sturm-Tarski theorem, the number of sign changes at q_(j-1) minus the one at q_j of
// the Sturm chain of f and f'*g is the sum of the signs of g at the roots of f between q_(j-1) and
// q_j: here, the sign of u at the j-th homomorphism L->RR. Only rational arithmetic is used.
    FF2:=FiniteField(2);
    Q:=Rationals();
    PQ:=PolynomialRing(Q);
    variations:=function(chain,q)
    // the number of sign changes of the values at q of the polynomials of the chain, without the
    // zeros
        sg:=[ s : p in chain | s ne 0 where s:=Sign(Evaluate(p,q)) ];
        return #[ i : i in [1..#sg-1] | sg[i] ne sg[i+1] ];
    end function;
    rows:=[ [ FF2 | ] : u in us ];
    comps:=Components(F);
    for k in [1..#comps] do
        L:=comps[k];
        assert IsTotallyReal(L); // otherwise the roots are never separated below
        n:=AbsoluteDegree(L);
        t:=PrimitiveElement(L);
        f:=PQ!MinimalPolynomial(t);
        prec:=30;
        repeat
            rts:=Sort([ Re(c) : c in Conjugates(t : Precision:=prec) ]);
            qs:=[ Q | Floor(rts[1])-1 ];
            for j in [1..n-1] do
                // a rational with a small denominator between the j-th and the (j+1)-th root, if
                // the two are told apart at this precision
                mid:=(rts[j]+rts[j+1])/2;
                e:=0;
                q:=Round(mid);
                while not (rts[j] lt q and q lt rts[j+1]) and e lt 4*prec do
                    e+:=1;
                    q:=Round(2^e*mid)/2^e;
                end while;
                Append(~qs,q);
            end for;
            Append(~qs,Ceiling(rts[n])+1);
            sf:=[ Sign(Evaluate(f,q)) : q in qs ];
            separated:=forall{ j : j in [1..n] | qs[j] lt qs[j+1] and sf[j]*sf[j+1] eq -1 };
            prec*:=2;
        until separated;
        df:=Derivative(f);
        // the coordinates of an element of L on the powers of t, from its coordinates in L (the
        // same ones when L is defined by one polynomial)
        Minv:=Matrix(Q,[ Eltseq(t^j) : j in [0..n-1] ])^-1;
        for i in [1..#us] do
            g:=PQ!Eltseq(Vector(Q,Eltseq(Components(us[i])[k]))*Minv);
            chain:=[ f, (df*g) mod f ];
            while chain[#chain] ne 0 do
                Append(~chain,-(chain[#chain-1] mod chain[#chain]));
            end while;
            Prune(~chain);
            v:=[ variations(chain,q) : q in qs ];
            for j in [1..n] do
                s:=v[j]-v[j+1];
                assert s in {1,-1}; // us[i] is not a zero-divisor
                Append(~rows[i],s eq 1 select FF2!0 else FF2!1);
            end for;
        end for;
    end for;
    return Matrix(FF2,rows);
end function;

//////////////////////////
// IsTotallyReal, IsTotallyRealPositive
//////////////////////////

///## Totally real and totally positive elements and units
/// Let $A$ be an étale algebra over $\mathbb{Q}$. An element $a$ of $A$ is called `totally real` if $\varphi(a)$ is a real number for every homomorphism $\varphi:A\to\mathbb{C}$, and `totally positive` if moreover $\varphi(a)>0$ for every such $\varphi$. In particular, a totally positive element is not a zero-divisor. Both properties are decided exactly, from the minimal polynomials of the components of $a$, and not from approximations of the complex numbers $\varphi(a)$.
/// The totally real elements of $A$ form a subalgebra $F$, called the `totally real subalgebra` of $A$: it is the product of the largest totally real subfields of the components of $A$ (see `TotallyRealSubAlgebra`). If $A$ has complex conjugation (see the section on totally real, CM and complex conjugation of étale algebras, with `IsTotallyReal`, `HasComplexConjugate` and `IsCMEtaleAlgebra`), then $F$ consists of the elements fixed by it. No complex conjugation is needed in this section: for example, in $\mathbb{Q}(\sqrt[3]{2})$ the totally real elements are the rational numbers.
/// For an order $S$ in $A$, the totally real units of $S$ and the totally positive ones are returned as subgroups of the group $S^*$ given by `UnitGroup(S)`. They are computed without writing down the units of $S$, so they work also when $S^*$ has a huge index in the unit group of the maximal order.

/// Returns whether $a$ is totally real, that is, whether $\varphi(a)$ is real for every homomorphism $\varphi$ from the algebra of $a$ to $\mathbb{C}$. The test is exact.
intrinsic IsTotallyReal(a::AlgEtQElt) -> BoolElt
{Returns whether a is totally real, that is, whether the image of a under every homomorphism from its algebra to CC is real. The test is exact.}
    types:=component_types(Parent(a));
    ca:=Components(a);
    for i in [1..#types] do
        if types[i] eq "CM" then
            if ca[i] ne ComplexConjugate(ca[i]) then
                return false;
            end if;
        elif types[i] eq "neither" and not has_only_real_roots(MinimalPolynomial(ca[i])) then
            return false;
        end if;
    end for;
    return true;
end intrinsic;

/// Returns whether $a$ is totally positive, that is, whether $\varphi(a)$ is real and positive for every homomorphism $\varphi$ from the algebra of $a$ to $\mathbb{C}$. The test is exact.
intrinsic IsTotallyRealPositive(a::AlgEtQElt) -> BoolElt
{Returns whether a is totally positive, that is, whether the image of a under every homomorphism from its algebra to CC is real and positive. The test is exact.}
    types:=component_types(Parent(a));
    ca:=Components(a);
    for i in [1..#types] do
        if types[i] eq "CM" and ca[i] ne ComplexConjugate(ca[i]) then
            return false;
        end if;
        // the roots of the minimal polynomial are the images of the component: they are real (in a
        // component which is neither totally real nor CM this is tested last, being the slowest
        // test), and positive
        m:=MinimalPolynomial(ca[i]);
        if not has_alternating_coefficients(m) or (types[i] eq "neither" and not has_only_real_roots(m)) then
            return false;
        end if;
    end for;
    return true;
end intrinsic;

//////////////////////////
// Totally Real SubAlgebra
//////////////////////////

/// Given an étale algebra $K$, returns its totally real subalgebra $F$, that is, the subalgebra of the totally real elements of $K$, together with an embedding $F\to K$. The algebra $F$ is the product of the largest totally real subfields of the components of $K$: for a CM-field this is the subfield fixed by complex conjugation, while for a component that is neither a CM-field nor totally real it is found among all the subfields of the component, which can be slow if there are many (for example, more than ten seconds for a field of degree $32$ with more than a hundred subfields). If $K$ is totally real, then $F$ is $K$ itself and the embedding is the identity.
intrinsic TotallyRealSubAlgebra(K::AlgEtQ) -> AlgEtQ,Map
{Given an étale algebra K, returns its totally real subalgebra F, that is, the subalgebra of the totally real elements of K, together with an embedding F->K. The algebra F is the product of the largest totally real subfields of the components of K: for a CM-field this is the subfield fixed by complex conjugation, while for a component that is neither a CM-field nor totally real it is found among all the subfields of the component, which can be slow if there are many (for example, more than ten seconds for a field of degree 32 with more than a hundred subfields). If K is totally real, then F is K itself and the embedding is the identity.}
    if not assigned K`TotallyRealSubAlgebra then
        if IsTotallyReal(K) then
            K`TotallyRealSubAlgebra:=<K,map<K->K | x:->x >>;
        else
            // The totally real elements of a field L form a subfield F_L, the largest totally real
            // subfield of L (the compositum of two totally real subfields is totally real), and F
            // is the product of the F_L over the components L of K. We take a generator b_L of
            // each F_L, with pairwise distinct minimal polynomials. These are then pairwise
            // coprime, so the minimal polynomial of b=(b_L)_L is their product, of degree the
            // dimension of F: b generates F.
            comps:=Components(K);
            types:=component_types(K);
            bs:=<>;
            ms:=[];
            for i in [1..#comps] do
                L:=comps[i];
                if types[i] eq "neither" then
                    // Among the subfields of L, the totally real one of largest degree is F_L.
                    // Subfields lists L and its proper subfields, but not Q: if none of them is
                    // totally real then F_L is Q.
                    tr:=[ sf : sf in Subfields(L) | IsTotallyReal(sf[1]) ];
                    if #tr eq 0 then
                        bL:=L!0;
                    else
                        _,j:=Max([ Degree(sf[1]) : sf in tr ]);
                        bL:=L!(tr[j][2](tr[j][1].1));
                    end if;
                else
                    // F_L is the subfield fixed by complex conjugation (the identity if L is
                    // totally real). Its degree N is the number of places of L (real embeddings
                    // and pairs of complex ones), and an element of F_L generates it if and only
                    // if its values at the N places are distinct, that is, if its minimal
                    // polynomial has degree N. a+conj(a), for a the primitive element of L, is
                    // tried first, but it can fail (e.g. it is 0 when a has trace 0, as for
                    // x^2+d). Then t_c = (a+c)*conj(a+c), for c = 0,1,2,...: its value at a place
                    // is |phi(a)+c|^2 (with phi a homomorphism to CC at that place), and two
                    // places give the same value for at most one c, since a is primitive. So at
                    // most N(N-1)/2 values of c fail.
                    r1,r2:=Signature(L);
                    N:=r1+r2;
                    a:=PrimitiveElement(L);
                    ac:=ComplexConjugate(a);
                    bL:=a+ac;
                    c:=0;
                    while Degree(MinimalPolynomial(bL)) ne N do
                        assert c le N*(N-1) div 2; // see above
                        bL:=(a+c)*(ac+c);
                        c+:=1;
                    end while;
                end if;
                // two components can give the same minimal polynomial (e.g. two components whose
                // largest totally real subfield is Q): b_L is shifted by an integer
                m:=MinimalPolynomial(bL);
                while m in ms do
                    bL+:=1;
                    m:=MinimalPolynomial(bL);
                end while;
                Append(~ms,m);
                Append(~bs,bL);
            end for;
            b:=K!bs;
            F:=EtaleAlgebra(MinimalPolynomial(b));
            dim:=Dimension(F);
            assert dim eq &+[ Degree(m) : m in ms ];
            bF:=PrimitiveElement(F);
            bF_pows:=[i gt 1 select Self(i-1)*bF else One(F) : i in [1..dim]];
            b_pows:=[i gt 1 select Self(i-1)*b else One(K) : i in [1..dim]];
            // the coordinates in the power basis of bF, with the inverse computed once (not a
            // system at every evaluation)
            Minv:=Matrix([ AbsoluteCoordinates(z) : z in bF_pows ])^-1;
            FtoK:=map<F->K | x:->DotProduct(b_pows,Eltseq(Vector(AbsoluteCoordinates(x))*Minv)) >;
            assert FtoK(PrimitiveElement(F)) eq b;
            K`TotallyRealSubAlgebra:=<F,FtoK>;
        end if;
    end if;
    return K`TotallyRealSubAlgebra[1],K`TotallyRealSubAlgebra[2];
end intrinsic;

//////////////////////////
// Totally Real Units
//////////////////////////

/// Given an order $S$ in an étale algebra, returns the group of totally real units of $S$, as a subgroup of $S^*$. The parameter `GRH` (default false) can be set to true to assume GRH: it is passed to `UnitGroup`. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.
intrinsic TotallyRealUnitGroup(S::AlgEtQOrd : GRH:=false) -> Grp
{Given an order S in an étale algebra, returns the group of totally real units of S, as a subgroup of S^*. The parameter GRH (default false) can be set to true to assume GRH: it is passed to UnitGroup. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.}
    if not assigned S`TotallyRealUnitGroup or not is_stored(S`TotallyRealUnitGroup,S,GRH) then
        F,FtoK,UF,uF,US,UK,uK:=totally_real_units_data(S,GRH);
        UFtoUK:=hom< UF->UK | [ (FtoK(uF(UF.i))@@uK) : i in [1..Ngens(UF)]]>;
        S`TotallyRealUnitGroup:=<meet_in_US(Image(UFtoUK),US,UK),GRH,US>;
    end if;
    return S`TotallyRealUnitGroup[1];
end intrinsic;

//////////////////////////
// Totally Real Positive Units
//////////////////////////

debug_test:=function(S,S_tot_pos_in_US,GRH)
// A costly test of the totally positive units of S, which does not use the signs at the real
// places. The totally positive units are totally real, and the squares of the totally real units
// are totally positive: so whether a totally real unit is totally positive depends only on its
// class modulo the squares of the totally real units, in a finite group. Each class is tested on a
// representative with the exact IsTotallyRealPositive. The units are written down as elements of
// the algebra: this fails when they are too large. With the same GRH as the caller: the groups
// are subgroups of the same UnitGroup(S).
    US,uS:=UnitGroup(S : GRH:=GRH); //uS:US->S
    T:=TotallyRealUnitGroup(S : GRH:=GRH);
    squares:=[ 2*T.i : i in [1..Ngens(T)] ];
    Q,q:=quo< T | squares >; // q:T->Q
    tot_pos:=[ g@@q : g in Q | IsTotallyRealPositive(uS(US!(g@@q))) ];
    return sub< US | [ US!g : g in squares cat tot_pos ] > eq S_tot_pos_in_US;
end function;

/// Given an order $S$ in an étale algebra, returns the group of totally positive units of $S$, as a subgroup of $S^*$. The signs of the units at the real places are computed exactly. The parameter `GRH` (default false) can be set to true to assume GRH: it is passed to `UnitGroup`. The output is stored in $S$: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.
intrinsic TotallyRealPositiveUnitGroup(S::AlgEtQOrd : GRH:=false) -> Grp
{Given an order S in an étale algebra, returns the group of totally positive units of S, as a subgroup of S^*. The signs of the units at the real places are computed exactly. The parameter GRH (default false) can be set to true to assume GRH: it is passed to UnitGroup. The output is stored in S: a result computed without GRH is returned also when GRH is assumed, while a result computed under GRH is computed again when it is asked without GRH.}
    if not assigned S`TotallyRealPositiveUnitGroup or not is_stored(S`TotallyRealPositiveUnitGroup,S,GRH) then
        F,FtoK,UF,uF,US,UK,uK:=totally_real_units_data(S,GRH);
        OF:=MaximalOrder(F);
        if IsIdentical(S,OF) then
            // S is the maximal order of a totally real algebra (F = K): the totally positive units
            // are generated by the squares and by the products of generators of UF with all signs
            // positive, the kernel of the matrix of signs
            signs:=real_signs(F,[ uF(UF.i) : i in [1..Ngens(UF)] ]);
            gens:=[ 2*UF.i : i in [1..Ngens(UF)] ] cat
                  [ &+[ UF | UF.i : i in [1..Ngens(UF)] | k[i] eq 1 ] : k in Basis(Kernel(signs)) ];
            assert2 forall{ g : g in gens | IsTotallyRealPositive(uF(g)) };
            S_tot_pos_in_US:=sub<UF|gens>; // US = UK = UF
        else
            // the totally positive units of S are those of the maximal order of F which lie in S:
            // they are computed, and stored, in OF once for all the orders of K
            T:=TotallyRealPositiveUnitGroup(OF : GRH:=GRH);
            S_tot_pos_in_US:=meet_in_US(sub<UK| [ (UF!T.i)@uF@FtoK@@uK : i in [1..Ngens(T)] ]>,US,UK);
        end if;
        assert3 debug_test(S,S_tot_pos_in_US,GRH);
        S`TotallyRealPositiveUnitGroup:=<S_tot_pos_in_US,GRH,US>;
    end if;
    return S`TotallyRealPositiveUnitGroup[1];
end intrinsic;

/* TESTS

    printf "### Testing TotRealPos:";
    //AttachSpec("../spec");
    PP<x>:=PolynomialRing(Integers());
    SetAssertions(2);

    // The method used before 2026-11: compute the units of S and take their discrete logarithm in
    // the unit group of the maximal order. Now US is used directly as a subgroup of it. The two
    // must give the same subgroups.
    old_tot_real:=function(S)
        K:=Algebra(S);
        F,FtoK:=TotallyRealSubAlgebra(K);
        UF,uF:=UnitGroup(MaximalOrder(F));
        UK,uK:=UnitGroup(MaximalOrder(K));
        UFtoUK:=hom< UF->UK | [ (FtoK(uF(UF.i))@@uK) : i in [1..Ngens(UF)]]>;
        US,uS:=UnitGroup(S);
        US_in_UK:=sub<UK| [(US.i)@uS@@uK : i in [1..Ngens(US)]]>;
        T:=Image(UFtoUK) meet US_in_UK;
        return sub<US| [ (uK(T.i))@@uS : i in [1..Ngens(T)] ]>;
    end function;
    old_tot_pos:=function(S)
        K:=Algebra(S);
        F,FtoK:=TotallyRealSubAlgebra(K);
        UF,uF:=UnitGroup(MaximalOrder(F));
        UK,uK:=UnitGroup(MaximalOrder(K));
        US,uS:=UnitGroup(S);
        US_in_UK:=sub<UK| [(US.i)@uS@@uK : i in [1..Ngens(US)]]>;
        FF2:=FiniteField(2);
        signs:=Matrix([[ Re(h(uF(UF.i))) gt 0 select (FF2!0) else (FF2!1) : h in HomsToC(F) ] : i in [1..Ngens(UF)]]);
        sol,ker:=Solution( signs , Vector([FF2!0 : i in [1..Dimension(F)]]));
        gens:=[ 2*UF.i : i in [1..Ngens(UF)] ] cat
              [ &+[ sol[i]+k[i] eq 1 select UF.i else 0*UF.i : i in [1..Ngens(UF)] ] : k in Basis(ker)];
        T:=sub<UK| [ g@uF@FtoK@@uK : g in gens ]> meet US_in_UK;
        return sub<US| [ (uK(T.i))@@uS : i in [1..Ngens(T)] ]>;
    end function;

    f:=x^8+16;
    A:=EtaleAlgebra(f);
    F:=PrimitiveElement(A);
    R:=Order([F,2/F]);
    oo:=FindOverOrders(R);
    for iS in [1..#oo] do
        S:=oo[iS];
        tr:=TotallyRealUnitGroup(S);
        tp:=TotallyRealPositiveUnitGroup(S);
        assert tr eq old_tot_real(S);
        assert tp eq old_tot_pos(S);
        // the generators are totally real, and totally positive
        US,uS:=UnitGroup(S);
        assert forall{ g : g in Generators(tr) | IsTotallyReal(uS(US!g)) };
        assert forall{ g : g in Generators(tp) | IsTotallyRealPositive(uS(US!g)) };
    end for;

    // An order whose unit group has huge index in the one of the maximal order: [O^*:E^*] has 20
    // digits. Its units of infinite order cannot be written down as elements, so the old method
    // fails, while the subgroups are computed inside the unit group of the maximal order. With
    // assertions at level 1, since debug_test (assert2) computes the units of E.
    SetAssertions(1);
    A:=EtaleAlgebra([NumberField(x^4+x^2+529),NumberField(x^8+16)]);
    E:=EquationOrder(A);
    assert Invariants(TotallyRealUnitGroup(E)) eq [2,0,0,0,0];
    assert Invariants(TotallyRealPositiveUnitGroup(E)) eq [0,0,0,0];
    // a+conj(a) does not always generate the totally real subalgebra (it is 0 for these)
    _<x>:=PolynomialRing(Integers());
    for f in [ (x^2+1)*(x^2+2), x^4+6*x^2+1 ] do
        F,FtoK:=TotallyRealSubAlgebra(EtaleAlgebra(f));
        assert Dimension(F) eq 2;
    end for;
    printf ".";
    SetAssertions(1);
    // A36: HasComplexConjugate holds also for totally real components (conjugation is the
    // identity); the CM-etale algebras are the ones without real embeddings; the totally real
    // subalgebra of a totally real algebra is the algebra itself, and of a mixed one the product of
    // the K^+ and of the totally real components; it is found also when a+conj(a) is 0 (trace zero
    // components)
    A:=EtaleAlgebra(x^2-2);
    assert HasComplexConjugate(A) and not IsCMEtaleAlgebra(A) and IsTotallyReal(A);
    F,FtoA:=TotallyRealSubAlgebra(A);
    assert IsIdentical(F,A) and forall{ z : z in AbsoluteBasis(A) | FtoA(z) eq z };
    O:=MaximalOrder(A);
    U,u:=UnitGroup(O);
    assert TotallyRealUnitGroup(O) eq U; // every unit is totally real
    assert #Invariants(TotallyRealPositiveUnitGroup(O)) eq 1; // generated by (1+sqrt(2))^2
    for f in [ (x^2+1)*(x^2-2), (x^2+1)*(x^2+2), x^4+6*x^2+1, (x^2+5)*(x^3-3*x+1) ] do
        A:=EtaleAlgebra(f);
        assert HasComplexConjugate(A) and not IsTotallyReal(A);
        F,FtoA:=TotallyRealSubAlgebra(A);
        N:=0;
        for L in Components(A) do
            r1,r2:=Signature(L);
            N+:=r1+r2;
        end for;
        assert Dimension(F) eq N and IsCMEtaleAlgebra(A) eq (2*N eq Dimension(A));
        assert forall{ z : z in AbsoluteBasis(F) | IsTotallyReal(FtoA(z)) };
    end for;
    printf ".";
    // Totally real and totally positive elements are defined by the homomorphisms to CC, in every
    // étale algebra: the tests below, in algebras without complex conjugation, gave an error
    // before 2026-12. Q(2^(1/3)): the totally real elements are the rational numbers.
    SetAssertions(2);
    A:=EtaleAlgebra(x^3-2);
    a:=PrimitiveElement(A);
    assert not HasComplexConjugate(A);
    assert IsTotallyReal(One(A)) and IsTotallyReal(A!(5/3)) and not IsTotallyReal(a) and not IsTotallyReal(a^2);
    assert IsTotallyRealPositive(One(A)) and IsTotallyRealPositive(A!(5/3)) and not IsTotallyRealPositive(-One(A));
    assert not IsTotallyRealPositive(Zero(A)) and not IsTotallyRealPositive(a) and not IsTotallyRealPositive(a^2+a+1);
    O:=MaximalOrder(A);
    assert Invariants(TotallyRealUnitGroup(O)) eq [2] and #TotallyRealPositiveUnitGroup(O) eq 1;
    // x^8-3: the totally real subfield is Q(sqrt(3)), generated by a^4
    A:=EtaleAlgebra(x^8-3);
    a:=PrimitiveElement(A);
    assert [ k : k in [1..8] | IsTotallyReal(a^k) ] eq [4,8];
    assert IsTotallyRealPositive(2+a^4) and IsTotallyRealPositive(2-a^4) and IsTotallyRealPositive(a^8);
    assert not IsTotallyRealPositive(a^4) and not IsTotallyRealPositive(a^4-2) and not IsTotallyRealPositive(a^2+2);
    // zero components, and a totally positive element with a tiny image: (s-1)^400 is about 10^-153
    // at one real place of Q(s), with s the square root of 2, and s-1 is negative at the other one
    A:=EtaleAlgebra([NumberField(x^3-2),NumberField(x^2+1),NumberField(x^2-2)]);
    assert IsTotallyReal(A!<1,0,1>) and not IsTotallyRealPositive(A!<1,0,1>) and IsTotallyRealPositive(A!<3,2,5>);
    assert not IsTotallyRealPositive(A!<1,1,-1>) and not IsTotallyReal(A!<1,Components(A)[2].1,1>);
    s:=Components(A)[3].1;
    assert IsTotallyRealPositive(A!<1,1,(s-1)^400>) and not IsTotallyRealPositive(A!<1,1,(s-1)^401>);
    assert not IsTotallyRealPositive(A!<1,1,-(s-1)^400>) and IsTotallyReal(A!<1,1,(s-1)^401>);
    printf ".";
    // The totally real subalgebra of every étale algebra: the product of the largest totally real
    // subfields of the components, with an injective homomorphism of algebras to K, whose image is
    // totally real and contains the given totally real elements. x^6+108 defines the splitting
    // field of x^3-2, which is Galois and without real embeddings, but not a CM-field: its largest
    // totally real subfield is Q. Two components can have the same totally real subfield.
    L3:=NumberField(x^3-2);
    L6:=NumberField(x^6+108);
    assert #Roots(x^3-2,L6) eq 3 and not HasComplexConjugate(L6);
    L12:=NumberField(x^12-2);
    tests:=[* <[L3],[1],[]>, <[NumberField(x^8-3)],[2],[<4>]>, <[L6],[1],[]>, <[NumberField(x^6-2)],[2],[<3>]>,
              <[L12],[2],[<6>]>, <[L3,NumberField(x^2+1),NumberField(x^2-2)],[1,1,2],[<0,0,1>]>, <[L3,L3],[1,1],[]>,
              <[L3,NumberField(x^4+x^2+529),NumberField(x^3-3*x+1)],[1,2,3],[<0,0,1>]>,
              <[NumberField(x^8-x-1),NumberField(x^8+16)],[1,4],[]> *];
    for t in tests do
        K:=EtaleAlgebra(t[1]);
        assert not HasComplexConjugate(K);
        F,m:=TotallyRealSubAlgebra(K);
        assert IsTotallyReal(F) and Sort([ Degree(L) : L in Components(F) ]) eq t[2];
        bas:=AbsoluteBasis(F);
        assert m(One(F)) eq One(K) and forall{ y : y in bas | IsTotallyReal(m(y)) };
        assert forall{ y : y in bas, z in bas | m(y*z) eq m(y)*m(z) };
        M:=Matrix([ AbsoluteCoordinates(m(y)) : y in bas ]);
        assert Rank(M) eq #bas;
        // the totally real elements given by the exponents of the generators of the components
        for e in t[3] do
            z:=K!< e[i] eq 0 select 0 else Components(K)[i].1^e[i] : i in [1..#e] >;
            assert IsTotallyReal(z) and Rank(VerticalJoin(M,Matrix([AbsoluteCoordinates(z)]))) eq #bas;
        end for;
    end for;
    printf ".";
    // The totally real units and the totally positive ones, in algebras without complex
    // conjugation: the membership of the units in a box agrees with the exact tests on the
    // elements.
    for fs in [ [x^3-2,x^2+1,x^2-2], [x^6-2] ] do
        K:=EtaleAlgebra([NumberField(f) : f in fs]);
        for S in [* MaximalOrder(K), EquationOrder(K) *] do
            U,u:=UnitGroup(S);
            T:=TotallyRealUnitGroup(S);
            Tp:=TotallyRealPositiveUnitGroup(S);
            assert Tp subset T;
            box:=[ &+[ e[i]*U.i : i in [1..Ngens(U)] ] : e in CartesianPower([-1..2],Ngens(U)) ];
            assert forall{ v : v in box | (v in T) eq IsTotallyReal(u(v)) };
            assert forall{ v : v in box | (v in Tp) eq IsTotallyRealPositive(u(v)) };
        end for;
    end for;
    printf ".";
    // The signs of the units at the real places are exact: the real roots of the defining
    // polynomial are separated by rationals, found numerically at precision 30, which is doubled
    // until the separation is verified. Here two roots agree to 40 and to 100 digits (10^40 +-
    // sqrt(2), 10^100 +- sqrt(3)), also in a product and for a cubic field; the index of the
    // totally positive units is known: 1+sqrt(2) has norm -1 and 2+sqrt(3) has norm 1, and
    // the units of the cubic field of conductor 9 have all the signs.
    fs:=[ (x-10^40)^2-2, (x-10^100)^2-3, ((x-10^40)^2-2)*(x^3-3*x+1), Evaluate(x^3-3*x+1,x-10^50) ];
    for i in [1..#fs] do
        A:=EtaleAlgebra(fs[i]);
        O:=MaximalOrder(A);
        U,u:=UnitGroup(O);
        Tp:=TotallyRealPositiveUnitGroup(O);
        assert Index(U,Tp) eq [4,2,32,8][i];
        assert forall{ j : j in [1..Ngens(Tp)] | IsTotallyRealPositive(u(U!Tp.j)) };
    end for;
    // real roots separated by rationals which are not integers: the real subfield of Q(zeta_13),
    // whose generator has its six images between -2 and 2; its units have all the signs
    A:=EtaleAlgebra(x^6+x^5-5*x^4-4*x^3+6*x^2+3*x-1);
    assert IsTotallyReal(A);
    O:=MaximalOrder(A);
    U,u:=UnitGroup(O);
    Tp:=TotallyRealPositiveUnitGroup(O);
    assert Index(U,Tp) eq 2^6 and forall{ j : j in [1..Ngens(Tp)] | IsTotallyRealPositive(u(U!Tp.j)) };
    printf ".";
    // The totally positive units of the maximal order OF of the totally real subalgebra F are
    // stored in OF (they depend only on F): the orders of the same algebra use the same subgroup
    K:=EtaleAlgebra((x^2+5)*(x^2-2)*(x^2-3));
    F,FtoK:=TotallyRealSubAlgebra(K);
    E:=EquationOrder(K); O:=MaximalOrder(K);
    TpE:=TotallyRealPositiveUnitGroup(E);
    OF:=MaximalOrder(F);
    assert assigned OF`TotallyRealPositiveUnitGroup;
    T:=OF`TotallyRealPositiveUnitGroup[1];
    TpO:=TotallyRealPositiveUnitGroup(O);
    assert IsIdentical(OF`TotallyRealPositiveUnitGroup[1],T);
    UF,uF:=UnitGroup(OF);
    assert forall{ j : j in [1..Ngens(T)] | IsTotallyRealPositive(uF(UF!T.j)) };
    UO,uO:=UnitGroup(O);
    assert forall{ j : j in [1..Ngens(TpO)] | IsTotallyRealPositive(uO(UO!TpO.j)) };
    assert old_tot_pos(E) eq TpE and old_tot_pos(O) eq TpO;
    printf ".";
    // With assertions at level 3 the totally positive units are also found class by class among
    // the totally real units of S modulo squares, with the exact test on the elements
    // (debug_test): in new algebras, since the groups are stored.
    // The equation order of the last algebra is left out: its units are too large for this test.
    SetAssertions(3);
    for fs in [ [x^2-2], [x^4+1], [x^3-2,x^2+1,x^2-2], [x^6-2], [x^4+x^2+529,x^3-3*x+1] ] do
        K:=EtaleAlgebra([NumberField(f) : f in fs]);
        Tp:=TotallyRealPositiveUnitGroup(MaximalOrder(K));
        if #fs ne 2 then
            Tp:=TotallyRealPositiveUnitGroup(EquationOrder(K));
        end if;
    end for;
    SetAssertions(1);
    // a totally real field which is not defined by one polynomial (at level 1: at level 2 Order
    // tests that its generators are integral, which fails for such fields)
    A:=EtaleAlgebra([NumberField([x^2-2,x^2-3] : Abs)]);
    O:=MaximalOrder(A);
    U,u:=UnitGroup(O);
    Tp:=TotallyRealPositiveUnitGroup(O);
    assert TotallyRealUnitGroup(O) eq U and Invariants(Tp) eq [0,0,0];
    assert forall{ j : j in [1..Ngens(Tp)] | IsTotallyRealPositive(u(U!Tp.j)) };
    printf ".";
    // The parameter GRH is passed to UnitGroup, and the groups are stored with it: a group computed
    // under GRH is computed again when it is asked without GRH, and a group computed without GRH is
    // returned also under GRH. The groups are subgroups of UnitGroup(S) with the same GRH, also
    // after the unit group is computed again. In fresh algebras: the unit groups are stored.
    SetAssertions(2);
    for i in [1,2] do
        K:=EtaleAlgebra((x^2+5)*(x^2-2)*(x^2-3));
        S:=i eq 1 select EquationOrder(K) else MaximalOrder(K);
        T1:=TotallyRealUnitGroup(S : GRH:=true);
        Tp1:=TotallyRealPositiveUnitGroup(S : GRH:=true);
        U1,u1:=UnitGroup(S : GRH:=true);
        assert Tp1 subset T1 and T1 subset U1;
        assert forall{ g : g in Generators(Tp1) | IsTotallyRealPositive(u1(U1!g)) };
        T2:=TotallyRealUnitGroup(S);
        Tp2:=TotallyRealPositiveUnitGroup(S);
        U2,u2:=UnitGroup(S);
        assert not IsIdentical(T1,T2) and not IsIdentical(Tp1,Tp2) and not IsIdentical(U1,U2);
        assert Tp2 subset T2 and T2 subset U2;
        assert IsIdentical(T2,TotallyRealUnitGroup(S : GRH:=true));
        assert IsIdentical(Tp2,TotallyRealPositiveUnitGroup(S : GRH:=true));
        assert Invariants(T1) eq Invariants(T2) and Invariants(Tp1) eq Invariants(Tp2);
        assert forall{ g : g in Generators(Tp2) | IsTotallyRealPositive(u2(U2!g)) };
    end for;
    // A unit group computed under GRH, whose conductor sequence is then computed again without GRH
    // by IsPrincipal (the class number of O is 1, so an ideal of S which is not principal reaches
    // it): the groups asked under GRH are subgroups of UnitGroup(S : GRH:=true).
    K:=EtaleAlgebra((x^2+1)*(x^2-2));
    S:=Order([2*PrimitiveElement(K)]);
    P,p:=PicardGroup(S : GRH:=true);
    assert #PicardGroup(MaximalOrder(K) : GRH:=true) eq 1 and #P eq 8;
    _:=UnitGroup(S : GRH:=true);
    assert not IsPrincipal(p(P.1));
    T:=TotallyRealUnitGroup(S : GRH:=true);
    Tp:=TotallyRealPositiveUnitGroup(S : GRH:=true);
    U,u:=UnitGroup(S : GRH:=true);
    assert Tp subset T and T subset U and Invariants(T) eq Invariants(TotallyRealUnitGroup(S));
    assert forall{ g : g in Generators(Tp) | IsTotallyRealPositive(u(U!g)) };
    // debug_test (assert3) with GRH
    SetAssertions(3);
    K:=EtaleAlgebra([NumberField(f) : f in [x^3-2,x^2+1,x^2-2]]);
    Tp:=TotallyRealPositiveUnitGroup(EquationOrder(K) : GRH:=true);
    SetAssertions(1);
    printf ".";
    printf " all good!";
*/

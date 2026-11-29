/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////



freeze;

declare attributes AlgEtQ:TotallyRealSubAlgebra;
declare attributes AlgEtQOrd:TotallyRealUnitGroup;
declare attributes AlgEtQOrd:TotallyRealPositiveUnitGroup;

import "PicardGroup.m" : conductor_sequence;

units_of_S_in_units_of_O:=function(S)
// Given an order S, returns US,uS:=UnitGroup(S) and the unit group UK,uK of the maximal order, such
// that US is a subgroup of UK. No unit of S is computed: for a non-maximal S, UnitGroup(S) is the
// kernel of a map from UK (see conductor_sequence in PicardGroup.m). This matters when the
// index of US in UK is huge: then the units of S have huge exponents on the generators of UK, and
// they cannot be written down as elements of the algebra.
    US,uS:=UnitGroup(S);
    if IsMaximal(S) then
        return US,uS,US,uS;
    end if;
    data:=conductor_sequence(S,false); // already computed by UnitGroup(S)
    assert IsIdentical(US,data`K); // US is the subgroup data`K of data`UO
    return US,uS,data`UO,data`uO;
end function;

totally_real_units_data:=function(S)
// Given an order S in an algebra K with complex conjugation, returns the totally real subalgebra F
// of K with its embedding FtoK, the unit group UF,uF of the maximal order of F, US:=UnitGroup(S),
// and the unit group UK,uK of the maximal order of K, of which US is a subgroup (see
// units_of_S_in_units_of_O). Shared by TotallyRealUnitGroup and TotallyRealPositiveUnitGroup.
    K:=Algebra(S);
    F,FtoK:=TotallyRealSubAlgebra(K);
    OF:=MaximalOrder(F); // computing OF is not optimal, and possibly avoidable
                         // on the other hand, to compute US, one needs OK
    UF,uF:=UnitGroup(OF); // uF:UF->F
    US,_,UK,uK:=units_of_S_in_units_of_O(S); // US is a subgroup of UK
    return F,FtoK,UF,uF,US,UK,uK;
end function;

meet_in_US:=function(H, US, UK)
// Given subgroups H and US of UK, returns H meet US as a subgroup of US. The intersection is taken
// in UK, and written in US by coercion: no unit of S is computed.
    H_meet_US:=H meet US;
    return sub<US| [ US!(UK!H_meet_US.i) : i in [1..Ngens(H_meet_US)] ]>;
end function;

//////////////////////////
// IsTotallyReal, IsTotallyRealPositive
//////////////////////////

///## Totally real and totally positive elements and units
/// Let $K$ be an étale algebra with complex conjugation (every component is a CM-field or totally real, see `HasComplexConjugate`), and $F$ its totally real subalgebra (see `TotallyRealSubAlgebra`). The totally real and the totally positive elements are defined in the section on complex conjugation above. For an order $S$ in $K$, the totally real units of $S$ and the totally positive ones are returned as subgroups of the group $S^*$ given by `UnitGroup(S)`. They are computed without writing down the units of $S$, so they work also when $S^*$ has a huge index in the unit group of the maximal order.

/// Returns whether $a$ is totally real.
intrinsic IsTotallyReal(a::AlgEtQElt) -> BoolElt
{Returns whether a is totally real.}
    return a eq ComplexConjugate(a);
end intrinsic;

/// Returns whether the étale algebra $A$ is totally real, that is, whether every component is a totally real field.
intrinsic IsTotallyReal(A::AlgEtQ) -> BoolElt
{Returns whether the étale algebra A is totally real, that is, whether every component is a totally real field.}
    return forall{ L : L in Components(A) | IsTotallyReal(L) };
end intrinsic;

/// Returns whether $a$ is totally positive, that is, totally real and with positive image under every homomorphism $\varphi:A\to\mathbb{C}$.
intrinsic IsTotallyRealPositive(a::AlgEtQElt) -> BoolElt
{Returns whether a is totally positive, that is, totally real and with positive image in CC.}
    return IsTotallyReal(a) and forall{ h : h in HomsToC(Parent(a)) | Re(h(a)) gt 0 };
end intrinsic;

//////////////////////////
// Totally Real SubAlgebra
//////////////////////////

/// Given an étale algebra $K$ with complex conjugation (every component is a CM-field or totally real), returns its totally real subalgebra $F$, that is, the subalgebra fixed by complex conjugation, together with an embedding $F\to K$. If $K$ is totally real, then $F$ is $K$ itself and the embedding is the identity.
intrinsic TotallyRealSubAlgebra(K::AlgEtQ) -> AlgEtQ,Map
{Given an étale algebra K with complex conjugation (every component is a CM-field or totally real), returns its totally real subalgebra F, that is, the subalgebra fixed by complex conjugation, together with an embedding F->K. If K is totally real, then F is K itself and the embedding is the identity.}
    if not assigned K`TotallyRealSubAlgebra then
        require HasComplexConjugate(K) : "the algebra must have a complex conjugation: every component must be a CM-field or totally real";
        if IsTotallyReal(K) then
            // complex conjugation is the identity
            K`TotallyRealSubAlgebra:=<K,map<K->K | x:->x >>;
        else
            // K^+ is the product of the totally real subfields of the CM components and of the
            // totally real components: its dimension N is the number of places of K (real
            // embeddings and pairs of complex ones). An element b of K^+ generates it if and only
            // if its values at the N places are distinct, that is, if its minimal polynomial has
            // degree N. a+conj(a), for a the primitive element, is tried first, but it can fail
            // (e.g. it is 0 when a has trace 0 in every component, as for x^2+d). Then t_c =
            // (a+c)*conj(a+c), for c = 0,1,2,...: its value at a place is |phi(a)+c|^2 (with phi a
            // homomorphism to CC at that place), and two places give the same value for at most one
            // c, since a is primitive. So at most N(N-1)/2 values of c fail.
            N:=0;
            for L in Components(K) do
                r1,r2:=Signature(L);
                N+:=r1+r2;
            end for;
            a:=PrimitiveElement(K);
            ac:=ComplexConjugate(a);
            b:=a+ac;
            c:=0;
            while Degree(MinimalPolynomial(b)) ne N do
                assert c le N*(N-1) div 2; // see above
                b:=(a+c)*(ac+c);
                c+:=1;
            end while;
            F:=EtaleAlgebra(MinimalPolynomial(b));
            dim:=Dimension(F);
            assert dim eq N;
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

/// Given an order $S$ in a CM-étale algebra, returns the group of totally real units of $S$, as a subgroup of $S^*$.
intrinsic TotallyRealUnitGroup(S::AlgEtQOrd) -> Grp
{Given an order S in a CM étale algebra, returns the group of totally real units of S, as a subgroup of S^*.}
    if not assigned S`TotallyRealUnitGroup then
        F,FtoK,UF,uF,US,UK,uK:=totally_real_units_data(S);
        UFtoUK:=hom< UF->UK | [ (FtoK(uF(UF.i))@@uK) : i in [1..Ngens(UF)]]>;
        S`TotallyRealUnitGroup:=meet_in_US(Image(UFtoUK),US,UK);
    end if;
    return S`TotallyRealUnitGroup;
end intrinsic;

//////////////////////////
// Totally Real Positive Units
//////////////////////////

debug_test:=function(S,S_tot_pos_in_US)
// this test is quite costly!
// it loops over the subgroups of S*/<v*bar(v) : v in S^*> meet S^* to find the totally positive
// units
    zbS:=ZBasis(S);
    T:=Order(zbS cat [ ComplexConjugate(z) : z in zbS ]); // T=S*bar(S)
    UT,uT:=UnitGroup(T); //uT:UT->T
    US, uS := UnitGroup(S); //uS:US->S
    gensUinS:=[ uS(US.i) : i in [1..Ngens(US)]];
    // <v*bar(v) : v in S^*> in UT
    USUSb:=sub< UT | [ (g*ComplexConjugate(g))@@uT : g in gensUinS ]>;
    USinUT:=sub<UT | [ g@@uT : g in gensUinS ]>;
    Q,q:=quo< USinUT | USinUT meet USUSb >; // q:=USinUT->Q
                                            // Q = S*/<v bar(v) : v in S*> meet S* in UT
    subs:=Subgroups(Q);
    subs_tp:=[]; // subs of tot pos elements
    for H0 in subs do
        H:=H0`subgroup;
        gensH_inK:=[ uT((Q!H.i)@@q) : i in [1..Ngens(H)]];
        if forall{ g : g in gensH_inK | IsTotallyRealPositive(g)} then
            Append(~subs_tp,H);
        end if;
    end for;
    Htp:=&+subs_tp; // in Q
    Htp:=Htp@@q; // in USinUT
    gens_Htp_inK:=[Htp.i@uT : i in [1..Ngens(Htp)]];
    assert forall{ g : g in gens_Htp_inK | IsTotallyRealPositive(g) };
    Htp:=sub<US| [g@@uS : g in gens_Htp_inK ]>;
    return Htp eq S_tot_pos_in_US;
end function;

/// Given an order $S$ in a CM-étale algebra, returns the group of totally positive units of $S$, as a subgroup of $S^*$.
intrinsic TotallyRealPositiveUnitGroup(S::AlgEtQOrd) -> Grp
{Given an order S in a CM étale algebra, returns the group of totally positive totally real units of S, as a subgroup of S^*.}
    if not assigned S`TotallyRealPositiveUnitGroup then
        F,FtoK,UF,uF,US,UK,uK:=totally_real_units_data(S);
        FF2:=FiniteField(2);
        signs:=Matrix([[ Re(h(uF(UF.i))) gt 0 select (FF2!0) else (FF2!1) : h in HomsToC(F) ] : i in [1..Ngens(UF)]]);
        sol,ker:=Solution( signs , Vector([FF2!0 : i in [1..Dimension(F)]]));
        UF_tot_pos_gens:=   [ 2*UF.i : i in [1..Ngens(UF)] ] cat
                            [ &+[ sol[i]+k[i] eq 1 select UF.i else 0*UF.i : i in [1..Ngens(UF)] ] : k in Basis(ker)] ;
        assert3 debug_test(MaximalOrder(F),sub<UF|UF_tot_pos_gens>);
        S_tot_pos_in_US:=meet_in_US(sub<UK| [ g@uF@FtoK@@uK : g in UF_tot_pos_gens ]>,US,UK);
        assert3 debug_test(S,S_tot_pos_in_US);
        S`TotallyRealPositiveUnitGroup:=S_tot_pos_in_US;
    end if;
    return S`TotallyRealPositiveUnitGroup;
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
    printf " all good!";
*/

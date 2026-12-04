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

declare verbose ICMAbstract, 3;

import "PicardGroup.m" : valid_for;

declare attributes AlgEtQOrd: ICMAbstractRep;

declare type AlgEtQICM[AlgEtQICMElt];

declare attributes AlgEtQICM : Order,
                               GRH, // whether GRH is assumed for the Picard groups, see
                                    // IdealClassMonoidAbstract
                               PicardGroups, // an associative array T -> <PT,pT,flag>: the Picard
                                             // groups used by the monoid, with the GRH flag of
                                             // PicardGroup(T) (whether it depends on GRH), see
                                             // pinned_picard_group
                               ExtensionMapsPics, // an associative array with extension maps
                                                  // Pic(S)->Pic(T)
                               Map,
                               One;

declare attributes AlgEtQICMElt : Parent,
                                  WEClass,
                                  PicClass,
                                  IsOne,
                                  IsInvertibleInMultiplicatorRing,
                                  HashValue; // the integer returned by Hash

///## Abstract representation of the ideal class monoid
/// The second method to compute the ideal class monoid of an order $R$, returns an abstract representation of $\mathcal{I}(R)$ with type `AlgEtQICM` together with a map to a set of representatives. Each class has type `AlgEtQICMElt`, and it is internally represented as a pair consisting of a weak equivalence class (of type `AlgEtQWECMElt`) and an element of the representation of $\mathrm{Pic}(S)$ (as an abstract abelian group), where $S$ is the corresponding multiplicator ring. This representation is more efficient than the previous one, since it does not need to compute in advance and store a representative for each ideal class.
/// Ideal classes can be created using the coercion operator `!` starting from an overorder $S$ of $R$ or a fractional $S$-ideal. Ideal classes can be multiplied using the operator `*`.

//////////////////
// AlgEtQICMElt //
//////////////////

///hide-all
function CreateAlgEtQICMElt(icm,yw,y_inv,pT)
// given the ideal class monoid of R, a weak equivalence class of R, an element of the (abstract)
// picard group of an overorder of R, with its map pT:=Pic(T)-> ideals, it creates the corresponding
// ideal class.
    x:=New(AlgEtQICMElt);
    x`Parent:=icm;
    x`WEClass:=yw;
    x`PicClass:=<y_inv,pT>;
    return x;
end function;

intrinsic Print(x::AlgEtQICMElt)
{Print the element.}
    printf "ideal class over the %o", Order(Parent(x));
end intrinsic;

intrinsic IsCoercible(icm::AlgEtQICM, x::.) -> BoolElt, .
{Return whether the element is coercible into icm and the result of the coercion if so.}
    // IsIdentical: a class of another monoid of the same order (e.g. one computed with another GRH)
    // is an element of other Picard groups (see pinned_picard_group): it goes through its
    // representative, as for an overorder. The inclusions of the orders are tested by the
    // conditions.
    if Type(x) eq AlgEtQICMElt and IsIdentical(Parent(x),icm) then
        return true,x;
    elif Type(x) eq AlgEtQICMElt and Order(icm) subset Order(Parent(x)) then
        return true,RestrictToSuborder(RepresentativeMap(Parent(x))(x),Order(icm) : Check:=false)@@RepresentativeMap(icm);
    elif Type(x) eq AlgEtQIdl and Order(icm) subset Order(x) then
        return true,RestrictToSuborder(x,Order(icm) : Check:=false)@@RepresentativeMap(icm);
    elif Type(x) eq AlgEtQOrd and Order(icm) subset x then
        return true,RestrictToSuborder(OneIdeal(x),Order(icm) : Check:=false)@@RepresentativeMap(icm);
    else
        return false,"";
    end if;
end intrinsic;
///hide-none

/// Coerce $x$ into $\mathrm{icm}$, when possible.
intrinsic '!'(icm::AlgEtQICM, x::.) -> AlgEtQICMElt
{Coerce x into icm, when possible.}
    bool,x:=IsCoercible(icm,x);
    require bool : "The element must be coercible into the ideal class monoid.";
    return x;
end intrinsic;

/// Returns whether $x$ is in $\mathrm{icm}$.
intrinsic 'in'(x::AlgEtQICMElt,icm::AlgEtQICM) -> BoolElt
{Returns whether x is in icm.}
    return Parent(x) cmpeq icm;
end intrinsic;

/// Returns the parent of $x$, that is, the ideal class monoid it belongs to.
intrinsic Parent(x::AlgEtQICMElt)->AlgEtQICM
{Returns the parent of x, that is, the ideal class monoid it belongs to.}
    return x`Parent;
end intrinsic;

/// Returns the weak equivalence class of $x$.
intrinsic WEClass(x::AlgEtQICMElt)->AlgEtQWECMElt
{Returns the weak equivalence class of x.}
    return x`WEClass;
end intrinsic;

/// Returns the element of the abstract abelian group representing the Picard group $\mathrm{Pic}(T)$, where $T$ is the multiplicator ring of $x$, together with the map from $\mathrm{Pic}(T)$ to the set of representing ideals.
intrinsic PicClass(x::AlgEtQICMElt)->GrpAbElt,Map
{Returns the element of the abstract abelian group representing the Picard group Pic(T), where T is the multiplicator ring of x, together with the map from Pic(T) to the set of representing ideals.}
    return Explode(x`PicClass);
end intrinsic;

/// Returns a deterministically computed ideal representing the given ideal class. This is not stored in an attribute to save memory.
intrinsic Ideal(x::AlgEtQICMElt)->AlgEtQIdl
{Returns a deterministically computed ideal representing the given ideal class. This is not stored in an attribute to save memory.}
    m:=RepresentativeMap(Parent(x));
    return m(x);
end intrinsic;

/// Returns the multiplicator ring of the given ideal class.
intrinsic MultiplicatorRing(x::AlgEtQICMElt)->AlgEtQOrd
{Returns the multiplicator ring of the given ideal class.}
    return MultiplicatorRing(WEClass(x));
end intrinsic;

/// Returns whether the two elements define the same class.
intrinsic 'eq'(x::AlgEtQICMElt,y::AlgEtQICMElt)->BoolElt
{Returns whether the two elements define the same class.}
    if not IsIdentical(Parent(x),Parent(y)) and Parent(x) eq Parent(y) then
        // another monoid of the same order, with other Picard groups (see pinned_picard_group)
        y:=Parent(x)!y;
    end if;
    return WEClass(x) eq WEClass(y) and PicClass(x) eq PicClass(y);
end intrinsic;

/// Returns a hash value of the ideal class, computed from its weak equivalence class and from the coordinates of its class in the Picard group, so that equal classes have the same hash value. The value is stored in the attribute `HashValue`. Magma uses it to build sets, indexed sets and associative arrays of ideal classes: only ideal classes with the same hash value are compared with `eq`. Different ideal classes might have the same hash value: this only costs an extra comparison.
intrinsic Hash(x::AlgEtQICMElt) -> RngIntElt
{Returns a hash value of the ideal class, computed from its weak equivalence class and from the coordinates of its class in the Picard group, so that equal classes have the same hash value. The value is stored in the attribute HashValue. Magma uses it to build sets, indexed sets and associative arrays of ideal classes: only ideal classes with the same hash value are compared with eq. Different ideal classes might have the same hash value: this only costs an extra comparison.}
    if not assigned x`HashValue then
        x`HashValue:=Hash([Hash(WEClass(x))] cat Eltseq(PicClass(x)));
    end if;
    return x`HashValue;
end intrinsic;

//////////////////////////////////////////////
// Operations and extension map between Pic //
//////////////////////////////////////////////

pinned_picard_group:=function(icm,T)
// Given the icm of an order R and an overorder T of R, returns PicardGroup(T : GRH:=icm`GRH) as
// it was at the first call, stored in the attribute PicardGroups of icm. The classes of icm keep
// elements of these groups, while PicardGroup computes and stores a new group when a result
// computed under GRH is asked without GRH (e.g. by ICM): every operation of icm uses this function
// instead of PicardGroup.
    if not assigned icm`PicardGroups then
        icm`PicardGroups:=AssociativeArray();
    end if;
    if not IsDefined(icm`PicardGroups,T) then
        PT,pT:=PicardGroup(T : GRH:=icm`GRH);
        // the flag stored with the group: false also under GRH if PicardGroup returned a group
        // computed without GRH
        assert IsIdentical(T`PicardGroup[1],PT);
        icm`PicardGroups[T]:=<PT,pT,T`PicardGroup[3]>;
    end if;
    return icm`PicardGroups[T][1],icm`PicardGroups[T][2];
end function;

uses_GRH:=function(icm)
// Whether the classes of icm computed so far depend on GRH: icm was asked with GRH and one of the
// Picard groups it uses was computed under GRH. A monoid asked with GRH whose groups were all
// computed without GRH (e.g. stored by ICM before) holds without GRH, as ICM and ICM_bar store the
// flag actually used.
    return icm`GRH and assigned icm`PicardGroups and
                       exists{ T : T in Keys(icm`PicardGroups) | icm`PicardGroups[T][3] };
end function;

ext_map_Pic:=function(icm,S)
// this function takes as input the icm of an order R, and an overorder S of R.
// it returns the extension map Pic(R)->Pic(S), between the groups of pinned_picard_group.
// this populates the attribute ExtensionMapsPics of icm
    if not assigned icm`ExtensionMapsPics then
        icm`ExtensionMapsPics:=AssociativeArray();
    end if;
    test:=IsDefined(icm`ExtensionMapsPics,S);
    if not test then
        // as ExtensionHomPicardGroups, which would use the groups stored now in R and S
        R:=Order(icm);
        PR,pR:=pinned_picard_group(icm,R);
        PS,pS:=pinned_picard_group(icm,S);
        if S eq R then
            icm`ExtensionMapsPics[S]:=IdentityHomomorphism(PR);
        else
            icm`ExtensionMapsPics[S]:=hom<PR->PS|[ExtendToOverorder(PR.i@pR,S : Check:=false)@@pS : i in [1..Ngens(PR)]]>;
        end if;
    end if;
    return icm`ExtensionMapsPics[S];
end function;

/// Returns the ideal class corresponding to the product of the two given ideal classes.
intrinsic '*'(x::AlgEtQICMElt,y::AlgEtQICMElt)->AlgEtQICMElt
{Returns the ideal class corresponding to the product of the two given ideal classes.}
    icm:=Parent(x);
    require icm eq Parent(y) : "The classes must belong to the same ideal class monoid.";
    if not IsIdentical(icm,Parent(y)) then
        // another monoid of the same order, with other Picard groups (see pinned_picard_group)
        y:=icm!y;
    end if;
    Sx:=MultiplicatorRing(x);
    Sy:=MultiplicatorRing(y);
    wxy:=WEClass(x)*WEClass(y);
    Sxy:=MultiplicatorRing(wxy);
    _,pxy:=pinned_picard_group(icm,Sxy);
    ext_x:=ext_map_Pic(icm,Sx);
    ext_y:=ext_map_Pic(icm,Sy);
    ext_xy:=ext_map_Pic(icm,Sxy);
    M := ColonIdeal(Ideal(WEClass(x))*Ideal(WEClass(y)), Ideal(wxy));
    // M is an ideal of R = Order(icm), and Sxy is an overorder of R
    pic_xy:=ExtendToOverorder(M,Sxy : Check:=false)@@pxy + PicClass(x)@@ext_x@ext_xy + PicClass(y)@@ext_y@ext_xy;
    return CreateAlgEtQICMElt(icm,wxy,pic_xy,pxy);
end intrinsic;

/// Given an ideal class $x$ and a non-negative integer $n$, returns the ideal class $x^n$.
intrinsic '^'(x::AlgEtQICMElt,n::RngIntElt)->AlgEtQICMElt
{Given an ideal class x and a non-negative integer n, returns the ideal class x^n.}
    require n ge 0 : "The integer must be non-negative.";
    if n eq 0 then
        return One(Parent(x));
    elif n eq 1 then
        return x;
    else
        // Repeated squaring through '*' never forms Ideal(WEClass(x))^n, whose size grows with n.
        y:=x^(n div 2);
        y:=y*y;
        return IsOdd(n) select y*x else y;
    end if;
end intrinsic;

/////////
// icm //
/////////

/// Returns the ideal class monoid of the given order together with a map (with preimages) sending each class to a representative (determined by `WeakEquivalenceClassMonoid` and `PicardGroup`). The parameter `GRH` (default false) can be set to true to assume GRH: it is used for all the Picard groups of the overorders, also by the operations on the classes. The monoid keeps the Picard groups it uses, so that its classes remain valid after the Picard groups of the overorders are computed again without GRH (e.g. by `ICM`). The output is stored in $R$: a monoid computed without GRH is returned also when GRH is assumed, while one computed under GRH is computed again when it is asked without GRH (as for `PicardGroup`), unless none of the Picard groups it has used depends on GRH (e.g. because they had been computed before without GRH): then it is returned, and it does not assume GRH from then on.
intrinsic IdealClassMonoidAbstract(R::AlgEtQOrd : GRH:=false) -> AlgEtQICM,Map
{Returns the ideal class monoid of the given order together with a map (with preimages) sending each class to a representative (determined by WeakEquivalenceClassMonoid and PicardGroup). The parameter GRH (default false) can be set to true to assume GRH: it is used for all the Picard groups of the overorders, also by the operations on the classes. The monoid keeps the Picard groups it uses, so that its classes remain valid after the Picard groups of the overorders are computed again without GRH (e.g. by ICM). The output is stored in R: a monoid computed without GRH is returned also when GRH is assumed, while one computed under GRH is computed again when it is asked without GRH (as for PicardGroup), unless none of the Picard groups it has used depends on GRH (e.g. because they had been computed before without GRH): then it is returned, and it does not assume GRH from then on.}
    if assigned R`ICMAbstractRep and not GRH and R`ICMAbstractRep`GRH and not uses_GRH(R`ICMAbstractRep) then
        // asked with GRH, but nothing computed so far depends on it: the monoid is kept, and it
        // does not assume GRH from now on (the Picard groups it still has to use are computed
        // without GRH)
        R`ICMAbstractRep`GRH:=false;
    end if;
    if not assigned R`ICMAbstractRep or not valid_for(R`ICMAbstractRep`GRH,GRH) then
        icm:=New(AlgEtQICM);
        W,w:=WeakEquivalenceClassMonoidAbstract(R);
        icm`Order:=R;
        icm`GRH:=GRH;

        img:=function(x)
            xw:=WEClass(x);
            xinv,pT:=PicClass(x); // an element of Pic(T), for an overorder T of R
            return w(xw)*RestrictToSuborder(pT(xinv),R : Check:=false);
        end function;
        preimg:=function(y)
            assert Order(y) eq R;
            yw:=y@@w;
            y_inv:=ColonIdeal(y,Ideal(yw)); // Ideal(yw)*y_inv = y
            T:=MultiplicatorRing(y);
            _,pT:=pinned_picard_group(icm,T);
            y_inv:=ExtendToOverorder(y_inv,T : Check:=false)@@pT; // y_inv is an R-ideal
            return CreateAlgEtQICMElt(icm,yw,y_inv,pT);
        end function;
        m:=map<icm->PowerStructure(AlgEtQIdl)|x:->img(x) ,
                                              y:->preimg(y)>;
        icm`Map:=m;
        R`ICMAbstractRep:=icm;
    end if;
    return R`ICMAbstractRep,R`ICMAbstractRep`Map;
end intrinsic;

////////////////////////////////////
// AlgEtQICMElt : special classes //
////////////////////////////////////

/// Returns whether the given ideal class is the neutral element of the ideal class monoid it belongs to.
intrinsic IsOne(x::AlgEtQICMElt)->BoolElt
{Returns whether the given ideal class is the neutral element of the ideal class monoid it belongs to.}
    if not assigned x`IsOne then
        x`IsOne:=x eq One(Parent(x));
    end if;
    return x`IsOne;
end intrinsic;

/// Returns whether the given ideal class is invertible in its own multiplicator ring.
intrinsic IsInvertibleInMultiplicatorRing(x::AlgEtQICMElt)->BoolElt
{Returns whether the given ideal class is invertible in its own multiplicator ring.}
    if not assigned x`IsInvertibleInMultiplicatorRing then
        x`IsInvertibleInMultiplicatorRing:=IsIdempotent(WEClass(x));
    end if;
    return x`IsInvertibleInMultiplicatorRing;
end intrinsic;

//////////////////////////////////////////////////
// AlgEtQICM : attributes and basic properties //
/////////////////////////////////////////////////

///hide-all
intrinsic Print(W::AlgEtQICM)
{Print the ideal class monoid.}
    printf "Ideal class monoid of %o", Order(W);
end intrinsic;
///hide-none

/// Returns the order of the given ideal class monoid.
intrinsic Order(icm::AlgEtQICM)->AlgEtQOrd
{Returns the order of the given ideal class monoid.}
    return icm`Order;
end intrinsic;

/// Returns the map from the given ideal class monoid to the set of ideals which returns the representative of each class.
intrinsic RepresentativeMap(icm::AlgEtQICM)->Map
{Returns the map from the given ideal class monoid to the set of ideals which returns the representative of each class.}
    return icm`Map;
end intrinsic;

/// Returns whether the two ideal class monoids are the same, that is, if the underlying orders are so.
intrinsic 'eq'(icm1::AlgEtQICM,icm2::AlgEtQICM)->BoolElt
{Returns whether the two ideal class monoids are the same, that is, if the underlying orders are so.}
    if IsIdentical(icm1,icm2) then
        return true;
    end if;
    return Order(icm1) eq Order(icm2);
end intrinsic;

/// Returns the size of the given ideal class monoid.
intrinsic '#'(icm::AlgEtQICM)->RngIntElt
{Returns the size of the given ideal class monoid.}
    size:=0;
    W:=WeakEquivalenceClassMonoidAbstract(Order(icm));
    for T->v in Array(W) do
        size +:= #v*#pinned_picard_group(icm,T);
    end for;
    return size;
end intrinsic;

/// Returns the sequence of the classes in the given ideal class monoid.
intrinsic Classes(icm::AlgEtQICM)->SeqEnum[AlgEtQICMElt]
{Returns the sequence of the classes in the given ideal class monoid.}
    W:=WeakEquivalenceClassMonoidAbstract(Order(icm));
    output:=[];
    arr:=Array(W);
    // in the order of OverOrders(R), which is reproducible (the keys of the array are not)
    for T in OverOrders(Order(icm)) do
        WT:=arr[T];
        PT,pT:=pinned_picard_group(icm,T);
        output cat:=[CreateAlgEtQICMElt(icm,w,z,pT):w in WT, z in PT];
    end for;
    return output;
end intrinsic;

/// Returns the sequence of representatives of the classes in the given ideal class monoid.
intrinsic Representatives(icm::AlgEtQICM)->SeqEnum[AlgEtQIdl]
{Returns the sequence of representatives of the classes in the given ideal class monoid.}
    m:=RepresentativeMap(icm);
    return [m(c):c in Classes(icm)];
end intrinsic;

/// Returns the neutral element of the given ideal class monoid.
intrinsic One(icm::AlgEtQICM)->AlgEtQICMElt
{Returns the neutral element of the given ideal class monoid.}
    if not assigned icm`One then
        m:=RepresentativeMap(icm);
        icm`One:=OneIdeal(Order(icm))@@m;
    end if;
    return icm`One;
end intrinsic;

/// Returns a random element of the given ideal class monoid.
intrinsic Random(icm::AlgEtQICM)->AlgEtQICMElt
{Returns a random element of the given ideal class monoid.}
    return Random(Classes(icm));
end intrinsic;

/* TESTS

    printf "### Testing ICMAbstract:";
    //AttachSpec("../spec");
    SetAssertions(2);
    SetClassGroupBounds("GRH");

    _<x>:=PolynomialRing(Integers());
    f:=x^4+291*x^3-988*x^2-1000*x-1000;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    icm,w:=IdealClassMonoidAbstract(E);
    one:=One(icm);
    cs:=Classes(icm);
    assert one*one eq one;
    assert forall{x:x in cs| (w(x)*RandomUnit(K))@@w eq x};
    assert one eq icm!OneIdeal(E);
    assert IsOne(icm!(RandomUnit(K)*OneIdeal(E)));
    assert forall{T:T in OverOrders(E) | IsInvertibleInMultiplicatorRing(icm!T)};
    assert #IdealClassMonoidAbstract(MaximalOrder(K)) eq #PicardGroup(MaximalOrder(K));
    assert Random(icm) in icm;
    assert #[c:c in cs|c*one ne c] eq 0;
    assert #[<a,b>:a,b in cs[1..5]|a*b ne (w(a)*w(b))@@w] eq 0;
    assert forall{c:c in cs|c^2 eq (w(c)^2)@@w};
    // x^n must not form the ideal power of the representative, whose size grows with n.
    assert one^(2^64+1) eq one;
    _:=Random(icm)*Random(icm);
    _:=[Random(icm)^i:i in [1..100]];

    _<x>:=PolynomialRing(Integers());
    f:=x^3+31*x^2+43*x+77;
    K:=EtaleAlgebra(f);
    E:=EquationOrder(K);
    icm,w:=IdealClassMonoidAbstract(E);
    one:=One(icm);
    cs:=Classes(icm);
    assert one*one eq one;
    assert forall{x:x in cs| (w(x)*RandomUnit(K))@@w eq x};
    assert one eq icm!OneIdeal(E);
    assert IsOne(icm!(RandomUnit(K)*OneIdeal(E)));
    assert forall{T:T in OverOrders(E) | IsInvertibleInMultiplicatorRing(icm!T)};
    assert #IdealClassMonoidAbstract(MaximalOrder(K)) eq #PicardGroup(MaximalOrder(K));
    assert Random(icm) in icm;
    assert #[c:c in cs|c*one ne c] eq 0;
    assert #[<a,b>:a,b in cs[1..5]|a*b ne (w(a)*w(b))@@w] eq 0;
    _:=Random(icm)*Random(icm);
    _:=[Random(icm)^i:i in [1..100]];

    L:=RationalsAsNumberField();
    K:=EtaleAlgebra([L,L,L]);
    a:=PrimitiveElement(K);
    E:=Order([a]);
    icm,w:=IdealClassMonoidAbstract(E);
    one:=One(icm);
    assert one*one eq one;
    cs:=Classes(icm);
    O:=MaximalOrder(K);
    assert #IdealClassMonoidAbstract(O) eq 1;
    assert not IsMaximal(E);
    assert One(icm) eq icm!OneIdeal(E);
    assert IsOne(icm!(RandomUnit(K)*OneIdeal(E)));
    assert #[c:c in cs|c*one ne c] eq 0;
    assert #[<a,b>:a,b in cs|a*b ne (w(a)*w(b))@@w] eq 0;
    _:=Random(icm)*Random(icm);
    _:=[Random(icm)^i:i in [1..100]];
    _:=[x*y:x,y in Classes(icm)];

    // testing Hash: sets, indexed sets and associative arrays of ideal classes, also when the hash
    // values collide
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^4+16);
    E:=EquationOrder(A);
    icm,m:=IdealClassMonoidAbstract(E);
    cl:=Classes(icm);
    assert #icm eq 21;
    assert #Seqset(cl cat cl) eq #icm and #{@ c : c in cl @} eq #icm;
    // new objects for the same classes, from other representatives
    c1:=[ icm!m(c) : c in cl ];
    c2:=[ icm!(RandomUnit(A)*m(c)) : c in cl ];
    assert forall{ i : i in [1..#cl] | c1[i] eq cl[i] and c2[i] eq cl[i] };
    assert forall{ i : i in [1..#cl] | Hash(c1[i]) eq Hash(cl[i]) and Hash(c2[i]) eq Hash(cl[i]) };
    X:={@ c : c in cl @};
    assert forall{ i : i in [1..#cl] | Index(X,c1[i]) eq i and Index(X,c2[i]) eq i };
    assert #Seqset(cl cat c1 cat c2) eq #icm;
    AA:=AssociativeArray();
    for i in [1..#cl] do AA[cl[i]]:=i; end for;
    assert #Keys(AA) eq #icm and forall{ i : i in [1..#cl] | AA[c1[i]] eq i and AA[c2[i]] eq i };
    printf ".";
    // forced collisions: the new objects get the same hash value
    for c in c1 cat c2 do y:=c; y`HashValue:=0; end for; // y and c are the same object
    assert #{ Hash(c) : c in c1 cat c2 } eq 1;
    assert #Seqset(c1 cat c2) eq #icm;
    X:={@ c : c in c1 @};
    assert forall{ i : i in [1..#cl] | Index(X,c2[i]) eq i };
    AA:=AssociativeArray();
    for i in [1..#cl] do AA[c1[i]]:=i; end for;
    assert #Keys(AA) eq #icm and forall{ i : i in [1..#cl] | AA[c2[i]] eq i };
    printf ".";

    // GRH: the classes, their products and the size use the Picard groups computed with the GRH of
    // the monoid. A monoid computed under GRH is computed again without GRH, and one computed
    // without GRH is used also under GRH (as for PicardGroup).
    _<x>:=PolynomialRing(Integers());
    E:=EquationOrder(EtaleAlgebra(x^4+291*x^3-988*x^2-1000*x-1000));
    icm1,w1:=IdealClassMonoidAbstract(E : GRH:=true);
    cl:=Classes(icm1);
    assert forall{ c : c in cl | IsIdentical(Parent(PicClass(c)),PicardGroup(MultiplicatorRing(c) : GRH:=true)) };
    assert forall{ c : c in [ a*b : a,b in cl[1..4] ] |
                                IsIdentical(Parent(PicClass(c)),PicardGroup(MultiplicatorRing(c) : GRH:=true)) };
    assert #icm1 eq #cl;
    ab:=[ <i,j,cl[i]*cl[j]> : i,j in [1..6] ];
    icm2:=IdealClassMonoidAbstract(E);
    icm3:=IdealClassMonoidAbstract(E : GRH:=true);
    assert not IsIdentical(icm1,icm2) and IsIdentical(icm2,icm3) and #icm2 eq #icm1;
    // #icm2 has computed and stored new Picard groups of the overorders, without GRH. icm1 keeps
    // the groups it used: its classes, their products, the coercions and the equality still work,
    // also with the classes of icm2, which are coerced into icm1.
    assert exists{ c : c in cl | not IsIdentical(Parent(PicClass(c)),PicardGroup(MultiplicatorRing(c))) };
    assert forall{ c : c in cl | icm1!w1(c) eq c };
    cs:=Classes(icm1);
    assert #cs eq #cl and forall{ i : i in [1..#cl] | cs[i] eq cl[i] };
    assert forall{ t : t in ab | t[3] eq cl[t[1]]*cl[t[2]] and t[3] eq (w1(cl[t[1]])*w1(cl[t[2]]))@@w1 };
    assert #icm1 eq #cl and One(icm1) eq icm1!E and IsOne(icm1!OneIdeal(E));
    cl2:=Classes(icm2);
    cl21:=[ icm1!c : c in cl2 ];
    assert forall{ c : c in cl21 | IsIdentical(Parent(c),icm1) } and Seqset(cl21) eq Seqset(cl);
    assert forall{ i : i in [1..#cl2] | cl2[i] eq cl21[i] and cl21[i] eq cl2[i] };
    assert forall{ i : i in [1..6] | cl[i]*cl2[i] eq cl[i]*cl21[i] and cl2[i]*cl[i] eq cl[i]*cl2[i] };
    printf ".";

    // a monoid asked with GRH whose Picard groups were all computed before without GRH does not
    // depend on GRH: it is returned also without GRH, and it does not assume GRH any more
    _<x>:=PolynomialRing(Integers());
    E:=EquationOrder(EtaleAlgebra((x^2+5)*(x^2+20)));
    _:=ICM(E); // the Picard groups of the overorders, without GRH
    icm1:=IdealClassMonoidAbstract(E : GRH:=true);
    n:=#icm1; // uses the Picard groups of all the overorders
    icm2:=IdealClassMonoidAbstract(E);
    assert IsIdentical(icm1,icm2) and not icm2`GRH and #icm2 eq n;
    printf ".";

    // classes of the monoid of an overorder are coerced
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); E:=Order([3*i]);
    icmE:=IdealClassMonoidAbstract(E); icmO:=IdealClassMonoidAbstract(O);
    assert IsCoercible(icmE,One(icmO)) and icmE!One(icmO) eq icmE!OneIdeal(O);
    printf ".";
    // the classes come in the order of OverOrders
    _<x>:=PolynomialRing(Integers());
    E:=EquationOrder(EtaleAlgebra(x^4+16)); oo:=OverOrders(E);
    icm,m:=IdealClassMonoidAbstract(E);
    pos:=[ Index(oo,MultiplicatorRing(m(c))) : c in Classes(icm) ];
    assert pos eq Sort(pos);
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

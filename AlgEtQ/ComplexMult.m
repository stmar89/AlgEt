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

declare verbose ComplexMult, 1;

/////////////////////////////////////////////////////
// CMType for AlgEtQ
/////////////////////////////////////////////////////

declare attributes AlgEtQ : AllCMTypes;
declare type AlgEtQCMType;
declare attributes AlgEtQCMType : Homs, // homs from the algebra to CC
                                 CMPositiveElement; // a totally imaginary element b in the algebra,
                                                    // which is positive for the cm-type. such b is
                                                    // not unique: b and b' define the same cm-type
                                                    // iff b/b' is totally positive

///# CM-types of a CM-étale algebra
/// Let $A$ be a CM-étale algebra of dimension $2g$ over $\mathbb{Q}$. Then complex conjugation acts on $\mathrm{Homs}(A,\mathbb{C})$. We denote this action with $\overline{\cdot}$. A `CM-type` $\Phi$ of $A$ is a set of $g$ elements of $\mathrm{Homs}(A,\mathbb{C})$ such that $\mathrm{Homs}(A,\mathbb{C}) = \Phi \sqcup \overline{\Phi}$.
/// Given a CM-type $\Phi$ and a totally imaginary element $b\in A^\times$, we say that $b$ is $\Phi$-`positive` if $\Im(\varphi(b))>0$ for every $\varphi\in \Phi$. Two totally imaginary elements $b$ and $b'$ in $A^\times$ represent the same CM-type $\Phi$ if and only if $b/b'$ is totally real and totally positive.
///
/// In MAGMA a CM-type of a CM-algebra $A$ has type `AlgEtQCMType` and it is determined by $g$ homomorphisms to $\mathbb{C}$ or by a $\Phi$-positive element.


_Precision := Precision; // so we can use it when there is an optional parameter with the same name

/////////////////////////////////////////////////////
// Creation, print, access and equality testing for AlgEtQCMType
/////////////////////////////////////////////////////

/// Given a sequence of homomorphisms from a CM-algebra to CC, one per conjugate pair, it returns the corresponding CMType.
intrinsic CMType(seq::SeqEnum[Map]) -> AlgEtQCMType
{Given a sequence of homomorphisms from a CM-algebra to CC, one per conjugate pair, it returns the corresponding CMType.}
    // seq[1] gives the algebra
    require #seq gt 0 : "The sequence seq must contain at least one homomorphism.";
    A:=Domain(seq[1]);
    require &and[Domain(s) eq A : s in seq[2..#seq]] : "The maps must have the same domain.";
    require IsCMEtaleAlgebra(A) : "The algebra must be a CM-étale algebra.";
    g:=Dimension(A) div 2;
    require #seq eq g : "There must be one homomorphism per pair of complex conjugate ones.";
    F:=PrimitiveElement(A);
    CC_vals:=[ h(F) : h in seq ];
    // A CM type contains exactly one homomorphism of each conjugate pair: the values at the
    // primitive element F are pairwise distinct and no two of them are complex conjugate. They are
    // compared as in change_precision_homs: up to the smallest precision of the codomains, relative
    // to the size of the value (the homomorphisms may have different precisions).
    eps:=10^(2-Min([ Precision(Codomain(h)) : h in seq ]));
    require forall{ i : i in [1..g], j in [1..g] | i eq j or Abs(CC_vals[i]-CC_vals[j]) ge eps*(1+Abs(CC_vals[j])) } : "The homomorphisms must be pairwise distinct.";
    require forall{ c : c in CC_vals | not exists{ d : d in CC_vals | Abs( ComplexConjugate(c)-d) lt eps*(1+Abs(d)) }  } : "No two of the homomorphisms can be complex conjugate.";
    PHI:=New(AlgEtQCMType);
    PHI`Homs:=seq;
    return PHI;
end intrinsic;

///ditto
intrinsic CreateCMType(seq::SeqEnum[Map]) -> AlgEtQCMType
{ " } // "
    return CMType(seq);
end intrinsic;

/// Given a totally imaginary element $b$ in a CM-étale algebra $A$ such that $b\in A^\times$, returns the CM-type $\Phi$ for which $b$ is $\Phi$-positive.
intrinsic CMType( b::AlgEtQElt  ) -> AlgEtQCMType
{Given a totally imaginary element b in a CM-étale algebra A such that b is in A^x, returns the CM-type PHI for which b is PHI-positive, that is, Im(phi(b))>0 for every phi in PHI.}
    require IsCMEtaleAlgebra(Parent(b)) : "The algebra must be a CM-étale algebra.";
    require not IsZeroDivisor(b) and (b eq -ComplexConjugate(b)) : "The element b must be a non-zero-divisor with conj(b) = -b.";
    PHI:=New(AlgEtQCMType);
    PHI`CMPositiveElement:=b;
    return PHI;
end intrinsic;

///ditto
intrinsic CreateCMType( b::AlgEtQElt  ) -> AlgEtQCMType
{ " } // "
    return CMType(b);
end intrinsic;

///hide-all
intrinsic Print( PHI :: AlgEtQCMType)
{Print the AlgEtQCMType.}
    printf "CMType of the Etale Algebra %o determined by the element %o",Domain(Homs(PHI)[1]),CMPositiveElement(PHI);
end intrinsic;
///hide-none

/// Given a CMType $\Phi$ returns a totally imaginary $\Phi$-positive element (which uniquely determines $\Phi$). The output does not depend on the random state.
intrinsic CMPositiveElement( PHI::AlgEtQCMType )->AlgEtQElt
{Given a CMType PHI returns a totally imaginary PHI-positive element (which uniquely determines PHI). The output does not depend on the random state.}
    if not assigned PHI`CMPositiveElement then
        A:=Domain(Homs(PHI)[1]);
        F:=PrimitiveElement(A);
        V:=ComplexConjugate(F);
        e:=F-V;
        if forall{ff: ff in Homs(PHI) | Im(ff(e)) gt 0 } then cm_pos_elt:=e;
        elif forall{ff: ff in Homs(PHI) | Im(ff(-e)) gt 0} then cm_pos_elt:=-e;
        else
            // e is totally imaginary and not a zero-divisor (F is primitive, so it is not totally
            // real in any component), and so is u*e for every totally real u which is not a
            // zero-divisor, with Im(phi(u*e)) = phi(u)*Im(phi(e)). We take u = p(t), with t the
            // generator of the totally real subalgebra, whose values phi(t) for phi in PHI are
            // distinct real numbers (see TotallyRealSubAlgebra), and p in Z[x] with the sign of
            // Im(phi(e)) at phi(t) for every phi in PHI: in the order of the values phi(t), p
            // changes sign exactly where Im(phi(e)) does, with a factor num-den*t for a rational
            // num/den in between. No search, and no order is needed (the equation order is not
            // defined when F is not integral).
            Fp,FtoA:=TotallyRealSubAlgebra(A);
            t:=FtoA(PrimitiveElement(Fp));
            homs:=Homs(PHI);
            vals:=[ Re(h(t)) : h in homs ];
            sgns:=[ Im(h(e)) gt 0 select 1 else -1 : h in homs ];
            ParallelSort(~vals,~sgns);
            u:=sgns[1]*One(A); // the sign at the smallest value
            for j in [1..#vals-1] do
                if sgns[j] ne sgns[j+1] then
                    // q = m/2^k strictly between vals[j] and vals[j+1]; num-den*t = den*(q-t) is
                    // positive at the places with a value smaller than q and negative at the others
                    mid:=(vals[j]+vals[j+1])/2;
                    k:=0;
                    q:=Round(mid);
                    while not (vals[j] lt q and q lt vals[j+1]) do
                        k+:=1;
                        q:=Round(2^k*mid)/2^k;
                    end while;
                    u*:=Numerator(q)-Denominator(q)*t;
                end if;
            end for;
            cm_pos_elt:=u*e;
            assert forall{ ff : ff in homs | Im(ff(cm_pos_elt)) gt 0 };
        end if;
        PHI`CMPositiveElement:=cm_pos_elt;
    end if;
    return PHI`CMPositiveElement;
end intrinsic;

///ditto
intrinsic CMPosElt( PHI::AlgEtQCMType )->AlgEtQElt
{ " } // "
    return CMPositiveElement(PHI);
end intrinsic;

change_precision_homs:=function(PHI, prec)
// Returns the homomorphisms of the CM-type PHI with codomain ComplexField(prec). PHI is not
// modified.
    if assigned PHI`CMPositiveElement then
        b:=CMPositiveElement(PHI);
        A:=Parent(b);
        homs:=HomsToC(A : Precision := prec);
        phi:=[ ff : ff in homs | Im(ff( b )) gt 0 ];
    elif assigned PHI`Homs then
        // We match the old homomorphisms with the new ones by their values at the primitive
        // element, up to the smaller of the two precisions (relative to the size of the value).
        phi0:=Homs(PHI);
        prec0:=Precision(Codomain(phi0[1]));
        A:=Domain(phi0[1]);
        FA:=PrimitiveElement(A);
        homs:=HomsToC(A : Precision := prec);
        eps:=10^(2-Min(prec,prec0));
        phi:=[];
        for ff in phi0 do
            v:=ff(FA);
            guess:=[ gg : gg in homs | Abs(gg(FA)-v) lt eps*(1+Abs(v)) ];
            assert #guess eq 1;
            Append(~phi,guess[1]);
        end for;
    else
        error "There is a problem with the definition of the CM-type.";
    end if;
    assert #phi eq #homs div 2;
    return phi;
end function;

/// Given a CM-type $\Phi$, returns the sequence of homomorphisms to complex field. The vararg `Precision` determines the precision of the complex field: by default (`0`) it is the precision of the stored homomorphisms, or the default real field precision if none is stored. If no homomorphisms are stored, they are stored with this precision. Otherwise, with a different precision, the homomorphisms with that precision are returned and the stored ones are not changed (use `ChangePrecision` for that).
intrinsic Homs( PHI::AlgEtQCMType : Precision := 0 )->SeqEnum[Map]
{Given a CM-type PHI, returns the sequence of maps to the complex field. The vararg Precision determines the precision of the codomains of the maps: by default (0) it is the precision of the stored maps, or the default real field precision if none is stored. If no maps are stored, they are stored with this precision. Otherwise, with a different precision, the maps with that precision are returned and the stored ones are not changed (use ChangePrecision for that).}
    require Precision ge 0 : "Precision must be a non-negative integer.";
    if not assigned PHI`Homs then
        prec:=Precision gt 0 select Precision else _Precision(GetDefaultRealField());
        b:=CMPositiveElement(PHI);
        A:=Parent(b);
        homs:=HomsToC(A : Precision := prec);
        phi:=[ ff : ff in homs | Im(ff( b )) gt 0 ];
        assert #phi eq #homs div 2;
        PHI`Homs:=phi;
    elif Precision gt 0 and Precision ne _Precision(Codomain(PHI`Homs[1])) then
        return change_precision_homs(PHI,Precision);
    end if;
    return PHI`Homs;
end intrinsic;

/// Returns whether two CM-types are equal. This happens if and only if the quotient of (any) two $\Phi$-positive elements (see `CMPositiveElement`) is totally real and totally positive. The test is exact (see `IsTotallyRealPositive`). The vararg `Precision` is not used: it is kept for compatibility with the previous versions, in which the test was numerical.
intrinsic 'eq'(PHI1 :: AlgEtQCMType, PHI2::AlgEtQCMType : Precision := _Precision(GetDefaultRealField()))->BoolElt
{Returns whether two CM-types are equal. This happens if and only if the quotient of (any) two Phi-positive elements (see CMPositiveElement) is totally real and totally positive. The test is exact (see IsTotallyRealPositive). The vararg Precision is not used: it is kept for compatibility with the previous versions, in which the test was numerical.}
    b1:=CMPositiveElement(PHI1);
    b2:=CMPositiveElement(PHI2);
    require Parent(b1) eq Parent(b2) : "The CM-types must be defined over the same algebra.";
    // b1/b2 is fixed by complex conjugation, and its image under a homomorphism phi to CC is
    // positive if and only if Im(phi(b1)) and Im(phi(b2)) have the same sign
    return b1 eq b2 or IsTotallyRealPositive(b1/b2);
end intrinsic;

/// Returns the precision of the given CM-type, that is, the codomain of each homomorphism is ComplexField(Precision).
intrinsic Precision(PHI :: AlgEtQCMType)->RngIntElt
{Returns the precision of the given CM-type, that is, the codomain of each homomorphism is ComplexField(Precision).}
    if assigned PHI`Homs then
        phi0:=Homs(PHI);
        return Precision(Codomain(phi0[1]));
    else
        return Precision(GetDefaultRealField()); //the default precision
    end if;
end intrinsic;

/// Given a CM-type and a positive integer, returns a new CM-type, equal to the given one, whose homomorphisms have codomain the complex field with the given precision. The given CM-type is not modified: use `ChangePrecision(~PHI,prec)` for that.
intrinsic ChangePrecision(PHI0 :: AlgEtQCMType, prec::RngIntElt )->AlgEtQCMType
{Given a CM-type and a positive integer, returns a new CM-type, equal to the given one, whose homomorphisms have codomain the complex field with the given precision. The given CM-type is not modified: use ChangePrecision(~PHI,prec) for that.}
    require prec gt 0 : "The precision prec must be a positive integer.";
    PHI:=New(AlgEtQCMType);
    if assigned PHI0`CMPositiveElement then
        PHI`CMPositiveElement:=PHI0`CMPositiveElement;
    end if;
    PHI`Homs:=change_precision_homs(PHI0,prec);
    return PHI;
end intrinsic;

/// Changes the precision of the given CM-type, that is, the codomain of each homomorphism will be ComplexField(Precision).
intrinsic ChangePrecision(~PHI :: AlgEtQCMType, prec::RngIntElt )
{Changes the precision of the given CM-type, that is, the codomain of each homomorphism will be ComplexField(Precision).}
    require prec gt 0 : "The precision prec must be a positive integer.";
    PHI`Homs:=change_precision_homs(PHI,prec); //this might over-write the attribute
end intrinsic;

/////////////////////////////////////////////////////
// AllCMTypes
/////////////////////////////////////////////////////

/// Returns all the CM-types of the given CM-étale algebra. The parameter `Precision` determines the precision of the output: by default (`0`) it is the precision of the stored CM-types, or the default real field precision if none are stored. With a different precision, copies of the stored CM-types with that precision are returned (see `ChangePrecision`).
intrinsic AllCMTypes(A::AlgEtQ : Precision := 0 ) -> SeqEnum[AlgEtQCMType]
{Returns all the CM-types of the given CM-étale algebra. The parameter Precision determines the precision of the output: by default (0) it is the precision of the stored CM-types, or the default real field precision if none are stored. With a different precision, copies of the stored CM-types with that precision are returned (see ChangePrecision).}
    require Precision ge 0 : "Precision must be a non-negative integer.";
    if not assigned A`AllCMTypes then
        require IsCMEtaleAlgebra(A) : "The algebra must be a CM-étale algebra.";
        prec:=Precision gt 0 select Precision else _Precision(GetDefaultRealField());
        // this uses the fact that if A HasComplexConjugation then HomsToC come in conjugate pairs
        cc:=CartesianProduct(Partition([ h: h in HomsToC(A : Precision := prec )],2));
        cc:=[ [ci : ci in c] : c in cc ]; //from tuple to seq
        A`AllCMTypes:=[ CMType(c) : c in cc ];
    elif Precision gt 0 and Precision ne _Precision(Codomain(Homs(A`AllCMTypes[1])[1])) then
        return [ ChangePrecision(PHI,Precision) : PHI in A`AllCMTypes ];
    end if;
    return A`AllCMTypes;
end intrinsic;

/* TESTS

    printf "### Testing CM-types:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    polys:=[
    x^4+x^2+529,
    x^4+11*x^3+73*x^2+319*x+841,
    x^4-4*x^3+8*x^2-116*x+841,
    x^4+4*x^3+8*x^2+116*x+841,
    x^4-17*x^2+841,
    x^4-x^3+26*x^2-31*x+961,
    x^4-6*x^3+43*x^2-186*x+961,
    x^4-4*x^3+8*x^2-124*x+961,
    x^4+2*x^3+52*x^2+62*x+961,
    x^4+x^3+26*x^2+31*x+961
    ];

    for f in polys do
        A:=EtaleAlgebra(f);
        all:=AllCMTypes(A);
        pos:=[ CMPositiveElement(PHI) : PHI in all ];
        // totally imaginary and PHI-positive, and not random: the same elements with another seed
        assert forall{ i : i in [1..#all] | ComplexConjugate(pos[i]) eq -pos[i] and
                        forall{ h : h in Homs(all[i]) | Im(h(pos[i])) gt 0 } };
        SetSeed(2);
        A2:=EtaleAlgebra(f);
        assert [ AbsoluteCoordinates(CMPositiveElement(PHI)) : PHI in AllCMTypes(A2) ] eq
               [ AbsoluteCoordinates(e) : e in pos ];
        SetSeed(1);
        for i,j in [1..#all] do
            assert (i eq j) eq (all[i] eq all[j]);
        end for;
        for i,j in [1..#all] do
            assert (i eq j) eq (all[i] eq ChangePrecision(all[j],2*Precision(all[j])));
        end for;
        ChangePrecision(~all[1],60);
        assert Precision(all[1]) eq 60;
        printf ".";
    end for;
    // ChangePrecision of a CM-type given by homomorphisms only, to a lower precision; the
    // functional version does not modify its input
    A:=EtaleAlgebra(polys[2]);
    for PHI0 in AllCMTypes(A : Precision:=100) do
        PHI:=CMType(Homs(PHI0));
        PHI2:=ChangePrecision(PHI,20);
        assert Precision(PHI2) eq 20 and Precision(PHI) eq 100 and PHI2 eq PHI0;
        ChangePrecision(~PHI,20);
        assert Precision(PHI) eq 20 and PHI eq PHI0;
    end for;
    printf ".";
    // CM-types only for CM-algebras
    _<x>:=PolynomialRing(Integers());
    failed:=false; try _:=AllCMTypes(EtaleAlgebra(x^4+2)); catch e failed:=true; end try; assert failed;
    printf ".";
    // the vararg Precision is used also when the homomorphisms are already stored, without changing
    // them
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^4+x^2+529);
    PHI:=AllCMTypes(A)[1];
    p0:=Precision(PHI);
    assert Precision(Codomain(Homs(PHI : Precision:=60)[1])) eq 60 and Precision(PHI) eq p0;
    assert Precision(AllCMTypes(A : Precision:=60)[1]) eq 60 and Precision(AllCMTypes(A)[1]) eq p0;
    ChangePrecision(~PHI,80);
    assert Precision(Codomain(Homs(PHI)[1])) eq 80; // the default keeps the stored precision
    printf ".";
    SetAssertions(1);
    // A36: no CM types for algebras with real embeddings (totally real or mixed components)
    for f in [ x^2-2, (x^2+1)*(x^2-2), x^3-2 ] do
        A:=EtaleAlgebra(f);
        assert not IsCMEtaleAlgebra(A);
        try _:=AllCMTypes(A); ok:=false; catch e ok:=true; end try;
        assert ok;
    end for;
    // A38: CMPositiveElement without an order and without a search, also when the primitive
    // element is not integral (the equation order is not defined); b is PHI-positive, determines
    // PHI, and the CM types can be printed
    _<y>:=PolynomialRing(Rationals());
    for comps in [ [NumberField(2*y^2+1),NumberField(3*y^2+1)], [NumberField(y^2+1),NumberField(y^2+2),NumberField(y^2+5)],
                   [NumberField(y^4+6*y^2+1),NumberField(y^2+3)] ] do
        A:=EtaleAlgebra(comps);
        assert IsCMEtaleAlgebra(A);
        all:=AllCMTypes(A);
        assert #all eq 2^(Dimension(A) div 2);
        for PHI in all do
            b:=CMPositiveElement(PHI);
            assert b eq -ComplexConjugate(b) and not IsZeroDivisor(b);
            assert forall{ h : h in Homs(PHI) | Im(h(b)) gt 0 };
            assert CMType(b) eq PHI;
            _:=Sprint(PHI);
        end for;
        // b determines PHI: the CM types are pairwise distinct
        assert forall{ i : i in [1..#all], j in [1..#all] | i eq j or all[i] ne all[j] };
    end for;
    printf ".";
    // A47: CMType(seq) refuses a repeated homomorphism and a conjugate pair, also when the
    // homomorphisms have different precisions and large values (q = 3^40: the absolute tolerance
    // used before missed such a conjugate pair); one homomorphism of each pair is accepted
    _<x>:=PolynomialRing(Integers());
    for f in [ x^4+x^2+529, (x^2-x+3^40)*(x^2+x+3^40) ] do
        A:=EtaleAlgebra(f);
        F:=PrimitiveElement(A);
        h30:=HomsToC(A : Precision:=30);
        h100:=HomsToC(A : Precision:=100);
        // the same homomorphisms in both precisions, in the conjugate pairs [1,2] and [3,4]
        assert forall{ i : i in [1..4] | Abs(h30[i](F)-h100[i](F)) lt 10^-10*Abs(h30[i](F)) };
        assert forall{ i : i in [1,3] | Abs(ComplexConjugate(h30[i](F))-h30[i+1](F)) lt 10^-10*Abs(h30[i](F)) };
        for s in [ [h30[1],h30[1]], [h30[1],h100[1]], [h100[3],h30[3]], [h30[1],h30[2]], [h30[1],h100[2]], [h100[3],h30[4]] ] do
            try _:=CMType(s); ok:=false; catch e ok:=true; end try;
            assert ok;
        end for;
        for s in [ [h30[1],h30[3]], [h30[2],h100[4]], [h100[1],h100[4]] ] do
            b:=CMPositiveElement(CMType(s));
            assert forall{ h : h in s | Im(h(b)) gt 0 };
        end for;
    end for;
    printf ".";
    // 'eq' is exact, also for CM-types given by elements only (no homomorphism is computed) and
    // when a conjugate of the quotient is tiny: in Q(zeta_8), with s the square root of 2, s-1 is
    // positive at one real place of Q(s) and negative at the other, and (s-1)^400 is about
    // 10^-153 at the first one. The vararg Precision plays no role.
    A:=EtaleAlgebra(x^4+1);
    z:=PrimitiveElement(A);
    s:=z+1/z;
    assert s^2 eq 2;
    b:=z-1/z;
    PHI:=CMType(b);
    assert PHI eq CMType((s-1)^400*b) and PHI ne CMType((s-1)^401*b) and PHI ne CMType(-b);
    assert CMType(s*b) eq CMType((s-1)^401*b) and CMType(s*b) ne CMType(-s*b);
    assert 'eq'(PHI,CMType((s-1)^400*b) : Precision:=5) and not 'eq'(PHI,CMType((s-1)^401*b) : Precision:=5);
    assert not assigned PHI`Homs;
    assert forall{ PSI : PSI in AllCMTypes(A) | #[ b0 : b0 in [b,-b,s*b,-s*b] | CMType(b0) eq PSI ] eq 1 };
    // an empty sequence is refused with a message (it gave an index error)
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    for s in [* [], [Universe(h30)|] *] do
        failed:=false;
        try
            _:=CMType(s);
        catch e
            failed:="at least one" in Join(Split(e`Object," \n")," ");
        end try;
        assert failed;
    end for;
    printf ".";
    printf " all good!";

*/

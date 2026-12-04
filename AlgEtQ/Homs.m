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

declare verbose AlgEtQHoms, 1;

declare attributes AlgEtQ : HomsToC;

import "Lattices.m" : MatrixAtoQ, MatrixQtoA;
///# Homomorphisms of étale algebras over $\mathbb{Q}$
/// Let $A$ be an étale algebra over $\mathbb{Q}$. By a `homomorphism` from $A$ to some $\mathbb{Q}$-algebra, we mean a $\mathbb{Q}$-algebra homomorphism, that is, a $\mathbb{Q}$-linear multiplicative map. It need not be unital: for example, the inclusions returned by `DirectProduct` send the unit of a factor to an idempotent of the product. The intrinsic `Hom` checks multiplicativity and unitality only when asked to.

///## Homomorphisms to the complex numbers
/// The set of homomorphisms from an étale algebra $A$ to the field of complex numbers consists of the homomorphisms acting as an embedding on a single component and zero on every other component. Such a homomorphism is injective if and only if $A$ has a unique component, that is, is a number field.

_Precision := Precision; // so we can use it when there is an optional parameter with the same name

/// Returns the sequence of homomorphisms from the étale algebra to the complex field. The precision of the target can be set by the parameter "Precision".
intrinsic HomsToC(A::AlgEtQ : Precision:=_Precision(GetDefaultRealField()))->SeqEnum[Map]
{Returns the sequence of homomorphisms from the étale algebra to the complex field. The precision of the target can be set by the parameter "Precision".}
    // The maps are stored for each precision: a call with another precision does not replace the
    // ones returned before, which callers (e.g. the CM-types) may keep.
    if not assigned A`HomsToC then
        A`HomsToC:=AssociativeArray();
    end if;
    if not IsDefined(A`HomsToC,Precision) then
        CC:=ComplexField(Precision);
        // The k-th map is the j-th embedding of the i-th component, in the order of the components:
        // it computes the conjugates of the i-th component of x only.
        degs:=[ AbsoluteDegree(K) : K in Components(A) ];
        ij:=&cat[ [ <i,j> : j in [1..degs[i]] ] : i in [1..#degs] ];
        maps:=[ map< A -> CC | x:-> CC ! Conjugates(Components(x)[t[1]] : Precision:=Precision)[t[2]] >
                : t in ij ];
        A`HomsToC[Precision]:=maps;
    end if;
    return A`HomsToC[Precision];
end intrinsic;

///## Homomorphisms between étale algebras over $\mathbb{Q}$

/// Given two étale algebras $A$ and $B$ and a sequence of elements $img$ of $B$, returns the homomorphism defined by sending the AbsoluteBasis of A to $img$. The parameter CheckMultiplicative (default false) determines if the multiplicativity of the defined map is checked, while the parameter CheckUnital (default false) determines whether it is unital. If the parameter ComputeInverse (default true) is true, it checks whether the map is invertible and, if so, it defines also the inverse (by assigning preimages).
intrinsic Hom(A::AlgEtQ , B::AlgEtQ , img::SeqEnum[AlgEtQElt] : CheckMultiplicative:=false, CheckUnital:=false, ComputeInverse:=true)->Map
{Given two étale algebras A and B and a sequence img of elements of B, returns the Q-algebra homomorphism defined by sending the AbsoluteBasis of A to img. The VarArg CheckMultiplicative determines if the multiplicativity of the defined map is checked, while the VarArg CheckUnital determines whether One(A) is sent to One(B). If the VarArg ComputeInverse is true, it checks whether the map is invertible and, if so, it defines also the inverse (by assigning preimages).}
    basis:=AbsoluteBasis(A);
    // The number of images first, since Universe fails on an empty sequence without universe. Then
    // the universe of img, which costs nothing: 'x in B' fails with Magma's own error ("no covering
    // structure") when x is an element of another algebra.
    require #img eq #basis : "The number of images must be the absolute dimension of A.";
    require Universe(img) cmpeq B : "The images must be elements of B.";
    image:=function(x)
        return DotProduct(AbsoluteCoordinates(x),img);
    end function;

    has_inverse:=false;
    if ComputeInverse then
        mm:=MatrixAtoQ(img);
        has_inverse:=AbsoluteDimension(A) eq AbsoluteDimension(B) and Rank(mm) eq AbsoluteDimension(A);
    end if;

    if has_inverse then
        img_inv:=MatrixQtoA(A,mm^-1);
        preimage:=function(y)
            return DotProduct(AbsoluteCoordinates(y),img_inv);
        end function;
        m:=map<A->B | x:->image(x), y:->preimage(y)>;
    else
        m:=map<A->B | x:->image(x)>;
    end if;

    if CheckMultiplicative then
        require forall{ x : x,y in basis | m(x)*m(y) eq m(x*y) } : "The images must define a multiplicative map.";
    end if;

    if CheckUnital then
        require m(One(A)) eq One(B) : "One(A) must be sent to One(B).";
    end if;
    return m;
end intrinsic;

/// Given an étale algebra $K$ of the form $K_1\times \cdots \times K_n$ and an étale algebra $V$ of the form $K_1^{s_1} \times \cdots \times K_n^{s_n}$, returns the natural component-wise diagonal embedding $K\to V$.
intrinsic DiagonalEmbedding(K::AlgEtQ, V::AlgEtQ)->Map
{Let K=K1x...xKn be a product of distinct number fields, and s1,...,sn be strictly positive integers. Put V=K1^s1x...xKn^sn. It returns the natural action of K on V, that is, the componentwise diagonal.}
    return NaturalAction(K,V);
end intrinsic;

///ditto
intrinsic NaturalAction(K::AlgEtQ, V::AlgEtQ)->Map
{ " } // "
    Knf:=[ DefiningPolynomial(L) : L in Components(K) ];
    Vnf:=[ DefiningPolynomial(L) : L in Components(V) ];
    require #Seqset(Knf) eq #Components(K) : "The number fields defining K must be distinct.";
    require Seqset(Knf) eq Seqset(Vnf) : "The number fields of V must be those of K.";
    ind:=[ Index(Knf,fV) : fV in Vnf]; // there is only one index in Knf for each fV since Knf is a
                                       // product of distinct number fields
    // The components of V might be copies of the ones of K (the same defining polynomial, but
    // different objects), to which Magma does not coerce: we move the elements through their
    // coefficients in the power basis.
    nfK:=Components(K);
    nfV:=Components(V);
    same:=[ nfV[i] cmpeq nfK[ind[i]] : i in [1..#Vnf] ];
    mKV:=function(x)
        cx:=Components(x);
        return V!< same[i] select cx[ind[i]] else nfV[i]!Eltseq(cx[ind[i]]) : i in [1..#Vnf] >;
    end function;
    m:=map< K->V | x:->mKV(x)>;
    return m;
end intrinsic;


/* TESTS

    printf "### Testing Homs:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    homs:=HomsToC(A);
    a:=PrimitiveElement(A);
    assert &and[ Abs(Evaluate(f,h(a))) lt 10^-20 : h in homs ];
    printf ".";
    old_prec:=Precision(Codomain(homs[1]));
    new_prec:=10*old_prec;
    homs:=HomsToC(A : Precision:=new_prec);
    assert Precision(Codomain(homs[1])) eq new_prec;
    // the maps of each precision are kept: before, a call with another precision replaced them, so
    // the maps returned earlier were no longer the stored ones
    homs0:=HomsToC(A : Precision:=old_prec);
    _:=HomsToC(A : Precision:=new_prec);
    assert IsIdentical(HomsToC(A : Precision:=old_prec),homs0);
    assert IsIdentical(HomsToC(A),homs0);
    assert IsIdentical(HomsToC(A : Precision:=new_prec),homs);
    printf ".";
    B:=EtaleAlgebra(Components(A) cat [NumberField(x^2+2)]);
    img:=[ B!(Components(b) cat <0>) : b in AbsoluteBasis(A) ];
    incl:=Hom(A,B,img : CheckMultiplicative:=true );
    assert incl(One(A)) ne One(B);
    printf ".";
    assert forall{ a : a in AbsoluteBasis(A) | MinimalPolynomial(incl(a)) eq MinimalPolynomial(a)};
    printf ".";
    aut:=[ Automorphisms(K) : K in Components(B) ];
    aut:=[ Random(a) : a in aut ];
    img:=[ B!<aut[i](Components(a)[i]) : i in [1..#aut] > : a in AbsoluteBasis(B) ];
    aut:=Hom(B,B,img: CheckMultiplicative:=true, CheckUnital:=true);
    inv:=Inverse(aut);
    assert forall{ b : b in AbsoluteBasis(B) | (inv*aut)(b) eq b and (aut*inv)(b) eq b};
    printf ".";
    A:=EtaleAlgebra(x^2+x+2);
    B:=EtaleAlgebra(x^2-x+2);
    pi:=PrimitiveElement(B);
    m:=Hom(A,B,[(-pi)^i : i in [0..Dimension(B)-1]]);
    assert Inverse(m)(pi) eq -PrimitiveElement(A);
    assert m(One(A)) eq One(B) and Inverse(m)(One(B)) eq One(A);
    printf ".";
    // Hom refuses, with its own messages, images in another algebra (Magma's error from 'in'
    // before) and a wrong number of images; valid images are still accepted
    A:=EtaleAlgebra(x^2+1); B:=EtaleAlgebra(x^2+1); C:=EtaleAlgebra(x^2+1);
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    for img in [* AbsoluteBasis(C), AbsoluteBasis(A) *] do
        failed:=false;
        try
            _:=Hom(A,B,img);
        catch e
            failed:="must be elements of B" in Join(Split(e`Object," \n")," ");
        end try;
        assert failed;
    end for;
    for img in [* [One(B)], AbsoluteBasis(B) cat [One(B)], [B|], [], [One(C)] *] do
        failed:=false;
        try
            _:=Hom(A,B,img);
        catch e
            failed:="number of images must" in Join(Split(e`Object," \n")," ");
        end try;
        assert failed;
    end for;
    m:=Hom(A,B,AbsoluteBasis(B) : CheckMultiplicative:=true, CheckUnital:=true);
    assert m(PrimitiveElement(A)) eq PrimitiveElement(B) and Inverse(m)(PrimitiveElement(B)) eq PrimitiveElement(A);
    printf ".";
    // NaturalAction, also when the components of V are copies of the ones of K (same polynomial,
    // different objects)
    K1:=NumberField(x^2+5); K2:=NumberField(x^2+5); K3:=NumberField(x^3-2); K4:=NumberField(x^3-2);
    K:=EtaleAlgebra([K1,K3]);
    for V in [ EtaleAlgebra([K1,K3,K1]), EtaleAlgebra([K2,K4,K2]) ] do
        m:=NaturalAction(K,V);
        nfV:=Components(V);
        assert m(K!<K1.1,K3!0>) eq V!<nfV[1].1,nfV[2]!0,nfV[3].1>;
        assert m(K!<K1!0,K3.1>) eq V!<nfV[1]!0,nfV[2].1,nfV[3]!0>;
        a:=Random(K); b:=Random(K);
        assert m(a*b) eq m(a)*m(b) and m(a+b) eq m(a)+m(b) and m(One(K)) eq One(V);
    end for;
    printf ".";
    // HomsToC: the k-th map is the j-th conjugate of the i-th component, in the order of the
    // components
    A:=EtaleAlgebra([NumberField(x^2+5),NumberField(x^3-2),NumberField(x-3 : DoLinearExtension)]);
    a:=A!<[1,2],[1/2,0,3],[5]>;
    hh:=HomsToC(A);
    old:=&cat[ [ ComplexField() ! z : z in Conjugates(y) ] : y in Components(a) ];
    assert #hh eq 6 and [ h(a) : h in hh ] eq old;
    assert forall{ h : h in hh | Abs(h(a*a)-h(a)^2) lt 10^-20 };
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/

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

//------------
// DirectProduct of AlgEtQ
//------------

///## Direct products

/// Given a sequence of étale algebras over $\mathbb{Q}$, returns the direct product, together with lists of inclusions and projections.
intrinsic DirectProduct(seq::SeqEnum[AlgEtQ]) -> AlgEtQ,List,List
{Given a sequence of étale algebras over the rational field, returns the direct product, together with lists of inclusions and projections.}
    all_comps:=[ Components(K) : K in seq ];
    tot_num_comps:=&+[#c : c in all_comps];
    D:=EtaleAlgebra(&cat(all_comps));
    embs:=[* *];
    projs:=[* *];
    counter:=0;
    // The maps are multiplicative by construction: they act component-wise, emb puts the components
    // of K in the components counter+1..counter_new of D (and 0 in the others) and proj keeps these
    // components. Hom checks the multiplicativity on all pairs of basis elements (dim(D)^2 products
    // for proj: almost all of the time of DirectProduct), hence only at assertion level 2. proj is
    // unital; emb is not: it sends One(K) to the idempotent of its components.
    check_maps:=GetAssertions() ge 2;
    for iK->K in seq do
        counter_new:=counter+#all_comps[iK];
        emb_img:=[ D!< counter+1 le j and j le counter_new select Components(a)[j-counter] else 0 : j in [1..tot_num_comps] > : a in AbsoluteBasis(K) ];
        emb:=Hom(K,D,emb_img:CheckMultiplicative:=check_maps, ComputeInverse:=false);
        proj_img:=[ K!< Components(d)[i] : i in [counter+1..counter_new]> : d in AbsoluteBasis(D) ];
        proj:=Hom(D,K,proj_img:CheckMultiplicative:=check_maps, CheckUnital:=check_maps, ComputeInverse:=false);
        assert2 forall{ a : a in AbsoluteBasis(K) | proj(emb(a)) eq a };
        counter:=counter_new;
        Append(~embs,emb);
        Append(~projs,proj);
    end for;
    return D,embs,projs;
end intrinsic;

/* TESTS

    printf "### Testing DirectProduct:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    seq:=[x^2-5,x^2-7,x^2-5,x^2-11,x^3+x+1];
    seq:=[NumberField(f) : f in seq];
    A:=EtaleAlgebra(seq);
    _,_,_:=DirectProduct([A,A,A]);
    printf ".";

    B:=EtaleAlgebra([NumberField(x^8+16),NumberField(x^3+x+1)]);
    _,_,_:=DirectProduct([A,B]);
    printf ".";

    // Hom checks the maps only at level 2. At level 1: the maps are the same as at level 2, they
    // are multiplicative (on random elements), proj is unital, proj_j(emb_i(a)) is a or 0, and the
    // emb_i(One(K_i)) add up to One(D).
    C:=EtaleAlgebra([NumberField(x^4-2),NumberField(x^2+3)]);
    seq:=[A,B,C];
    D2,embs2,projs2:=DirectProduct(seq);
    SetAssertions(1);
    D,embs,projs:=DirectProduct(seq);
    for i in [1..#seq] do
        assert [ AbsoluteCoordinates(embs[i](a)) : a in AbsoluteBasis(seq[i]) ] eq [ AbsoluteCoordinates(embs2[i](a)) : a in AbsoluteBasis(seq[i]) ];
        assert [ projs[i](d) : d in AbsoluteBasis(D) ] eq [ projs2[i](d) : d in AbsoluteBasis(D2) ];
        for t in [1..5] do
            a:=Random(seq[i]); b:=Random(seq[i]);
            c:=Random(D); d:=Random(D);
            assert embs[i](a*b) eq embs[i](a)*embs[i](b);
            assert projs[i](c*d) eq projs[i](c)*projs[i](d);
            assert forall{ j : j in [1..#seq] | projs[j](embs[i](a)) eq (i eq j select a else Zero(seq[j])) };
        end for;
        assert projs[i](One(D)) eq One(seq[i]);
    end for;
    assert &+[ embs[i](One(seq[i])) : i in [1..#seq] ] eq One(D);
    printf ".";

    SetAssertions(1);
    printf " all good!";

*/
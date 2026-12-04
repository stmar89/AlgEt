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

declare attributes AlgEtQ : IsNumberField;

///## Conversion to a number field

/// Given an étale algebra $A$ over $\mathbb{Q}$, returns whether $A$ is a number field, that is, has only one component. If this is the case, then returns also the number field itself together with an isomorphism from $A$ to the number field.
intrinsic IsNumberField(A::AlgEtQ) -> BoolElt,FldNum,Map
{Given an étale algebra over Q returns whether it is a number field, and if so the number field and an isomorphism from the étale algebra to the number field.}
   if not assigned A`IsNumberField then
        Ks,embs,projs:=Components(A);
        if #Ks gt 1 then
            A`IsNumberField:=<false>;
        else
            K:=Ks[1];
            emb:=embs[1];
            proj:=projs[1];
            isom:=map<A->K| x:->proj(x), y:->emb(y) >;
            A`IsNumberField:=<true,K,isom>;
        end if;
   end if;
   if A`IsNumberField[1] then
       return Explode(A`IsNumberField);
   else
       return false,_,_;
   end if;
end intrinsic;

/* TESTS

    printf "### Testing IsNumberField:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    printf ".";
    f:=x^8+16;
    A:=EtaleAlgebra(f);
    test,K,i:=IsNumberField(A);
    assert test;
    for j in [1..100] do
        a:=Random(A);
        b:=Random(A);
        assert i(a+b) eq i(a)+i(b);
        assert i(a*b) eq i(a)*i(b);
        ii:=Inverse(i);
        OK:=MaximalOrder(K);
        a:=Random(OK,3);
        b:=Random(OK,3);
        assert ii(a+b) eq ii(a)+ii(b);
        assert ii(a*b) eq ii(a)*ii(b);
    end for;
    // the output is stored
    assert assigned A`IsNumberField;
    _,K1,i1:=IsNumberField(A);
    assert K1 cmpeq K and forall{ j : j in [1..10] | i1(a) eq i(a) where a:=Random(A) };
    B:=EtaleAlgebra((x^2+5)*(x^3-2));
    assert not IsNumberField(B) and assigned B`IsNumberField and not IsNumberField(B);
    printf ".";



    seq:=[x^2-5,x^2-7];
    seq:=[NumberField(f) : f in seq];
    A:=EtaleAlgebra(seq);
    assert not IsNumberField(A);
    printf ".";

    SetAssertions(1);
    printf " all good!";
*/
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

declare verbose CRT, 2;

declare attributes AlgEtQOrd : CRT_data;
declare attributes AlgEtQIdl : CRT_data;

import "Lattices.m" : crQZ, crZQ, MatrixAtoQ, all_in, zb_dM;
import "Idl.m" : is_ideal_of;

///# Chinese remainder theorem
/// Let $I$ and $J$ be integral fractional ideals over the same order $S$ in an étale algebra.
/// Assume that $I$ and $J$ are coprime, that is, $I+J=S$.
/// Then $I \cap J = I\cdot J$ and we have a canonical $S$-linear isomorphism
/// ```math
/// \frac{S}{I \cap J} \simeq \frac{S}{I} \times \frac{S}{J}.
/// ```

// Let z1,..,zn be ZBasis(S) and let c1,...,cn be the coefficients such that 1=c1z1+...+cnzn.
// Let cc = (c1,...,cn, 0 , ... , 0 ).
// Let zS be the matrix whose rows are given by z1,...,zn.
// Let d be the denominator of zS.
// Let V be such that V*VerticalJoin(d*zS , 0n)=H where 0n is the zero nxn-matrix and H is in HNF.
//
// Let I1+I2=S be ideals.
// Let zI1 and zI2 be the matrices whose rows are given by ZBasis(I1) and ZBasis(I2).
// Let U be such that U*VerticalJoin(d*zI1,d*zI2) = H, where H is in HNF, hence equal to the H
// above.
//
// Then cc*VerticalJoin(d*zS , 0n) = cc * V^-1 * U * VerticalJoin(d*zI1,d*zI2).
// This implies that (a1,...,an,b1,...,bn) = cc*V^-1*U satisfies
// 1 = a1zI11+..+anzI1n + b1zI21 + ... + bnzI2n.
// Set c1 = a1zI11+..+anzI1n and c2 = b1zI21 + ... + bnzI2n.
// Then c1 in I1, c2 in I2 and c1+c2 = 1.

CRT_data_order:=function(S)
    if not assigned S`CRT_data then
        zS:=ZBasis(S);
        d,MS:=zb_dM(S); // MS = d*MatrixAtoQ(zS), with d its denominator (see zbasis_fmt in
                        // Lattices.m)
        M:=VerticalJoin(MS,ZeroMatrix(Integers(),#zS));
        H,V:=HermiteForm(M); // V*M eq H
        cc:=AbsoluteCoordinates([One(Algebra(S))],S)[1];
        vprintf CRT,2 : "ZBasis(S)=%o\nM=\n%o\ncc=%o\nH=\n%o\nV=\n%o\n",zS,M,cc,H,V;
        assert2 DotProduct(cc,zS) eq One(Algebra(S));
        cc:=cc cat [0 : i in [1..#zS]];
        cc:=Matrix([cc])*crZQ(V^-1);
        vprintf CRT,2 : "cc*V^-1=%o\n",cc;
        S`CRT_data:=<cc,d,zS>;
    end if;
    return Explode(S`CRT_data);
end function;

CRT_data_ideal:=function(I)
     if not assigned I`CRT_data then
         _,d:=CRT_data_order(Order(I));
         zI:=ZBasis(I);
         dI,MI:=zb_dM(I); // MI = dI*MatrixAtoQ(zI), and d*MatrixAtoQ(zI) is integral: dI divides d
         assert d mod dI eq 0;
         I`CRT_data:=<(d div dI)*MI,zI>;
         // 20240426 : we now store also the ZBasis, since the attribute might change (eg. when
         // using LLL)
     end if;
     return Explode(I`CRT_data);
end function;

/// Given two integral fractional $S$-ideals $I$ and $J$ which are coprime, two elements $a,b \in S$, returns $e$ such that $(e-a) \in I$ and $(e-b) \in J$.
intrinsic ChineseRemainderTheorem(I::AlgEtQIdl,J::AlgEtQIdl,a::AlgEtQElt,b::AlgEtQElt)-> AlgEtQElt
{Given two integral fractional S-ideals I and J which are coprime, two elements a,b in S, returns e such that (e-a) in I and (e-b) in J.}
    Is:=[I,J];
    as:=[a,b];
    ashat:=[b,a];
    // the following code works only if N = 2
    N:=2;
    S:=Order(Is[1]);
    require a in S and b in S:"The elements must lie in the order of definition of the ideals.";
    require is_ideal_of(J,S):"The ideals must be defined over the same order.";
    Is_min:=[ MinimalInteger(I) : I in Is ];
    g,c1s:=XGCD(Is_min);
    if g ne 1 then
        K:=Algebra(S);
        n:=AbsoluteDimension(K);
        cc:=CRT_data_order(S);
        CI,zI:=CRT_data_ideal(I);
        CJ,zJ:=CRT_data_ideal(J);
        zIs:=[zI,zJ];
        C:=VerticalJoin([ CI,CJ ]);
        vprintf CRT,2 : "zI=\n%o\nzJ=\n%o\nC=\n%o\n",zI,zJ,C;
        H,U:=HermiteForm(C); //U*C = H;
        vprintf CRT,2 : "H=\n%o\nU=\n%o\n",H,U;
        cc:=cc*crZQ(U);
        vprintf CRT,2 : "cc*V^-1*U=%o\n",cc;
        cc:=Partition(Eltseq(cc),n);
        cs:=[ DotProduct(cc[i],zIs[i]) : i in [1..N] ];
        vprintf CRT,2 : "c1,c2=\n%o\n",cs;
        // cs[i] in Is[i] by construction, and \sum_i cs[i] = 1 if and only if I and J are coprime
        require &+cs eq One(K) : "The ideals must be coprime.";
    else
        //1 = g = \sum_i c1s[i]*Is_min[i]
        cs:=[c1s[i]*Is_min[i] : i in [1..N]];// only integers here. very fast
    end if;
    e:=DotProduct(cs,ashat);
    assert2 forall{ i : i in [1..N] | cs[i] in Is[i] };
    assert2 &+cs eq One(Algebra(S));
    assert2 forall{ i : i in [1..N] | e-as[i] in Is[i]};
    vprintf CRT,2 : "all good!\n";
    return e;
end intrinsic;

/// Given a sequence `Is` of integral fractional $S$-ideals, pairwise coprime, and a sequence `as` of elements of $S$, it returns an element $e$ such that, for every index $i$, if $a$ is the $i$-th element of `as` and $I$ is the $i$-th ideal of `Is` then $e-a \in I$.
intrinsic ChineseRemainderTheorem(Is::SeqEnum[AlgEtQIdl],as::SeqEnum[AlgEtQElt])-> AlgEtQElt
{Given a sequence Is of integral fractional S-ideals, pairwise coprime, and a sequence as of elements of S, it returns an element e such that e-as[i] in Is[i] for every i.}
    N:=#as;
    S:=Order(Is[1]);
    require #Is eq N: "The number of ideals must be the number of elements.";
    require all_in(as,S):"The elements must lie in the order of definition of the ideals.";
    require forall{i : i in [2..N] | is_ideal_of(Is[i],S)}:"The ideals must be defined over the same order.";
    // From the last ideal to the first: e = as[i] modulo Is[i], and e is the element of the
    // previous step modulo suf, the intersection of Is[i+1..N]. suf is updated with one meet per
    // step, N-2 in all: computing, for each i, the intersection of all the ideals but Is[i] would
    // also need the prefixes and their combinations with the suffixes (3N-6 meets in all), which
    // are not needed here.
    e:=as[N];
    suf:=Is[N];
    for i in [N-1..1 by -1] do
        e:=ChineseRemainderTheorem(Is[i],suf,as[i],e);
        if i gt 1 then
            suf:=Is[i] meet suf;
        end if;
    end for;
    return e;
end intrinsic;

/// Given a sequence `Is` of $N$ integral fractional $S$-ideals $I_1,\ldots,I_N$, pairwise coprime, returns a function $S \to S^N$ representing the natural isomorphism $S/I \to \frac{S}{I_1}\times \cdots \times \frac{S}{I_N}$, where $I=\prod_i I_i$, and a function $S^N \to S$ representing the inverse. They are functions (of type `UserProgram`), not maps: they are applied as `f(x)`, not as `x@f`. The first one sends an element to a sequence of $N$ elements of $S$, and the second one sends a sequence of $N$ elements of $S$ to an element of $S$.
intrinsic ChineseRemainderTheoremFunctions(Is::SeqEnum[AlgEtQIdl])-> UserProgram,UserProgram
{Given a sequence Is of N integral fractional S-ideals I1,...,IN, pairwise coprime, returns a function S->S^N representing the natural isomorphism S/I -> S/I1 x ... x S/IN, where I is the product of the Ii's, and a function S^N->S representing the inverse. They are functions (of type UserProgram), not maps: they are applied as f(x), not as x@f. The first one sends an element to a sequence of N elements of S, and the second one sends a sequence of N elements of S to an element of S.}
    S:=Order(Is[1]);
    N:=#Is;
    require forall{i : i in [2..N] | is_ideal_of(Is[i],S)}:"The ideals must be defined over the same order.";
    OS:=OneIdeal(S);
    II:=&meet(Is);
    Q,q:=Quotient(OS,II);
    quots:=[];
    maps:=<>;
    for I in Is do
        QI,qI:=Quotient(OS,I);
        Append(~quots,QI);
        Append(~maps,qI);
    end for;
    require #Q eq &*[ #QI : QI in quots ] : "The ideals must be pairwise coprime.";
    D,embs,projs:=DirectSum(quots);
    assert2 IsIsomorphic(D,Q);
    isom:=iso<Q->D | [ &+[embs[j](maps[j](Q.i@@q)) : j in [1..#Is]] : i in [1..Ngens(Q)] ]>;
    // isom : S/&meet(Is) -> \prod_{I in Is} S/I
    // is the natural isomorphism of S-modules.
    // The inverse (constructed by considering isom as an additive map) is automatically S-linear
    func1:=function(x)
        return [projs[j](isom(q(x)))@@maps[j] : j in [1..N] ];
    end function;
    func2:=function(as)
        assert #as eq N;
        return (&+[embs[j](maps[j](as[j])) : j in [1..N] ])@@isom@@q;
    end function;
    assert2 forall{s : s in ZBasis(OS) | func2(func1(s)) -s in II};
    return func1,func2;
end intrinsic;


/* TESTS

    printf "### Testing CRT:";
    //AttachSpec("../spec");
    SetVerbose("CRT",1);
    SetAssertions(2);

    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    E1:=EquationOrder(A);

    pp:=PrimesAbove(Conductor(E1));
    pp13:=[ P : P in pp | MinimalInteger(P) eq 13 ];

    pairs:=[];
    for i in [1..10000] do
        repeat
            a:=Random(E1);
        until not a in pp13[1];
        repeat
            b:=Random(E1);
        until not b in pp13[2];
        Append(~pairs,[a,b]);
    end for;
    printf ".";
    // test 1

    out1:=[];
    for pair in pairs do
        a:=pair[1];
        b:=pair[2];
        e:=ChineseRemainderTheorem(pp13[1],pp13[2],a,b);
        Append(~out1,e);
    end for;
    printf ".";

    // test 2
    out2:=[];
    e1:=ChineseRemainderTheorem(pp13[1],pp13[2],A!1,A!0);
    e2:=ChineseRemainderTheorem(pp13[1],pp13[2],A!0,A!1);
    for pair in pairs do
        a:=pair[1];
        b:=pair[2];
        e:=a*e1+b*e2;
        Append(~out2,e);
    end for;
    printf ".";
    pp13:=pp13[1]*pp13[2];
    assert forall{i : i in [1..#out1] | (out1[i] - out2[i]) in pp13};

    // test 3 : >2 primes
    tuples:=[];
    for i in [1..1000] do
        i_tup:=[];
        for j in [1..#pp] do
            repeat
                a:=Random(E1);
            until not a in pp[j];
            Append(~i_tup,a);
        end for;
        Append(~tuples,i_tup);
    end for;

    out3:=[];
    out4:=[];
    for tup in tuples do
        e:=ChineseRemainderTheorem(pp,tup);
        Append(~out3,e);
    end for;

    f,g:=ChineseRemainderTheoremFunctions(pp);
    for tup in tuples do
        e:=g(tup);
        Append(~out4,e);
    end for;

    I:=&meet(pp);
    assert forall{i : i in [1..#out3] | (out3[i] - out4[i]) in I};

    printf ".";


    f:=x^6 - 3*x^5 - 3*x^4 + 65*x^3 - 48*x^2 - 768*x + 4096;
    A:=EtaleAlgebra(f);
    gensT:=[
        <[ 1, 0 ], [ 1/9, 5/6, 1, 41/18 ]>,
        <[ 0, 1 ], [ 0, 1, 0, 0 ]>,
        <[ 0, 0 ], [ 8/9, 11/6, 4/3, 133/18 ]>,
        <[ 0, 0 ], [ 0, 8/3, 7/3, 29/3 ]>,
        <[ 0, 0 ], [ 0, 0, 3, 3 ]>,
        <[ 0, 0 ], [ 0, 0, 0, 18 ]>
    ];
    gensT:=[ A ! g : g in gensT ];
    T:=Order(gensT);
    assert #PicardGroup(T) eq 192;
    printf ".";

    // ideals that are not coprime are refused
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A);
    P:=PrimesAbove(2*OneIdeal(O))[1];
    failed:=false; try _:=ChineseRemainderTheorem(P,P,One(A),Zero(A)); catch e failed:=true; end try; assert failed;
    failed:=false; try _:=ChineseRemainderTheoremFunctions([P,P]); catch e failed:=true; end try; assert failed;
    printf ".";
    // An ideal of another algebra (B is a copy of A) is refused with the message of the intrinsic,
    // not with the error of eq of orders of different algebras.
    words:=func< e | Join(Split(e`Object," \n")," ") >;
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+5); B:=EtaleAlgebra(x^2+5);
    I:=Ideal(EquationOrder(A),[A!3,PrimitiveElement(A)+1]); J:=Ideal(EquationOrder(B),[B!2,PrimitiveElement(B)+1]);
    msg:="The ideals must be defined over the same order.";
    failed:=false; try _:=ChineseRemainderTheorem(I,J,One(A),Zero(A)); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=ChineseRemainderTheorem([I,J],[One(A),Zero(A)]); catch e failed:=msg in words(e); end try; assert failed;
    failed:=false; try _:=ChineseRemainderTheoremFunctions([I,J]); catch e failed:=msg in words(e); end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";

*/
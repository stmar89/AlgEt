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
// [CM] S. Marseglia, "Cohen-Macaulay type of orders, generators and ideal classes", J. Algebra 658
//      (2024).



freeze;

import "OverOrders.m" : store_overorders;
import "Lattices.m" : zb_from_seq, lattice_hnf;
import "Ord.m" : create_order;

RemoveBlanks:=function(str)
// given a string str removes the blank spaces
    return &cat(Split(str," "));
end function;

///# Printing and Saving

//------------
// Print to string
//------------

intrinsic PrintSeqAlgEtQElt(seq::SeqEnum[AlgEtQElt]) -> SeqEnum,MonStgElt
{Given a sequence of elements, returns a sequence of tuples of sequence of rational numbers that can be coerced into the original algebra to obtain the input sequence. As a second output, returns a string that can be printed to file.}
    seq:=[ < Eltseq(c) : c in Components(elt) > : elt in seq ];
    str:=RemoveBlanks(Sprint(seq));
    return seq,str;
end intrinsic;

/// Given an order $R$, returns a string that contains the data about the weak equivalence classes of $R$, sorted by multiplicator ring. In particular, the overorders of $R$ can be recovered from this string. Such a string can be easily printed to file. To load the string, after using `Read()` on the file, use the intrinsic `LoadWKICM`.
intrinsic PrintWKICM(R::AlgEtQOrd) -> MonStgElt
{Given an order R, returns a string that contains the data about the weak equivalence classes of R, sorted by multiplicator ring. In particular, the overorders of R can be recovered from this string. Such a string can be easily printed to file. To load the string, after using Read() on the file, use the intrinsic LoadWKICM.}
    str:="<\n";
    A:=Algebra(R);
    nf:=Components(A);
    nf_poly:=[ Coefficients((DefiningPolynomial(K))) : K in nf ];
    str cat:=RemoveBlanks(Sprint(nf_poly)) cat ",\n";
    oo:=FindOverOrders(R);
    // the overorders are sorted by the index [S:R] (see sort_overorders in OverOrders.m): R is the
    // first one, as LoadWKICM expects
    assert R eq oo[1];
    // init the string
    str cat:="<\n";
    for iS->S in oo do
        wkS:=WKICM_bar(S);
        // we sort it in such a way that the invertible class is the first and represented by 1*S
        // this is not done in WkClasses.m
        invcl:=[ IsInvertible(I) select 1 else 0 : I in wkS ];
        assert &+invcl eq 1; //only one inv class
        ind:=Index(invcl,1);
        wkS:=[ OneIdeal(S) ] cat Remove(wkS,ind);
        // produce the string
        str cat:="<\n";
        for iI->I in wkS do
            _,strI:=PrintSeqAlgEtQElt(ZBasis(I));
            if iI ne #wkS then
                str cat:=strI cat ",\n";
            else
                str cat:=strI cat "\n";
            end if;
        end for;
        if iS ne #oo then
            str cat:= ">,\n";
        else
            str cat:= ">\n";
        end if;
    end for;
    str cat:= ">\n>";
    return str;
end intrinsic;

/// Given a string produced with `PrintWKICM` it returns the corresponding order $R$ with populated attributes regarding overorders and weak equivalence classes. These can be recovered with the appropriate intrinsics.
intrinsic LoadWKICM(str::MonStgElt) -> AlgEtQOrd
{Given a string produced with PrintWKICM it returns the corresponding order R with populated attributes regarding overorders and weak equivalence classes. These can be recovered with the appropriate intrinsics.}

    data:=eval(str);
    require #data eq 2 : "The string must be in the format of PrintWKICM.";
    PP:=PolynomialRing(Rationals());
    ff:=[ PP!f : f in data[1]];
    // DoLinearExtension: for the Q components, as in EtaleAlgebra(f)
    A:=EtaleAlgebra([NumberField(f : DoLinearExtension) : f in ff ]);
    wk:=data[2];

    // The first ideal saved for each overorder S is OneIdeal(S) (PrintWKICM has always saved it
    // so): its saved Z-basis is a Z-basis of S. So S is created from it, without the closure under
    // multiplication computed by Order(gens): one HNF gives the hash, and the saved Z-basis is kept
    // as the working Z-basis of S, as it is (it is not LLL-reduced again), so that PrintWKICM
    // of the loaded order prints the same Z-bases. That the saved lattice is an order is verified
    // at assertion level 2 by create_order, and at every assertion level below, where the first
    // ideal is required to be the order.
    dim:=AbsoluteDimension(A);
    ooR:=[];
    for j in [1..#wk] do
        zbS:=[ A!s : s in wk[j][1] ];
        require #zbS eq dim : "The first ideal of each overorder must be given by a Z-basis.";
        H,d:=lattice_hnf(zbS);
        require Nrows(H) eq dim : "The first ideal of each overorder must be given by a Z-basis.";
        Append(~ooR,create_order(A : H:=H, d:=d, Z:=zb_from_seq(A,zbS), Reduce:=false));
    end for;
    require #{@ S : S in ooR @} eq #ooR : "The string must not contain repeated overorders.";
    indices:=[ Index(S,ooR[1]) : S in ooR ];
    require forall{ i : i in indices | Denominator(i) eq 1 } : "The first order must be contained in the others.";
    assert2 forall{ S : S in ooR | ooR[1] subset S };
    max,indO:=Max(indices);
    assert #[ i : i in indices | i eq max ] eq 1; //sanity check
    O:=ooR[indO]; // this is the maximal order of A
    O`IsMaximal:=true;
    test,OasProd:=IsProductOfOrders(O);
    assert test;
    for i in [1..#OasProd] do
        OL:=OasProd[i];
        OL`Maximal:=true;
        OL`MaximalOrder:=OL;
    end for;
    O`IsGorenstein:=true;
    assert2 O eq MaximalOrder(A); // computed before the attribute is set below
    A`MaximalOrder:=O;
    if #wk gt 1 then
        R:=ooR[1]; // the first one is R
    else
        R:=O; //to save attributes
        assert indO eq 1; //sanity check
    end if;
    wkR:=[];
    for iS->dataS in wk do
        S:=ooR[iS];
        // S is Gorenstein if and only if it has only one weak equivalence class of fractional
        // S-ideals with multiplicator ring S [CM, Corollary 5.3]
        S`IsGorenstein:=#dataS eq 1;
        wkS:=[];
        for iI->I in dataS do
            zbI:=[A!s : s in I];
            IS:=Ideal(S,zbI);
            // The first ideal of each overorder is the order itself (the invertible class). For iI
            // eq 1, zbI is the Z-basis of the lattice L from which S was created, assumed to be an
            // order (see above), and IS = S*L = L*L: its hash is computed here from the products of
            // zbI with ZBasis(S) (before its Z-basis is set below), so this verifies that L*L = L,
            // that is, that L is an order. Indeed a full lattice L with L*L = L contains 1: it is a
            // finitely generated module over the ring T = (L:L) and an ideal of T, so (1-e)*L = 0
            // for some e in L, and L contains a non-zero-divisor, hence e = 1.
            require iI ne 1 or myHash(IS) eq myHash(S) : "The first ideal of each overorder must be the order.";
            IS`MultiplicatorRing:=S;
            IS`ZBasis:=zb_from_seq(A,zbI);
            IS`IsInvertible:=iI eq 1; //only the first is invertible
            Append(~wkS,IS);
            // R is contained in S (the index is required above, the inclusion is verified at
            // assertion level 2): the restriction keeps the Z-basis, the multiplicator ring and the
            // hash of IS.
            IR:=RestrictToSuborder(IS,R : Check:=false);
            Append(~wkR,IR);
        end for;
        S`WKICM_bar:=wkS;
    end for;
    store_overorders(R,ooR); // sorted as in OverOrders
    R`WKICM:=wkR;
    R`WKICM_barPopulated:=true; // as after PopulateWKICM_bar(R)
    return R;
end intrinsic;



/* TESTS

    printf "### Testing Print Saving:";
    //AttachSpec("../spec");
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    f:=x^6 - 3*x^5 - 3*x^4 + 65*x^3 - 48*x^2 - 768*x + 4096;
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    seq,str:=PrintSeqAlgEtQElt(ZBasis(E));
    assert Order([ A! s : s in eval(str)]) eq E;
    printf ".";

    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=x^8+16;
    A:=EtaleAlgebra(f);
    O:=MaximalOrder(A);
    str:=PrintWKICM(O);
    O1:=LoadWKICM(str);
    printf ".";

    //AttachSpec("../spec");
    _<x>:=PolynomialRing(Integers());
    f:=x^8+16;
    A:=EtaleAlgebra(f);
    F:=PrimitiveElement(A);
    R:=Order([F,2/F]);
    str:=PrintWKICM(R);
    R1:=LoadWKICM(str);
    assert #WKICM(R) eq #WKICM(R1);
    assert #FindOverOrders(R) eq #FindOverOrders(R1);
    printf ".";

    // PrintWKICM after PopulateWKICM_bar only (one singular prime: the classes of E are not built),
    // and LoadWKICM, which marks the loaded order as populated, as PopulateWKICM_bar does
    E:=EquationOrder(EtaleAlgebra(x^3+31*x^2+43*x+77));
    PopulateWKICM_bar(E);
    assert not assigned E`WKICM;
    E1:=LoadWKICM(PrintWKICM(E));
    assert assigned E1`WKICM_barPopulated;
    oo1:=E1`OverOrders;
    PopulateWKICM_bar(E1); // returns at once
    assert IsIdentical(E1`OverOrders,oo1);
    assert #WKICM(E1) eq 23 and #WKICM(E) eq 23 and #oo1 eq 15;
    printf ".";

    // an algebra with a Q component
    A:=EtaleAlgebra((x-1)*(x^2+5));
    E:=EquationOrder(A);
    E1:=LoadWKICM(PrintWKICM(E));
    assert #WKICM(E) eq #WKICM(E1);
    assert #FindOverOrders(E) eq #FindOverOrders(E1);
    printf ".";

    // LoadWKICM creates the overorders from their saved Z-bases without the closure computed by
    // Order: the same orders as Order, with the saved Z-bases as working Z-bases (and generators).
    // So PrintWKICM of the loaded order gives the same string, and the weak equivalence classes
    // and the overorders are the saved ones. At assertion level 1, a saved Z-basis of an overorder
    // which spans a lattice which is not an order gives an error.
    A:=EtaleAlgebra(x^3-2);
    a:=PrimitiveElement(A);
    R:=Order([2*a]);
    str:=PrintWKICM(R);
    R1:=LoadWKICM(str);
    A1:=Algebra(R1);
    data:=eval(str);
    for wkS in data[2] do
        S:=Order([ A1!s : s in wkS[1] ] : CheckIsKnownOrder:=false); // a new copy
        T:=A1`KnownOrders[Index(A1`KnownOrders,S)]; // the one created by LoadWKICM
        assert not IsIdentical(S,T) and myHash(S) eq myHash(T);
        assert ZBasis(T) eq [ A1!s : s in wkS[1] ] and Generators(T) eq ZBasis(T);
        assert T in FindOverOrders(R1) and ZBasis(OneIdeal(T)) eq ZBasis(T);
    end for;
    assert PrintWKICM(R1) eq str;
    assert #FindOverOrders(R1) eq #data[2] and #WKICM(R1) eq &+[ #wkS : wkS in data[2] ];
    assert forall{ I : I in WKICM(R1) | Order(I) eq R1 and I in [ RestrictToSuborder(J,R1) : J in WKICM_bar(MultiplicatorRing(I)) ] };
    for f in [ x^8+16, (x-1)*(x^2+5), x^4+6*x^2+25 ] do
        E:=EquationOrder(EtaleAlgebra(f));
        str2:=PrintWKICM(E);
        assert PrintWKICM(LoadWKICM(str2)) eq str2;
    end for;
    T:=Order([One(A),2*a,2*a^2]);
    assert T in FindOverOrders(R) and T ne R;
    _,s0:=PrintSeqAlgEtQElt(ZBasis(OneIdeal(T)));
    // a lattice which contains R and is not closed under multiplication
    _,s1:=PrintSeqAlgEtQElt([One(A),a,4*a^2]);
    // a lattice L which is closed under multiplication and does not contain 1, with L*L of the
    // same index: u*T for a unit u of the maximal order which is not in T
    u:=a-1;
    assert IsUnit(u) and not u in T and not One(A) in Ideal(T,u);
    _,s2:=PrintSeqAlgEtQElt([ u*z : z in ZBasis(OneIdeal(T)) ]);
    // fewer elements than the dimension, and elements which are not linearly independent
    _,s3:=PrintSeqAlgEtQElt([One(A),2*a]);
    _,s4:=PrintSeqAlgEtQElt([One(A),2*a,2*a+1]);
    p:=Position(str,s0);
    assert p gt 0;
    SetAssertions(1);
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the message are compared without the line breaks.
    for t in [ <s1,"must be the order">, <s2,"must be the order">, <s3,"must be given by a Z-basis">,
               <s4,"must be given by a Z-basis"> ] do
        str1:=Substring(str,1,p-1) cat t[1] cat Substring(str,p+#s0,#str-p-#s0+1);
        failed:=false;
        try
            _:=LoadWKICM(str1);
        catch e
            failed:=t[2] in Join(Split(e`Object," \n")," ");
        end try;
        assert failed;
    end for;
    SetAssertions(2);
    printf ".";

    // a string which is not the output of PrintWKICM
    failed:=false; try _:=LoadWKICM("<[1,2,3]>"); catch e failed:=true; end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/
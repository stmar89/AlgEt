/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////



freeze;

import "OverOrders.m" : store_overorders;
import "Lattices.m" : zb_from_seq;
import "Ord.m" : order_from_closed_span;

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

intrinsic PrintWKICM(R::AlgEtQOrd) -> MonStgElt
{Given an order R, returns a string that contains the data about the weak equivalence classes of R, sorted by multiplicator ring. In particular, the overorders of R can be recovered from this string. Such string can be easily printed to file. To load the string, after using Read() on the file, use the intrinsic LoadWKICM.}
    str:="<\n";
    A:=Algebra(R);
    nf:=Components(A);
    nf_poly:=[ Coefficients((DefiningPolynomial(K))) : K in nf ];
    str cat:=RemoveBlanks(Sprint(nf_poly)) cat ",\n";
    oo:=FindOverOrders(R);
    // we make sure that R is oo[1]
    if R ne oo[1] then
        ind:=Index(oo,R);
        assert ind ne 0;
        S:=oo[1];
        oo[ind]:=S;
        oo[1]:=R;
    end if;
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

intrinsic LoadWKICM(str::MonStgElt) -> AlgEtQOrd
{Given a string produced with PrintWKICM it returns the corresponding order R with populated attributes regarding overorders and weak equivalence classes. These can be recovered with the appropriate intrinsics.}

    data:=eval(str);
    require #data eq 2 : "the string is not in the format of PrintWKICM";
    PP:=PolynomialRing(Rationals());
    ff:=[ PP!f : f in data[1]];
    // DoLinearExtension: for the Q components, as in EtaleAlgebra(f)
    A:=EtaleAlgebra([NumberField(f : DoLinearExtension) : f in ff ]);
    wk:=data[2];

    // The first ideal saved for each overorder S is OneIdeal(S) (PrintWKICM has always saved it
    // so): its Z-basis is a Z-basis of S, so the order is created without the closure computed by
    // Order(gens), as the same order (see order_from_closed_span). The closure is verified below,
    // at every assertion level, where the first ideal is required to be the order.
    ooR:=[ order_from_closed_span([ A ! s : s in wk[j][1]]) : j in [1..#wk] ];
    require #{@ S : S in ooR @} eq #ooR : "the string contains repeated overorders";
    indices:=[ Index(S,ooR[1]) : S in ooR ];
    require forall{ i : i in indices | Denominator(i) eq 1 } : "the first order must be contained in the others";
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
        S`IsGorenstein:=#dataS eq 1; //only one weak equivalence class
        wkS:=[];
        for iI->I in dataS do
            zbI:=[A!s : s in I];
            IS:=Ideal(S,zbI);
            // The first ideal of each overorder is the order itself (the invertible class). For iI
            // eq 1, zbI spans the lattice L from which S was created, as the lattice spanned by 1
            // and L, assumed to be closed under multiplication (see above). For a Z-basis of an
            // order, S = L and IS = S*L = L*L contains L: Index computes the Z-basis of IS here,
            // from the products of zbI with ZBasis(S) (before it is set below), so this verifies
            // that L*L = L.
            require iI ne 1 or Index(IS) eq Index(S) : "the first ideal of each overorder must be the order";
            IS`MultiplicatorRing:=S;
            IS`ZBasis:=zb_from_seq(A,zbI);
            IS`IsInvertible:=iI eq 1; //only the first is invertible
            Append(~wkS,IS);
            IR:=R!!IS;
            Append(~wkR,IR); // R!!IS keeps the Z-basis, the multiplicator ring and the hash of IS
        end for;
        S`WKICM_bar:=wkS;
    end for;
    store_overorders(R,ooR); // sorted as in OverOrders
    R`WKICM:=wkR;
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

    // an algebra with a Q component
    A:=EtaleAlgebra((x-1)*(x^2+5));
    E:=EquationOrder(A);
    E1:=LoadWKICM(PrintWKICM(E));
    assert #WKICM(E) eq #WKICM(E1);
    assert #FindOverOrders(E) eq #FindOverOrders(E1);
    printf ".";

    // LoadWKICM creates the overorders from their saved Z-bases without the closure computed by
    // Order (see order_from_closed_span): the same orders as Order, with the same Z-bases and
    // generators. At assertion level 1, a saved Z-basis of an overorder which spans a lattice not
    // closed under multiplication gives an error.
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
        assert ZBasis(S) eq ZBasis(T) and Generators(S) eq Generators(T);
    end for;
    T:=Order([One(A),2*a,2*a^2]);
    assert T in FindOverOrders(R) and T ne R;
    _,s0:=PrintSeqAlgEtQElt(ZBasis(OneIdeal(T)));
    // a lattice which contains R and is not closed under multiplication
    _,s1:=PrintSeqAlgEtQElt([One(A),a,4*a^2]);
    p:=Position(str,s0);
    assert p gt 0;
    str1:=Substring(str,1,p-1) cat s1 cat Substring(str,p+#s0,#str-p-#s0+1);
    SetAssertions(1);
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the message are compared without the line breaks.
    failed:=false;
    try
        _:=LoadWKICM(str1);
    catch e
        failed:="must be the order" in Join(Split(e`Object," \n")," ");
    end try;
    SetAssertions(2);
    assert failed;
    printf ".";

    // a string which is not the output of PrintWKICM
    failed:=false; try _:=LoadWKICM("<[1,2,3]>"); catch e failed:=true; end try; assert failed;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/
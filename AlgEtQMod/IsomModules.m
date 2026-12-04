/* vim: set syntax=magma :*/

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

declare verbose IsomModules, 2;

import "../AlgEtQ/Lattices.m" : crQZ, crZQ, Columns;
import "PowerBass.m" : is_pure_power_internal;

//------------
// Isomorphism Testing for modules
//------------

/// Given two modules I and J returns whether they are isomorphic. In the two special cases below, when they are isomorphic, it also returns an isomorphism, as a map from the universe algebra to itself sending I onto J; otherwise the second output is not assigned.
/// The vararg UseSpecializedMethod (default true) triggers the use of specialized code in the following two special cases: when I and J are fractional ideals, or when they are modules in V over a Bass order S in K with V = K^s for some s.
/// The vararg Method allows to choose if the isomorphism testing is done with "Magma", very slow, or with the Hecke/Nemo package for julia, which is much faster.
/// To use the latter option, install julia, add the package Hecke and build the package.
/// Detailed instructions are provided in the example file in the GitHub repository.
/// Method should be of the form "julia -J /tmp/Hecke.so ~/path/to/AlgEt/AlgEtQMod/" (the ".so" might be different according to your OS, according to the output of the julia command "Hecke.build()").
intrinsic IsIsomorphic(I::AlgEtQMod,J::AlgEtQMod : Method:="Magma",UseSpecializedMethod:=true) -> BoolElt, Map
{Given two modules I and J returns whether they are isomorphic. In the two special cases below, when they are isomorphic, it also returns an isomorphism, as a map from the universe algebra to itself sending I onto J; otherwise the second output is not assigned.
The vararg UseSpecializedMethod (default true) triggers the use of specialized code in the following two special cases: when I and J are fractional ideals, or when they are modules in V over a Bass order S in K with V = K^s for some s.
The vararg Method allows to choose if the isomorphism testing is done with "Magma", very slow, or with the Hecke/Nemo package for julia, which is much faster.
To use the latter option, install julia, add the package Hecke and build the package.
Detailed instructions are provided in the example file in the GitHub repository.
Method should be of the form "julia -J /tmp/Hecke.so ~/path/to/AlgEt/AlgEtQMod/" (the ".so" might be different according to your OS, according to the output of the julia command "Hecke.build()").}
//TODO return also the isomorphism. Below there are some comments about it. Add it above as well.

    // #Method first: Method[1..5] fails on a shorter string, before the message of the require
    require Method eq "Magma" or (#Method ge 5 and Method[1..5] eq "julia") : "The vararg Method must be \"Magma\" or a string starting with \"julia\".";
    V,m:=UniverseAlgebra(I);
    VJ,mJ:=UniverseAlgebra(J);
    S:=Order(I);
    require S eq Order(J) : "The modules must be over the same order.";
    require V eq VJ and forall{b : b in Basis(Algebra(S)) | m(b) eq mJ(b)} : "The modules must be compatible.";
    
    if UseSpecializedMethod then
        if V eq Algebra(S) and forall{b:b in AbsoluteBasis(V)|m(b) eq b} then 
            // fractional ideals case
            dsr1:=DirectSumRepresentation(I)[1];
            dsr2:=DirectSumRepresentation(J)[1];
            Iid:=dsr1[1];
            Jid:=dsr2[1];
            test,x:=IsIsomorphic(Iid,Jid);
            if not test then
                return false,_;
            else
                assert2 Iid eq x*Jid;
                m1:=dsr1[2](One(V));
                m2:=dsr2[2](One(V));
                isom:=Hom(V,V,[(b/m1)*(1/x)*m2 : b in AbsoluteBasis(V)]);
                assert2 Module(S,m,[isom(z):z in ZBasis(I)]) eq J;
                assert2 Module(S,m,[z@@isom:z in ZBasis(J)]) eq I;
                return true,isom;
            end if;
        end if;
        if IsBass(S) and is_pure_power_internal(m) then
            // power of Bass case
            return IsIsomorphicOverBassOrder(I,J);
        end if;
    end if;

    pi:=PrimitiveElement(Algebra(S));
    if not pi in S then
        pi:=pi*Exponent(Quotient(pi*S + OneIdeal(S),OneIdeal(S)));
    end if;
    pi:=m(pi);
    // pi is now a primitive element of K such that Z[pi] c S.
    
    // Two Z[pi] modules are isomorphic iff the matrices representing
    // multiplication by pi are Z-conjugate.
    // The Z-bases are not LLL-reduced first: on modules over Z+3O in a cubic field, AreGLConjugate
    // was 43% slower with the LLL-reduced bases (ZBasisLLL).
    // The matrices of the multiplication by pi in the Z-bases of I and J (row i: the coordinates of
    // pi times the i-th element of the Z-basis), integral since pi is in S.
    matI:=crQZ(RepresentationMatrix(pi,I));
    matJ:=crQZ(RepresentationMatrix(pi,J));
    if Method eq "Magma" then
        test,T:=AreGLConjugate(matI,matJ);
        if test then
            // matI*T eq T*matJ
            /*
            // TODO add isom. it should be something like what is below
            zz:=ZBasis(I);
            assert forall{r:r in Rows(T)|DotProduct(Eltseq(r),ZBasis(J)) in I};
            mat:=crZQ(matI)^-1*T^-1*matJ;

            imgs:=[ DotProduct(Eltseq(r),AbsoluteBasis(V)) : r in Columns(mat) ];
            isom:=Hom(V,V,imgs);
            assert Module(S,m,[isom(z):z in ZBasis(I)]) eq J;
            return true,isom;
            */
            return true,_;
        else
            return false,_;
        end if;
    else //Method eq "julia ...."
        ID:=&cat[ Sprint(Random(0,9)) : i in [1..20] ];
        file:="tmp_" cat ID cat ".txt";
        str:=Sprintf("[\n%o,\n%o\n]\n", Eltseq(matI),Eltseq(matJ));
        fprintf file, "%o",str;
        julia_str:=Pipe(Method cat "IsIsomorphic_julia_script.jl " cat file,"");
        assert julia_str[1..7] eq "Vector[";
        indices:=eval(julia_str[8..Index(julia_str,"]")]);
        // file is erased inside the julia script immediately after loading
        if #indices eq 2 then
        // the matrices are not conjugate
            return false,_;
        else
            assert #indices eq 1;
            /*
            //TODO
            // add isom. it should be similar to what we have above
            return true,isom;
            */
            return true,_;
        end if;
    end if;
end intrinsic;

//------------
// Isomorphism Classes for modules
//------------

/// Given an order R in some AlgEtQ K, where K acts on some V, by m:K->V, returns representatives of the isomorphism classes of the R-module lattices in V.
/// The vararg UseSpecializedMethod (default true) triggers the use of specialized code in the following two special cases: when K=V by using IdealClassMonoid, or when V = K^s for some s and R is Bass, by using IsomorphismClassesOverBassOrder.
/// The vararg Method allows to choose if the isomorphism testing is done with "Magma", very slow, or with the Hecke/Nemo package for julia, which is much faster.
/// To use the latter option, install julia, add the package Hecke and build the package.
/// Detailed instructions are provided in the example file in the GitHub repository.
/// Method should be of the form "julia -J /tmp/Hecke.so ~/path/to/AlgEt/AlgEtQMod/" (the ".so" might be different according to your OS, according to the output of the julia command "Hecke.build()").
intrinsic IsomorphismClasses(R::AlgEtQOrd,m::Map : Method:="Magma", UseSpecializedMethod:=true) -> SeqEnum[AlgEtQMod]
{Given an order R in some AlgEtQ K, where K acts on some V, by m:K->V, returns representatives of the isomorphism classes of the R-module lattices in V.
The vararg UseSpecializedMethod (default true) triggers the use of specialized code in the following two special cases: when K=V by using IdealClassMonoid, or when V = K^s for some s and R is Bass, by using IsomorphismClassesOverBassOrder.
The vararg Method allows to choose if the isomorphism testing is done with "Magma", very slow, or with the Hecke/Nemo package for julia, which is much faster.
To use the latter option, install julia, add the package Hecke and build the package.
Detailed instructions are provided in the example file in the GitHub repository.
Method should be of the form "julia -J /tmp/Hecke.so ~/path/to/AlgEt/AlgEtQMod/" (the ".so" might be different according to your OS, according to the output of the julia command "Hecke.build()").}
    // #Method first: Method[1..5] fails on a shorter string, before the message of the require
    require Method eq "Magma" or (#Method ge 5 and Method[1..5] eq "julia") : "The vararg Method must be \"Magma\" or a string starting with \"julia\".";
    // the code below assumes that m is the natural action of K on V (it matches the components of K
    // and V by their defining polynomials)
    require Domain(m) cmpeq Algebra(R) : "The domain of m must be the algebra of R.";
    require forall{ b : b in AbsoluteBasis(Domain(m)) | m(b) eq NaturalAction(Domain(m),Codomain(m))(b) } : "The map m must be the natural action of the algebra of R.";

    if UseSpecializedMethod then
        if Codomain(m) eq Domain(m) and forall{b:b in AbsoluteBasis(Domain(m))|m(b) eq b} then 
            // early exit: using ICM
            return [ ModuleFromDirectSum(R,m,[<I,m>]) : I in ICM(R) ];
        end if;
        if IsBass(R) and is_pure_power_internal(m) then
            // early exit: using power-of-Bass code
            return IsomorphismClassesOverBassOrder(R,m);
        end if;
    end if;

    V:=Codomain(m);
    K:=Domain(m);
    pi:=PrimitiveElement(K);
    if not pi in R then
        pi:=pi*Exponent(Quotient(pi*R + OneIdeal(R),OneIdeal(R)));
    end if;
    pi:=m(pi);
    O:=MaximalOrder(K);
    Vnf:=Components(V);
    Knfpoly:=[ DefiningPolynomial(L) : L in Components(K) ];
    Vnfpoly:=[ DefiningPolynomial(L) : L in Vnf ];
    MO:=Module(R,m,<1*MaximalOrder(Vnf[i]) : i in [1..#Vnf]>);
    mat:=RepresentationMatrix(pi,MO);
    min_poly:=MinimalPolynomial(mat);
    char_poly:=CharacteristicPolynomial(mat);
    ff:=ExtendToMaximalOrder(Conductor(R));
    test,ff_prod:=IsProductOfIdeals(ff);
    assert test;
    // last occurrence of each number field of the decomposition of K, as an index in the
    // decomposition of V
    ind:=[ #Vnfpoly+1 - Index(Reverse(Vnfpoly),fK)  : fK in Knfpoly ];
    tup:=<ff_prod[Index(Knfpoly,Vnfpoly[i])] : i in [1..#Vnf]>;
    assert forall{i : i in [1..#tup] | Vnf[i] eq NumberField(Order(tup[i]))};
    Mff:=Module(R,m,tup);
    vprint IsomModules,1 : "candidates:";
    vtime IsomModules,1 : candidates:=IntermediateModulesWithTrivialExtension(MO,Mff,O);
    // candidates contains all representatives of the isomorphism classes of modules whose
    // O-extension is the trivial Steinitz class.
    vprint IsomModules,1 : #candidates;
    classes:=[]; // the final output

    // now we sieve out a minimal set of representatives of the isomorphism classes from candidates.
    if Method eq "Magma" then
        classes_O:=[];
        for M in candidates do
            if not exists{ N : N in classes_O | IsIsomorphic(M,N : Method:=Method) } then
                Append(~classes_O,M);
            end if;
        end for;
    else //Method eq "julia ...."
        ID:=&cat[ Sprint(Random(0,9)) : i in [1..20] ];
        file:="tmp_" cat ID cat ".txt";
        str:="[\n";
        for i->I in candidates do
            mat:=RepresentationMatrix(pi,I);
            assert2 MinimalPolynomial(mat) eq min_poly;
            assert2 CharacteristicPolynomial(mat) eq char_poly;
            str cat:=Sprintf("%o,\n", Eltseq(mat));
        end for;
        str:=Prune(Prune(str)) cat "\n]\n";
        fprintf file, "%o",str;
        julia_str:=Pipe(Method cat "IsIsomorphic_julia_script.jl " cat file,"");
        assert julia_str[1..7] eq "Vector[";
        indices_of_classes_O:=eval(julia_str[8..Index(julia_str,"]")]);
        vprintf IsomModules,1 : "indices_of_classes_k = %o\n",indices_of_classes_O;
        classes_O:=[candidates[i] : i in indices_of_classes_O];
    end if;
    assert2 forall{i:i,j in [1..#classes_O]|(i eq j) eq IsIsomorphic(classes_O[i],classes_O[j])};

    PO,pO:=PicardGroup(O);
    for g in PO do
        if g eq Zero(PO) then
            classes_k:=classes_O; 
        else
            _,Ik:=CoprimeRepresentative(pO(g),ff); // Ik+ff=O, Ik cap ff = Ik*ff
            assert2 not IsPrincipal(Ik);
            test,Ik_prod:=IsProductOfIdeals(Ik);
            assert test;
            // MffIk = f1^(s1-1)+f1I1 + ... + fn^(sn-1)+fnIn
            MffIk:=Module(R,m,<i notin ind select ff_prod[Index(Knfpoly,Vnfpoly[i])] 
                                        else ff_prod[Index(Knfpoly,Vnfpoly[i])]*Ik_prod[Index(Knfpoly,Vnfpoly[i])]
                                        : i in [1..#Vnf]>);
            zbMffIk:=ZBasis(MffIk);
            e:=ChineseRemainderTheorem(ff,Ik,One(K),Zero(K)); // e in Ik, e-1 in ff.
            // e can be a zero-divisor: nothing forces its components to be non-zero where ff is
            // trivial (R maximal there), e.g. e=0 when R=O. Only e in Ik and e-1 in ff are used
            // below: as Ik+ff=O, in each component Ik/ff*Ik = Ik/(Ik meet ff) is isomorphic to
            // O/ff, and e is sent to 1 there, so x->x*e induces the isomorphism O/ff -> Ik/ff*Ik
            // (both are 0 where ff is trivial).
            e:=Components(e);
            e:=V!< i in ind select e[Index(Knfpoly,Vnfpoly[i])] else Vnf[i] ! 1 : i in [1..#Vnf] >;
            ik:=map<V->V | x:->x*e >;
            // ik induces the isomorphism between (O1^s1 + ... + On^sn)/(f1^s1 + ... + fn^sn),
            // and (O1^(s1-1)+I1 + ... + On^(sn-1)+In)/(f1^(s1-1)+f1I1 + ... + fn^(sn-1)+fnIn),
            // where Ik = I1 + .... + In.
            classes_k:=[ Module(R,m, [ik(z) : z in ZBasis(M)] cat zbMffIk ) : M in classes_O];
            assert2 forall{i:i,j in [1..#classes_k]|(i eq j) eq IsIsomorphic(classes_k[i],classes_k[j])};
        end if;
        Append(~classes,classes_k);
    end for;
    classes:=&cat(classes);
    assert2 forall{i:i,j in [1..#classes]|(i eq j) eq IsIsomorphic(classes[i],classes[j])};
    return classes;
end intrinsic;

/* TESTS

    printf "### Testing IsomModules:";
    //AttachSpec("../spec");
    //AttachSpec("../specMod");
    //AttachSpec("../specMtrx");
    // the other tests for IsomModules are in dev/all_tests_AlgEtQMod.m
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    // regression test: IsomorphismClasses with UseSpecializedMethod:=false failed with "Assertion
    // failed" when the element e given by the CRT (e in Ik, e-1 in the conductor) is a
    // zero-divisor, as it can be when R is maximal at some component of K.
    // R=O maximal in Q(sqrt(-5)) and V=K^2: e=0. The O-lattices in V are classified by their
    // Steinitz classes: one class for each element of Pic(O), which has order 2.
    K1:=NumberField(x^2+5);
    K:=EtaleAlgebra([K1]);
    V:=EtaleAlgebra([K1,K1]);
    m:=NaturalAction(K,V);
    O:=MaximalOrder(K);
    classes:=IsomorphismClasses(O,m : UseSpecializedMethod:=false);
    PO,pO:=PicardGroup(O);
    assert #classes eq #PO;
    assert { SteinitzClass(M)@@pO : M in classes } eq Set(PO);
    // pairwise non-isomorphic, by the specialized method (O is Bass and V=K^2)
    assert forall{ i : i,j in [1..#classes] | (i eq j) eq IsIsomorphic(classes[i],classes[j]) };
    printf ".";
    // the same with the general method of IsIsomorphic, which compares the matrices of the
    // multiplication by a primitive element in the Z-bases of the modules; u*M is isomorphic to M
    // for a non-zero-divisor u of V
    assert forall{ i : i,j in [1..#classes] | (i eq j) eq IsIsomorphic(classes[i],classes[j] : UseSpecializedMethod:=false) };
    for M in classes do
        repeat u:=Random(V,3); until not IsZeroDivisor(u);
        assert IsIsomorphic(M,Module(O,m,[ u*z : z in ZBasis(M) ]) : UseSpecializedMethod:=false);
    end for;
    printf ".";
    // R = O1 x Z[sqrt(-3)] in K = Q(sqrt(-5)) x Q(sqrt(-3)) and V=K: e=<0,-4*sqrt(-3)-1>, while
    // the conductor is not trivial in the second component. The classes are the ones of the
    // fractional R-ideals, i.e. the ICM.
    K:=EtaleAlgebra([K1,NumberField(x^2+3)]);
    m:=NaturalAction(K,K);
    R:=ProductOfEquationOrders(K);
    classes:=IsomorphismClasses(R,m : UseSpecializedMethod:=false);
    assert #classes eq #ICM(R); // 4
    // pairwise non-isomorphic, by the specialized method (fractional ideals)
    assert forall{ i : i,j in [1..#classes] | (i eq j) eq IsIsomorphic(classes[i],classes[j]) };
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

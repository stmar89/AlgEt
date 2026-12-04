/*
    WKICM_4.24: WKICM of the equation order E of A = K x K, with the same number field object K twice, for K given by
    x^4+16 (3468 classes, 1452 overorders), x^4+625 (46464 classes, 21600 overorders) and x^4+x^2+529 (96768 classes,
    36608 overorders).
    Why: the two components are the same number field object, so DefiningPolynomial(A) is not defined; x^4+16 and
    x^4+625 define Q(zeta_8) (x = 2 zeta_8, 5 zeta_8), x^4+x^2+529 a CM field. Many singular primes and large products
    of local weak classes: the gluing ("divide and patch") and the multiplicator rings of the glued classes dominate.
    Replaces WKICM_4.11 (the first case alone, about 5 s since c7ffa0a).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial of K, number of classes, number of overorders>
data:=[ <x^4+16, 3468, 1452>, <x^4+625, 46464, 21600>, <x^4+x^2+529, 96768, 36608> ];
t:=0;
for d in data do
    f,nwk,noo:=Explode(d);
    K:=NumberField(f);
    A:=EtaleAlgebra([K,K]);
    E:=EquationOrder(A);
    t0:=Cputime();
        wk:=WKICM(E);
    t+:=Cputime(t0);
    assert #wk eq nwk;
    assert #OverOrders(E) eq noo;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

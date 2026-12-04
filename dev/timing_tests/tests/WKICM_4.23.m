/*
    WKICM_4.23: WKICM of the equation orders of (x^4+16)(x^4+625) (23936 classes, 10560 overorders) and of
    (x^4+81)(x^4+625) (133056 classes, 65520 overorders).
    Why: products of two copies of Q(zeta_8), given by different polynomials (x = 2 zeta_8, 3 zeta_8, 5 zeta_8), so the
    components are different number field objects; [O:E] = 2^6 3^4 5^6 7^4 29^4 with 8 singular primes, and
    2^20 3^6 5^6 17^4 with 7. Many singular primes, each with a small local lattice, and a big product: the gluing of
    the local weak classes ("divide and patch") and the multiplicator rings of the glued classes dominate.
    Replaces WKICM_4.8 (the equation order of (x^4+16)(x^4+81), 4896 classes, about 7 s since c7ffa0a).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
data:=[ <(x^4+16)*(x^4+625), 23936, 10560>, <(x^4+81)*(x^4+625), 133056, 65520> ];
t:=0;
for d in data do
    f,nwk,noo:=Explode(d);
    A:=EtaleAlgebra(f);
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

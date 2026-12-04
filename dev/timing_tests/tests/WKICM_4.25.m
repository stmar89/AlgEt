/*
    WKICM_4.25: WKICM of S = Z + pO for primes p that split completely in a quartic cyclotomic field: p = 11, 31, 41 in
    Q(zeta_5) (35, 55, 65 classes), p = 17, 41 in Q(zeta_8) (41, 65 classes), p = 13, 37 in Q(zeta_12) (37, 61
    classes); 15 overorders each.
    Why: the unique singular prime P = pO has S/P = F_p while (P:P)/P = O/pO = F_p^4, [O:S] = p^3 and S has
    Cohen-Macaulay type 3 = n-1. The outputs are small, but the general branch of WKICM_bar enumerates subspaces of
    F_p-vector spaces and their orbits under (O/pO)^*: the cost grows quickly with p (p = 61 in Q(zeta_5) takes
    several minutes).
    Replaces WKICM_4.9 (p = 11 in Q(zeta_5) alone, about 0.5 s since cc447b8).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial, p, number of classes>
data:=[ <x^4+x^3+x^2+x+1, 11, 35>, <x^4+x^3+x^2+x+1, 31, 55>, <x^4+x^3+x^2+x+1, 41, 65>, <x^4+1, 17, 41>,
        <x^4+1, 41, 65>, <x^4-x^2+1, 13, 37>, <x^4-x^2+1, 37, 61> ];
t:=0;
for d in data do
    f,p,nwk:=Explode(d);
    A:=EtaleAlgebra(f);
    O:=MaximalOrder(A);
    S:=Order([One(A)] cat [p*z : z in ZBasis(O)]);
    t0:=Cputime();
        wk:=WKICM(S);
    t+:=Cputime(t0);
    assert #wk eq nwk;
    assert #OverOrders(S) eq 15;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

/*
    WKICM_4.26: WKICM of S = Z + pO in four algebras where O/pO is far from a field: Z + 2O in Q(zeta_8) x (the real
    cyclic cubic field of conductor 9) (555 classes), in Q(zeta_16) (3536 classes) and in Q(zeta_8) x Q(zeta_12)
    (4857 classes), and Z + 3O in (the real cyclic cubic field of conductor 9) x Q(zeta_5) (2960 classes).
    Why: S has a unique singular prime P = pO with S/P = F_p, (P:P)/P = O/pO of dimension n over F_p, and
    Cohen-Macaulay type n-1; the classes are found by the general branch of WKICM_bar, through large enumerations of
    subspaces over F_2 (dimension 7 and 8: 2 is ramified or inert in the components) and over F_3. CM fields and a
    totally real field, one or two components.
    Replaces WKICM_4.10 (the first case alone, about 1.4 s since c7ffa0a).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial, p, number of classes, number of overorders>
data:=[ <(x^4+1)*(x^3-3*x+1), 2, 555, 18>, <x^8+1, 2, 3536, 110>, <(x^4+1)*(x^4-x^2+1), 2, 4857, 120>,
        <(x^3-3*x+1)*(x^4+x^3+x^2+x+1), 3, 2960, 12> ];
t:=0;
for d in data do
    f,p,nwk,noo:=Explode(d);
    A:=EtaleAlgebra(f);
    O:=MaximalOrder(A);
    S:=Order([One(A)] cat [p*z : z in ZBasis(O)]);
    t0:=Cputime();
        wk:=WKICM(S);
    t+:=Cputime(t0);
    assert #wk eq nwk;
    assert #OverOrders(S) eq noo;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

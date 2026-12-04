/*
    OverOrders_3.18: OverOrders of S = Z + pO for 13 algebras where O/pO is far from a field: 10002 overorders in total.
    Why: S has a unique singular prime P = pO, with S/P = F_p and (P:P)/P = O/pO of dimension n, so S has
    Cohen-Macaulay type n-1, the maximum possible, and its local lattice of overorders is deep. The algebras: the 7 of
    OverOrders_3.13 (Q(2^(1/9)), the product of Q(i), Q(sqrt(-2)), Q(sqrt(-5)), Q(sqrt(-7)), Q(zeta_32)^+,
    Q(zeta_17)^+, Q((-3)^(1/6)), Q(zeta_9), Q(5^(1/5))) and the bigger Q(2^(1/10)) and Q(2^(1/12)) (2 totally ramified,
    the slowest), Q(3^(1/8)) and Q(3^(1/9)) (3 totally ramified), Q(5^(1/6)), and the product of Q(i), Q(sqrt(-2)),
    Q(sqrt(-5)), Q(sqrt(-7)), Q(sqrt(-11)) (dimension 10). The enumeration of the invariant subspaces of T/P in
    MinimalOverOrdersAtPrime and the creation of the overorders are the cost.
    Replaces OverOrders_3.13 (the first 7 algebras alone, about 5 s since d100018).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial, p, number of overorders>
data:=[ <x^9-2,2,193>, <(x^2+1)*(x^2+2)*(x^2+5)*(x^2+7),2,516>, <x^8-8*x^6+20*x^4-16*x^2+2,2,110>,
        <x^8+x^7-7*x^6-6*x^5+15*x^4+10*x^3-10*x^2-4*x+1,2,16>, <x^6+3,3,42>, <x^6+x^3+1,3,42>, <x^5-5,5,15>,
        <x^10-2,2,596>, <x^12-2,2,4890>, <x^8-3,3,329>, <x^9-3,3,675>, <x^6-5,5,96>,
        <(x^2+1)*(x^2+2)*(x^2+5)*(x^2+7)*(x^2+11),2,2482> ];
t:=0;
for d in data do
    f,p,n:=Explode(d);
    A:=EtaleAlgebra(f);
    O:=MaximalOrder(A);
    S:=Order([One(A)] cat [p*z : z in ZBasis(O)]);
    t0:=Cputime();
        oo:=OverOrders(S);
    t+:=Cputime(t0);
    assert #oo eq n;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

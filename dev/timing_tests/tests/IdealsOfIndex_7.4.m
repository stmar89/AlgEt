/*
    IdealsOfIndex_7.4: IdealsOfIndex(R,N) for every N = 1..3000, for five orders R: the equation orders of
    (x^8+16)(x^8+81), (x^4+16)(x^4+81) and x^6+3x^5+99x^2+2997, and Z+60O in the cubic field of x^3-x-1 and Z+6O
    in the quartic field of x^4-x-1; 272561 ideals in total.
    Why: for N coprime to the conductor the ideals come from the products of powers of the primes above N; for the
    primes p dividing the index, from the intermediate ideals of R/p^e R, one prime power at a time. The orders have
    indices with several primes (2, 3, 5, 13 for the first, of dimension 16), a deep 3-part (the sextic: E O over its
    conductor has order 3^14), and the orders Z+mO, where every subgroup of O/mO is an ideal. The total number of
    ideals of index at most 3000 is asserted for each order.
    Replaces IdealsOfIndex_7.2 (the first order with N = 1..30, about 0.4 s since dbe773c).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial, m, number of ideals of index N for N = 1..3000>: R is the equation order if m eq 0, Z+mO otherwise
data:=[ <(x^8+16)*(x^8+81), 0, 49597>, <(x^4+16)*(x^4+81), 0, 49036>, <x^6+3*x^5+99*x^2+2997, 0, 15402>,
        <x^3-x-1, 60, 58366>, <x^4-x-1, 6, 100160> ];
t:=0;
for d in data do
    f,m,n:=Explode(d);
    A:=EtaleAlgebra(f);
    if m eq 0 then
        R:=EquationOrder(A);
    else
        O:=MaximalOrder(A);
        R:=Order([One(A)] cat [ m*z : z in ZBasis(O) ]);
    end if;
    tot:=0;
    t0:=Cputime();
        for N in [1..3000] do
            tot+:=#IdealsOfIndex(R,N);
        end for;
    t+:=Cputime(t0);
    assert tot eq n;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

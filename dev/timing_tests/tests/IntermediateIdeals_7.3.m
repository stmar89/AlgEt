/*
    IntermediateIdeals_7.3: the intermediate ideals between O and the conductor of an order R (O as an R-ideal) in
    five cases, each with the four variants of IntermediateIdeals: all of them, those with multiplicator ring R,
    those with trivial extension to O, and both conditions.
    Why: the cases cover one singular prime with a deep quotient and several singular primes, whose p-parts are
    combined:
    - the equation order E of x^6+3x^5+99x^2+2997: [EO:F] = 3^14, one singular prime above 3; 73926 ideals, 648 with
      multiplicator ring E, 2187 with trivial extension to O (the slowest case: the multiplicator-ring tests);
    - R = Z+60O in the cubic field of x^3-x-1: O/60O, with the primes 2, 3, 5 (all the subgroups of O/60O are
      R-ideals); 231168 ideals;
    - R = Z+10O in the quartic field of x^4-x-1: the primes 2 and 5; 75040 ideals;
    - R = Z+2O in the sextic field of x^6-x-1: one prime, O/2O of dimension 6 over F_2; 2825 ideals;
    - the equation order of x^4+291x^3-988x^2-1000x-1000 (the case of IntermediateIdeals_7.1): 3 singular primes
      above 2, 3, 5 with different splitting; 2736 ideals.
    The orders are built from the maximal order (EquationOrder, or Z+mO from ZBasis(O)) and the conductor, which are
    the same lattices in every version. Replaces IntermediateIdeals_7.1 (the last case alone, about 0.2 s since
    dbe773c).
*/
// Original code available at https://github.com/stmar89/AlgEt
AttachSpec(spec);
SetSeed(1);
_<x>:=PolynomialRing(Integers());
// <polynomial, m>: R is the equation order if m eq 0, Z+mO otherwise; the expected numbers of ideals of the four
// variants (all, multiplicator ring R, trivial extension, both)
data:=[ <x^6+3*x^5+99*x^2+2997, 0, [73926, 648, 2187, 648]>,
        <x^3-x-1, 60, [231168, 69888, 167805, 69888]>,
        <x^4-x-1, 10, [75040, 65520, 73854, 65520]>,
        <x^6-x-1, 2, [2825, 2772, 2824, 2772]>,
        <x^4+291*x^3-988*x^2-1000*x-1000, 0, [2736, 120, 480, 120]> ];
t:=0;
for d in data do
    f,m,ns:=Explode(d);
    A:=EtaleAlgebra(f);
    O:=MaximalOrder(A);
    R:=m eq 0 select EquationOrder(A) else Order([One(A)] cat [ m*z : z in ZBasis(O) ]);
    OR:=R!!OneIdeal(O);
    F:=Conductor(R);
    t0:=Cputime();
        n1:=IntermediateIdeals(OR,F);
        n2:=IntermediateIdeals(OR,F : PrescribedMultiplicatorRing:=true);
        n3:=IntermediateIdeals(OR,F,O);
        n4:=IntermediateIdeals(OR,F,O : PrescribedMultiplicatorRing:=true);
    t+:=Cputime(t0);
    assert [ #n1, #n2, #n3, #n4 ] eq ns;
end for;
printf "### TIMING %o %o\n",name,t;
print "### DONE";
quit;

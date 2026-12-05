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

declare verbose IdealsOfIndex, 2;

import "Lattices.m" : hnf, zb_dM;

///# Ideals with prescribed index
/// Let $I$ be a fractional ideal or an order in an étale algebra over $\mathbb{Q}$.
/// If $N$ is a positive integer, then there are finitely many fractional ideals $J$ (over the same order) such that $J \subseteq I$ and $[I:J]=N$.
/// The following intrinsics allow to compute them. The first ones are for Magma's orders and fractional ideals in number fields (types `RngOrd`, `RngOrdIdl` and `RngOrdFracIdl`), the others for orders and fractional ideals in étale algebras over $\mathbb{Q}$.
/// At the prime divisors of $N$ coprime to the conductor of the order (for example, at all of them if the order is the maximal order), one can use the unique factorization into primes to speed up the computation.

/// Given an order $O$ in a number field and a positive integer $N$, returns all the integral fractional $O$-ideals $I$ of index $[O:I]=N$.
intrinsic IdealsOfIndex(O::RngOrd, N::RngIntElt) -> SeqEnum[RngOrdIdl]
{Given an order O in a number field and a positive integer N, returns all the integral fractional O-ideals I of index [O:I]=N.}
  vprintf IdealsOfIndex,2 : "IdealsOfIndex RngOrd Int\n";
  require N gt 0 : "N must be a strictly positive integer.";
  if N eq 1 then
        return [1*O];
  end if;
  if not IsMaximal(O) then
      return [ J : J in IdealsUpTo(N, O) | Norm(J) eq N ];
  end if;
  // O is a Dedekind domain: an ideal of norm N is the product over the p^e exactly dividing N of an
  // ideal of norm p^e, which is a product of powers P^a of the primes above p, with the sum of the
  // a*f(P) equal to e. No enumeration of all the ideals of norm up to N.
  result:=[ 1*O ];
  for pe in Factorization(N) do
      p,e:=Explode(pe);
      sols:=[ <1*O,0> ]; // <a product of powers of the primes above p seen so far, its exponent of
                         // p>
      for Pr in Decomposition(O,p) do
          P:=Pr[1];
          f:=InertiaDegree(P);
          new:=[];
          for s in sols do
              J,n:=Explode(s);
              while n le e do
                  Append(~new,<J,n>);
                  J:=J*P;
                  n+:=f;
              end while;
          end for;
          sols:=new;
      end for;
      result:=[ I*s[1] : s in sols, I in result | s[2] eq e ];
  end for;
  assert2 forall{ J : J in result | Norm(J) eq N };
  return result;
end intrinsic;

/// Given a fractional $O$-ideal $I$ in a number field and a positive integer $N$, with $N$ coprime with the conductor, returns all the fractional $O$-ideals $J$ contained in $I$ with index $[I:J]=N$.
intrinsic IdealsOfIndex(I::RngOrdIdl, N::RngIntElt) -> SeqEnum[RngOrdIdl]
{Given a fractional O-ideal I in a number field and a positive integer N, with N coprime with the conductor, returns all the fractional O-ideals J contained in I with index [I:J]=N.}
    vprintf IdealsOfIndex,2 : "IdealsOfIndex RngOrdIdl\n";
    require N gt 0 : "N must be a strictly positive integer.";
    if N eq 1 then
        return [I];
    end if;
    O := Order(I);
    OK := MaximalOrder(NumberField(O));
    index_OK_O := Index(OK, O);
    require GCD(index_OK_O, N) eq 1 : "N must be coprime to the conductor of Order(I).";
    Js := IdealsOfIndex(OK, N);
    // the conductor is needed only for the check
    if GetAssertions() ge 2 then
        ff:=OK !! Conductor(O);
        assert2 forall{J : J in Js | J+ff eq 1*OK};
    end if;
    result := [];
    for J in Js do
            // OK/J=O/(J meet O)=I/K, where the second isomorphism holds because (J meet O) is
            // invertible in O, since it is coprime with ff.
            K := (O meet J) * I;
            Append(~result, K);
    end for;
    return result;
end intrinsic;

///ditto
intrinsic IdealsOfIndex(I::RngOrdFracIdl, N::RngIntElt) -> SeqEnum[RngOrdFracIdl]
{ " } // "
    vprintf IdealsOfIndex,2 : "IdealsOfIndex RngOrdFracIdl\n";
    require N gt 0 : "N must be a strictly positive integer.";
    if N eq 1 then
        return [I];
    end if;
    d := Denominator(I);
    dI := Order(I)!!(d*I);
    // coprimality with the conductor is tested here
    Js := IdealsOfIndex(dI, N);
    return [J/d : J in Js];
end intrinsic;

ideals_of_index_prime_power:=function(S,pp,e)
// Given an order S, the primes pp of S above a rational prime p, all invertible, and a positive
// integer e, returns the integral ideals of S of index p^e: the products of the powers P^a, for P
// in pp, with the sum of the a*f(P) equal to e, where [S:P] = p^f(P) (see IdealsOfIndex). Each one
// is formed once, from the powers of the primes: no product is computed for the exponents that do
// not reach e.
    fs:=[ InertiaDegree(P) : P in pp ];
    // the exponent vectors [a_1,...], prime by prime, with the partial sum of the a_k*f_k
    exps:=[ <[ Integers() | ],0> ];
    for f in fs do
        new:=[];
        for v in exps do
            for a in [0..(e-v[2]) div f] do
                Append(~new,<v[1] cat [a],v[2]+a*f>);
            end for;
        end for;
        exps:=new;
    end for;
    exps:=[ v[1] : v in exps | v[2] eq e ];
    if #exps eq 0 then // e.g. p is inert in S and e = 1: no ideal of index p
        return [];
    end if;
    // pows[k][a] = pp[k]^a, up to the largest exponent needed, by repeated products ('^' of an
    // invertible ideal can recurse at assertion level 2, see factorizationMaximalOrder)
    pows:=[];
    for k in [1..#pp] do
        pk:=[ pp[k] ];
        for a in [2..Max([ v[k] : v in exps ])] do
            Append(~pk,pk[a-1]*pp[k]);
        end for;
        Append(~pows,pk);
    end for;
    // at least one exponent is positive, since e ge 1
    return [ &*[ pows[k][v[k]] : k in [1..#pp] | v[k] gt 0 ] : v in exps ];
end function;

meets_coprime_indices:=function(S,Jss,Ns)
// Given k ge 2 non-empty sequences Jss[i] of fractional S-ideals and pairwise coprime positive
// integers Ns[i] such that Ns[i]*I c J c I for every J in Jss[i], for some fractional S-ideal I,
// returns the meets J_1 meet ... meet J_k, one for each tuple with J_i in Jss[i].
// For two of them, with indices N1 and N2: since N1*J2 c N1*I c J1 and N2*J1 c N2*I c J2, the
// lattice N2*J1 + N1*J2 is contained in J1 meet J2; conversely, if u*N1 + v*N2 = 1, every x in J1
// meet J2 is u*N1*x + v*N2*x, which is in N1*J2 + N2*J1. So J1 meet J2 is the Z-span of
// N2*ZBasis(J1) and N1*ZBasis(J2): one HNF of 2*dim rows, from the integer matrices of the Z-bases,
// computed once for each ideal. This is faster than J1 meet J2 (which also needs an HNF of a
// 2*dim x 2*dim matrix, but from the ideals), than the products J1*Q (J2 = I*Q), and than
// N2*J1 + N1*J2 with '+'.
// For more of them, step by step: if L is the meet of one ideal of each of some of the sequences,
// and M the product of their Ns[i], then M*I c L c I, so L meet J = Ns[j]*L + M*J for J in another
// sequence Jss[j] (M and Ns[j] are coprime). The L are kept as HNF matrices: only the final meets
// become ideals, since the next step needs only the matrix of an L (the HNF of the rows of n*L and
// m*J), and creating an ideal costs a hash and the attributes of a new object (see ideal_from_hnf).
// The sequences are taken by increasing length, so that the earlier steps, whose meets are all met
// again, are the shortest.
// The output has the HNF basis as Z-basis and generators, as the ideals of
// _IntermediateIdealsOfIndex.
    assert #Jss ge 2 and #Jss eq #Ns and forall{ Js : Js in Jss | #Js gt 0 };
    dMs:=function(Js)
    // the <d,M> of the Z-bases of the J in Js (see zb_dM)
        out:=[];
        for J in Js do
            d,M:=zb_dM(J); // it computes ZBasis(J), if needed
            Append(~out,<d,M>);
        end for;
        return out;
    end function;
    lens:=[ #Js : Js in Jss ];
    ord:=[ 1..#Jss ];
    ParallelSort(~lens,~ord);
    Ls:=dMs(Jss[ord[1]]); // the L, as <d,H>: the lattice of L is spanned by the rows of (1/d)*H
    m:=Ns[ord[1]];
    for i in ord[2..#ord] do
        n:=Ns[i];
        new:=[];
        for t2 in dMs(Jss[i]) do
            for t1 in Ls do
                d:=LCM(t1[1],t2[1]);
                Append(~new,<d,hnf(VerticalJoin((n*(d div t1[1]))*t1[2],(m*(d div t2[1]))*t2[2]))>);
            end for;
        end for;
        Ls:=new;
        m*:=n;
    end for;
    return [ Universe(Jss[1]) | Ideal(S,t[2],t[1] : ZSpan, HNF) : t in Ls ];
end function;

/// Given a fractional $O$-ideal $I$ and a positive integer $N$, returns all the fractional $O$-ideals $J$ satisfying $J \subseteq I$ and $[I:J]=N$. Write $N=N_1N_2$, where $N_2$ is the product of the prime powers $p^e$ exactly dividing $N$ such that the primes of $O$ above $p$ are invertible, that is, the largest divisor of $N$ coprime to the conductor of $O$. The ideals of index $N_2$ in $I$ are the products of $I$ and of the powers of these primes, which is very fast. For each prime power $p^e$ exactly dividing $N_1$, the ideals of index $p^e$ in $I$ are computed with a slower algorithm, which enumerates the intermediate ideals between $p^eI$ and $I$. The ideals $J$ are the intersections of one ideal of index $N_2$ and one ideal of index $p^e$ for each $p^e$ exactly dividing $N_1$. So the intrinsic is very fast if $N$ is coprime to the conductor of $O$, and otherwise the slower algorithm is used only for the prime powers exactly dividing $N_1$, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole $N$, on the intermediate ideals between $NI$ and $I$, by setting the parameter `Method:="Slow"`.
intrinsic IdealsOfIndex(I::AlgEtQIdl, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]
{Given a fractional O-ideal I and a positive integer N, returns all the fractional O-ideals J satisfying J subseteq I and [I:J]=N. Write N=N1*N2, where N2 is the product of the prime powers p^e exactly dividing N such that the primes of O above p are invertible, that is, the largest divisor of N coprime to the conductor of O. The ideals of index N2 in I are the products of I and of the powers of these primes, which is very fast. For each prime power p^e exactly dividing N1, the ideals of index p^e in I are computed with a slower algorithm, which enumerates the intermediate ideals between p^e*I and I. The ideals J are the intersections of one ideal of index N2 and one ideal of index p^e for each p^e exactly dividing N1. So the intrinsic is very fast if N is coprime to the conductor of O, and otherwise the slower algorithm is used only for the prime powers exactly dividing N1, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole N, on the intermediate ideals between N*I and I, by setting the parameter Method:="Slow".}
    require Method in {"Default","Slow"} : "The method must be \"Default\" or \"Slow\".";
    require N gt 0 : "N must be a strictly positive integer.";
    if N eq 1 then
        return [I];
    end if;
    S:=Order(I);
    if Method eq "Default" then
        // Let J c I with [I:J] = N. Then N*I c J, so J is determined by its localizations J_P at
        // the primes P of S above the prime divisors p of N, and J_Q = I_Q at every other prime Q.
        // If such a P is invertible, then the local ring S_P is a discrete valuation ring with
        // maximal ideal P_P, so I_P is principal (also when I is not invertible, or when (I:I) ne
        // S: this happens only at the other primes) and J_P = I_P*P_P^a for an a ge 0, with
        // [I_P:J_P] = [S:P]^a. So, if the primes of S above every p | N are invertible (that is, N
        // is coprime to the conductor of S), the ideals J are exactly the products I*Q, for the
        // integral ideals Q = P_1^a_1*...*P_k^a_k of S of index N, each one once. The primes come
        // from the F_p-algebras S/pS (see PrimesAboveRationalPrime): the maximal order is not
        // computed.
        // In general, let N = N_1*...*N_k with pairwise coprime N_i gt 1. The ideals J of index N
        // correspond one-to-one to the tuples (J_1,...,J_k) of ideals of index N_i in I, by J_i =
        // J + N_i*I and J = J_1 meet ... meet J_k: the S-module I/J of order N is the direct sum
        // of its parts of order N_i, and (J + N_i*I)/J = N_i*(I/J) is the sum of the parts other
        // than the i-th, so [I:J_i] = N_i; conversely, J_i + (the meet of the J_j with j ne i)
        // contains N_i*I + (N/N_i)*I = I, so I/(J_1 meet ... meet J_k) = I/J_1 x ... x I/J_k has
        // order N (see meets_coprime_indices). The N_i used here are N2, the product of the p^e
        // exactly dividing N such that the primes of S above p are invertible (the largest divisor
        // of N coprime to the conductor of S), whose ideals are the products I*Q above, and the
        // other p^e exactly dividing N, whose ideals come from the slow method below, on I/p^e*I,
        // one p at a time. On I/N*I, the slow method would visit the intermediate ideals of every
        // index dividing N, that is, the meets of all the tuples of intermediate ideals of index
        // dividing the p^e: the product of their numbers instead of the sum.
        // The primes above every p | N are computed, also when N2 turns out to be 1. In a fresh
        // order this draws random numbers, and the order of the output of the slow method depends
        // on the random state (e.g. N = 6 in the equation order of (x^8+16)*(x^8+81) after
        // SetSeed(1) or SetSeed(2)): the same ideals, possibly in another order than in a call
        // where these primes are already known.
        fac:=Factorization(N);
        fast:=[]; // the <e,pp> for the p^e exactly dividing N, such that the primes pp of S above
                  // p are invertible
        N2:=1;
        slow:=[]; // the other p^e exactly dividing N
        for pe in fac do
            pp:=PrimesAboveRationalPrime(S,pe[1]);
            if forall{ P : P in pp | IsInvertible(P) } then
                Append(~fast,<pe[2],pp>);
                N2*:=pe[1]^pe[2];
            else
                Append(~slow,pe[1]^pe[2]);
            end if;
        end for;
        Jss:=[]; // the sequences of the ideals of index Ns[i] in I
        Ns:=[];
        if N2 gt 1 then
            // the integral ideals of S of index N2, the products of those of index p^e for the p^e
            // in fast (the primes above different p are distinct)
            Qs:=[ OneIdeal(S) ];
            for t in fast do
                Qps:=ideals_of_index_prime_power(S,t[2],t[1]);
                Qs:=[ Q*Qp : Qp in Qps, Q in Qs ];
            end for;
            Append(~Jss,[ Universe([ I ]) | I*Q : Q in Qs ]);
            Append(~Ns,N2);
        end if;
        for q in slow do
            // if there is no ideal of index Ns[i] (e.g. if an inert p divides N exactly once),
            // there is none of index N: the remaining slow calls are skipped
            if #Jss gt 0 and #Jss[#Jss] eq 0 then
                break;
            end if;
            vprintf IdealsOfIndex,2 : "Slow version for the index %o\n",q;
            Append(~Jss,[ J : J in _IntermediateIdealsOfIndex(I,q*I,q) ]); // convert to SeqEnum
            Append(~Ns,q);
        end for;
        if #Jss[#Jss] eq 0 then
            result:=[ Universe([ I ]) | ];
        elif #Jss eq 1 then
            result:=Jss[1];
        else
            result:=meets_coprime_indices(S,Jss,Ns);
        end if;
        assert2 forall{ J : J in result | J subset I and Index(I,J) eq N };
        return result;
    end if;
    vprintf IdealsOfIndex,2 : "Slow version\n";
    result:=[ K : K in _IntermediateIdealsOfIndex(I,N*I,N)]; // convert to SeqEnum
    return result;
end intrinsic;

/// Given an order $O$ and a positive integer $N$, returns all the $O$-ideals $J$ with index $[O:J]=N$. Write $N=N_1N_2$, where $N_2$ is the product of the prime powers $p^e$ exactly dividing $N$ such that the primes of $O$ above $p$ are invertible, that is, the largest divisor of $N$ coprime to the conductor of $O$. The ideals of index $N_2$ are the products of powers of these primes, which is very fast. For each prime power $p^e$ exactly dividing $N_1$, the ideals of index $p^e$ are computed with a slower algorithm, which enumerates the intermediate ideals between $p^eO$ and $O$. The ideals $J$ are the intersections of one ideal of index $N_2$ and one ideal of index $p^e$ for each $p^e$ exactly dividing $N_1$. So the intrinsic is very fast if $N$ is coprime to the conductor of $O$, and otherwise the slower algorithm is used only for the prime powers exactly dividing $N_1$, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole $N$, on the intermediate ideals between $NO$ and $O$, by setting the parameter `Method:="Slow"`.
intrinsic IdealsOfIndex(O::AlgEtQOrd, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]
{Given an order O and a positive integer N, returns all the O-ideals J with index [O:J]=N. Write N=N1*N2, where N2 is the product of the prime powers p^e exactly dividing N such that the primes of O above p are invertible, that is, the largest divisor of N coprime to the conductor of O. The ideals of index N2 are the products of powers of these primes, which is very fast. For each prime power p^e exactly dividing N1, the ideals of index p^e are computed with a slower algorithm, which enumerates the intermediate ideals between p^e*O and O. The ideals J are the intersections of one ideal of index N2 and one ideal of index p^e for each p^e exactly dividing N1. So the intrinsic is very fast if N is coprime to the conductor of O, and otherwise the slower algorithm is used only for the prime powers exactly dividing N1, one at a time. The maximal order is not computed. One can force the slower algorithm for the whole N, on the intermediate ideals between N*O and O, by setting the parameter Method:="Slow".}
    return IdealsOfIndex(OneIdeal(O),N : Method:=Method);
end intrinsic;

/* TESTS

    printf "### Testing IdealsOfIndex:";
    //AttachSpec("../spec");
    SetVerbose("IdealsOfIndex",1);
    SetAssertions(2);

    _<x>:=PolynomialRing(Integers());
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f);
    E:=EquationOrder(A);
    O:=MaximalOrder(A);
    ind:=Index(O,E);
    for N in [1..15] do
        printf ".";
        // test with maximal order
        assert Seqset(IdealsOfIndex(O,N)) eq Seqset(IdealsOfIndex(O,N : Method:="Slow"));

        //test with equation order
        if IsCoprime(N,ind) then
            assert Seqset(IdealsOfIndex(E,N)) eq Seqset(IdealsOfIndex(E,N : Method:="Slow"));
        else
            _:=IdealsOfIndex(E,N);
        end if;
    end for;
    // the fast method is valid only if N is coprime to the conductor of Order(I), not only to the
    // one of (I:I)
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra(x^2+1); O:=MaximalOrder(A); i:=PrimitiveElement(A); E:=Order([2*i]);
    I:=RestrictToSuborder(OneIdeal(O),E);
    assert #IdealsOfIndex(I,2) eq 3 and #IdealsOfIndex(I,2 : Method:="Slow") eq 3;
    printf ".";
    // If N is coprime to the conductor of S = Order(I), the ideals are built from the primes of S
    // above the prime divisors of N, for every order (not only for the products of orders), also
    // when I is not invertible or (I:I) ne S, without the maximal order: the same ideals as the
    // slow method. Also the N not coprime to the conductor (e.g. 10 = 2*5 in Z[2i]), whose part at
    // the singular primes takes the slow method, and N with no ideals (e.g. 6 = 2*3 in Z[2i], with
    // ideals of index 2 but none of index 3).
    same_as_slow:=function(I,N)
        ids:=IdealsOfIndex(I,N);
        slow:=IdealsOfIndex(I,N : Method:="Slow");
        return #ids eq #slow and Seqset(ids) eq Seqset(slow) and forall{ J : J in ids | Order(J) eq Order(I) };
    end function;
    Ns:=[1..15] cat [21,25,35,49,65,77,91,143];
    // Z[2i] (conductor 2), I = Z[i] not invertible
    for N in Ns do
        assert same_as_slow(I,N);
    end for;
    assert #IdealsOfIndex(OneIdeal(O),3) eq 0; // 3 is inert in Z[i]
    printf ".";
    // equation orders: of a number field, and of products of number fields which are not products
    // of orders; I = E, and I = a singular prime of E (not invertible)
    for f in [x^3-12, (x^2+1)*(x^2+3), (x^2+5)*(x^2+20)] do
        A:=EtaleAlgebra(f); E:=EquationOrder(A);
        P:=[ P : P in PrimesAbove(30*OneIdeal(E)) | not IsInvertible(P) ][1];
        for N in Ns do
            assert same_as_slow(OneIdeal(E),N) and same_as_slow(P,N);
        end for;
        printf ".";
    end for;
    // a fresh algebra: N coprime to [O:E], with several prime factors and several primes above
    // them, N = 14, 21 with the parts 2 and 3 at singular primes, N = 6, 12 with two singular
    // prime factors, N = 102 = 2*3*17 with two singular prime factors and a part at invertible
    // primes, and N = 3750 = 2*3*5^4 with three singular prime factors (the primes above 5 have
    // index 5^4); the maximal order is not computed
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f); E:=EquationOrder(A);
    P:=[ P : P in PrimesAboveRationalPrime(E,2) | not IsInvertible(P) ][1];
    Ns:=[7,17,49,77,289,14,21,6,12,102,3750];
    ids:=[ IdealsOfIndex(OneIdeal(E),N) : N in Ns ] cat [ IdealsOfIndex(P,N) : N in Ns ];
    assert not assigned A`MaximalOrder;
    for N in Ns do
        assert same_as_slow(OneIdeal(E),N) and same_as_slow(P,N);
    end for;
    printf ".";
    // the ideals of a maximal order of RngOrd type are built from the primes above the prime
    // divisors of N: the same as the enumeration of all the ideals of norm up to N
    for f in [x^2+5, x^3-2, x^4-x^3+2*x+7] do
        O:=MaximalOrder(NumberField(f));
        for N in [1..60] cat [360] do
            assert Set(IdealsOfIndex(O,N)) eq { J : J in IdealsUpTo(N,O) | Norm(J) eq N };
        end for;
    end for;
    printf ".";
    // an order of a number field (RngOrdIdl and RngOrdFracIdl), N coprime to the conductor: the
    // ideals come from those of the maximal order, as many as for the equation order of the étale
    // algebra
    K:=NumberField(x^2+45); O:=EquationOrder(K); // [OK:O] = 3
    E:=EquationOrder(EtaleAlgebra(x^2+45));
    for N in [2,4,7,14,49] do
        Js:=IdealsOfIndex(1*O,N);
        assert #Js eq #IdealsOfIndex(E,N) and forall{ J : J in Js | Norm(J) eq N };
        assert #IdealsOfIndex((1/2)*(1*O),N) eq #Js;
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/
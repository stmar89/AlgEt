/////////////////////////////////////////////////////
// Copyright 2025.
// Stefano Marseglia, stefano.marseglia89@gmail.com
// https://stmar89.github.io/index.html
//
// Distributed under the terms of the CC-BY 4.0 licence.
// https://creativecommons.org/licenses/by/4.0/
/////////////////////////////////////////////////////



freeze;

declare verbose IdealsOfIndex, 2;

///# Ideals with prescribed index
/// Let $I$ be a fractional ideal or an order in an étale algebra over $\mathbb{Q}$.
/// If $N$ is a positive integer, then there are finitely many fractional ideals $J$ (over the same order) such that $J \subseteq I$ and $[I:J]=N$.
/// The following intrinsics allow to compute them.
/// If $N$ is coprime to the conductor of the order (for example, if the order is the maximal order), one can use the unique factorization into primes to speed up the computation.

/// Given an order $O$ in a number field and a positive integer $N$, returns all the integral fractional $O$-ideals $I$ of index $[O:I]=N$.
intrinsic IdealsOfIndex(O::RngOrd, N::RngIntElt) -> SeqEnum[RngOrdIdl]
{Given an order O in a number field and a positive integer N, returns all the integral fractional O-ideals I of index [O:I]=N.}
  vprintf IdealsOfIndex,2 : "IdealsOfIndex RngOrd Int\n";
  require N gt 0 : "N must be a strictly positive integer";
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
    require N gt 0 : "N must be a strictly positive integer";
    if N eq 1 then
        return [I];
    end if;
    O := Order(I);
    OK := MaximalOrder(NumberField(O));
    index_OK_O := Index(OK, O);
    require N gt 0 and GCD(index_OK_O, N) eq 1 : "N is not coprime with the conductor of Order(I)";
    Js := IdealsOfIndex(OK, N);
    ff:=OK !! Conductor(O);
    assert2 forall{J : J in Js | J+ff eq 1*OK};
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
    require N gt 0 : "N must be a strictly positive integer";
    if N eq 1 then
        return [I];
    end if;
    d := Denominator(I);
    dI := Order(I)!!(d*I);
    // coprimlity with the conductor is tested here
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

/// Given a fractional $O$-ideal $I$ and a positive integer $N$, returns all the fractional $O$-ideals $J$ satisfying $J \subseteq I$ and $[I:J]=N$. The intrinsic is very fast if $N$ is coprime to the conductor of $O$, that is, if the primes of $O$ above the prime divisors of $N$ are invertible: then the ideals $J$ are the products of $I$ and of the powers of these primes with index $N$ in $I$, and the maximal order is not computed. If this condition is not satisfied, a slower algorithm is used. One can force the slow algorithm by setting the parameter `Method:="Slow"`.
intrinsic IdealsOfIndex(I::AlgEtQIdl, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]
{Given a fractional O-ideal I and a positive integer N, returns all the fractional O-ideals J satisfying J subseteq I and [I:J]=N. The intrinsic is very fast if N is coprime to the conductor of O, that is, if the primes of O above the prime divisors of N are invertible: then the ideals J are the products of I and of the powers of these primes with index N in I, and the maximal order is not computed. If this condition is not satisfied, a slower algorithm is used. One can force the slow algorithm by setting the parameter Method:="Slow".}
    require Method in {"Default","Slow"} : "The method is not recognized. It should be either Default or Slow";
    require N gt 0 : "N must be a strictly positive integer";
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
        // computed. Otherwise, the slow path below is used.
        fac:=Factorization(N);
        primes:=[]; // primes[i]: the primes of S above fac[i][1]
        for pe in fac do
            pp:=PrimesAboveRationalPrime(S,pe[1]);
            if exists{ P : P in pp | not IsInvertible(P) } then
                break;
            end if;
            Append(~primes,pp);
        end for;
        if #primes eq #fac then
            // the integral ideals of S of index N, the products of those of index p^e for the p^e
            // exactly dividing N (the primes above different p are distinct)
            Qs:=[ OneIdeal(S) ];
            for i in [1..#fac] do
                Qps:=ideals_of_index_prime_power(S,primes[i],fac[i][2]);
                Qs:=[ Q*Qp : Qp in Qps, Q in Qs ];
            end for;
            result:=[ Universe([ I ]) | I*Q : Q in Qs ];
            assert2 forall{ J : J in result | J subset I and Index(I,J) eq N };
            return result;
        end if;
    end if;
    vprintf IdealsOfIndex,2 : "Slow version\n";
    result:=[ K : K in _IntermediateIdealsOfIndex(I,N*I,N)]; // convert to SeqEnum
    return result;
end intrinsic;

/// Given an order $O$ and a positive integer $N$, returns all the $O$-ideals $J$ with index $[O:J]=N$. The intrinsic is very fast if $N$ is coprime to the conductor of $O$, that is, if the primes of $O$ above the prime divisors of $N$ are invertible: then the ideals $J$ are the products of powers of these primes with index $N$, and the maximal order is not computed. If this condition is not satisfied, a slower algorithm is used. One can force the slow algorithm by setting the parameter `Method:="Slow"`.
intrinsic IdealsOfIndex(O::AlgEtQOrd, N::RngIntElt : Method := "Default") -> SeqEnum[AlgEtQIdl]
{Given an order O and a positive integer N, returns all the O-ideals J with index [O:J]=N. The intrinsic is very fast if N is coprime to the conductor of O, that is, if the primes of O above the prime divisors of N are invertible: then the ideals J are the products of powers of these primes with index N, and the maximal order is not computed. If this condition is not satisfied, a slower algorithm is used. One can force the slow algorithm by setting the parameter Method:="Slow".}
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
    I:=E!!OneIdeal(O);
    assert #IdealsOfIndex(I,2) eq 3 and #IdealsOfIndex(I,2 : Method:="Slow") eq 3;
    printf ".";
    // If N is coprime to the conductor of S = Order(I), the ideals are built from the primes of S
    // above the prime divisors of N, for every order (not only for the products of orders), also
    // when I is not invertible or (I:I) ne S, without the maximal order: the same ideals as the
    // slow method. Also the N not coprime to the conductor, which take the slow method, and N with
    // no ideals.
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
    // them; the maximal order is not computed
    f:=(x^8+16)*(x^8+81);
    A:=EtaleAlgebra(f); E:=EquationOrder(A);
    P:=[ P : P in PrimesAboveRationalPrime(E,2) | not IsInvertible(P) ][1];
    Ns:=[7,17,49,77,289];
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
    SetAssertions(1);
    printf " all good!";
*/
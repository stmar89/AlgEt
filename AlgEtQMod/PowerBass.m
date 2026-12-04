/* vim: set syntax=magma :*/

freeze;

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
// References cited in this file:
// [ICM] S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101
//       (2020).
// [Mod] S. Marseglia, "Modules over orders, conjugacy classes of integral matrices, and abelian
//       varieties over finite fields", Res. Number Theory 11 (2025).

declare verbose PowerBass, 1;

import "../AlgEtQ/Lattices.m" : crQZ, crZQ, Columns, hnf, MatrixAtoQ, MatrixQtoA, zb_from_dM,
                                hnf_from_hash;

/*
    Let M be an S-module in the K-algebra V.
    Assume that V is a 'pure power' of K, that is, V = K^s for some positive integer s.
    If S is a Bass order then there are elements e1,...,es of V and fractional S-ideals I1,...,Is
    such that M = I1*e1 + ... + Is*es (direct sum).

    Relabel the fractional ideals such that
    (I1:I1) c (I2:I2) c ... c (Is:Is) [ the inclusions need not be strict ].
    Set Si:=(Ii:Ii).
    Then the S-isomorphism class of M is uniquely determined by the tuple of orders (S1,...,Ss) and
    the isomorphism class of the 'Steinitz class' I1*...*Is, which is an Ss-ideal.
    This classification is due to Bass and to Borevič-Faddeev, see [Mod, Section 1.3], and it is
    stated in [ICM, Corollary 8.2(b)] for S = Z[x]/(f).

    In this file, we include functionalities to determine
    - if an S-module M has a 'Bass decomposition'
    - the Bass decomposition
    - the Steinitz class
    - the module M' in 'standard form' S1*e1+...+Ss*es where Si are overorders of S for
      i=1,..,s-1 and Ss is a fractional ideal
    - all isomorphism classes
*/


// ------------------- //
// Type AlgEtQMod
// ------------------- //

declare attributes AlgEtQMod :
                             DirectSumRep, // a sequence of pairs <J,m> where J is a fractional R
                                           // ideal and m:Algebra(R)->UniverseAlgebra, such that the
                                           // module equals J1*m1(One(R))+...+Js*ms(One(R)) where
                                           // the sum is direct. Also (Ji:Ji) subseteq (Ji+1:Ji+1)
                             SteinitzClass, // the ideal J1*J2*...*Js of the above decomposition
                             StandardDirectSumRep, // < seq,map >, where seq is a sequence of pairs
                                                   // <Si,ei> with ei an orthogonal idempotent of
                                                   // the UniverseAlgebra UA and Si is the
                                                   // multiplicator ring of Ji (from the direct sum
                                                   // decomposition) for i = 1,...,s-1 and Ss is the
                                                   // SteinitzClass. map:UA->UA sends the
                                                   // DirectSumRep into seq.
                             multiplicator_overorder; // the multiplicator ring of the module, that
                                                      // is, the biggest over-order S of R for which
                                                      // M is an S-module


// The stored outputs of is_pure_power_internal, one entry for each action map m with codomain the
// algebra: <m,true,oneKs,isom,embs,projs> or <m,false>.
declare attributes AlgEtQ : PurePowerData;

is_pure_power_compute:=function(m)
//Given a m:K->V module returns whether V is isomorphic to K^r, for some r, and, if so, also a
//sequence of elements of V which are the r distinct copies of 1_K in V and an isomorphism K^r->V,
//together with embeddings K->Kr and projections Kr->K.
    K:=Domain(m);
    V:=Codomain(m);
    dimK:=AbsoluteDimension(K);
    dimV:=AbsoluteDimension(V);
    if dimV mod dimK ne 0 then
        return false,_,_,_,_;
    end if;
    r:=dimV div dimK;
    Knf:=[ DefiningPolynomial(L) : L in Components(K) ];
    Vnf:=[ DefiningPolynomial(L) : L in Components(V) ];
    if not #Seqset(Knf) eq #Components(K) then
        error "The number fields defining K are not distinct.";
    end if;
    if not Seqset(Knf) eq Seqset(Vnf) then
        error "There is no componentwise diagonal action of K on V.";
    end if;
    ind:=[ Index(Knf,fV) : fV in Vnf]; // there is only one index in Knf for each fV since 
                                       // Knf is a product of distinct number fields
    if not forall{ i : i in [1..#Knf] | #[ j : j in ind | j eq i] eq r } then
        return false,_,_,_,_;
    end if;
    oneKs:=[];
    Kis_in_V:=[ [ j : j in [1..#Vnf] | Vnf[j] eq Knf[i] ] : i in [1..#Knf] ]; 
        // [ [all occurences of Ki ] : i in [1..#Components(K)] ];
    assert Seqset(&cat(Kis_in_V)) eq {1..#Vnf}; 
    for i in [1..r] do
        pos:=[ ii[i] : ii in Kis_in_V ];
        ith_oneK:=V!<j in pos select 1 else 0 : j in [1..#Vnf]>;
        Append(~oneKs,ith_oneK);
    end for;
    Kr,embs,projs:=DirectProduct([K:i in [1..r]]);
    imgs:=[ &+[m(projs[i](b))*oneKs[i] : i in [1..r]] : b in AbsoluteBasis(Kr) ];
    isom:=Hom(Kr,V, imgs : ComputeInverse:=true);
    assert2 forall{ b : b in AbsoluteBasis(Kr) | Inverse(isom)(isom(b)) eq b } and isom(One(Kr)) eq &+(oneKs);
    if not forall{z:z in AbsoluteBasis(K)|forall{p:p in projs|p(Inverse(isom)(m(z))) eq z}} then 
        // we test if m is the diag embedding
        return false,_,_,_,_;
    else
        return true,oneKs,isom,embs,projs;
    end if;
end function;

is_pure_power_internal:=function(m)
// As is_pure_power_compute, whose outputs (a direct product and an invertible Hom) are stored in
// V:=Codomain(m), for the map m: the modules pass their stored action map, so the same object comes
// back, and the maps are compared with IsIdentical.
    V:=Codomain(m);
    if not assigned V`PurePowerData then
        V`PurePowerData:=[* *];
    end if;
    for t in V`PurePowerData do
        if IsIdentical(t[1],m) then
            if t[2] then
                return true,t[3],t[4],t[5],t[6];
            else
                return false,_,_,_,_;
            end if;
        end if;
    end for;
    test,oneKs,isom,embs,projs:=is_pure_power_compute(m);
    if test then
        Append(~V`PurePowerData,<m,true,oneKs,isom,embs,projs>);
        return true,oneKs,isom,embs,projs;
    else
        Append(~V`PurePowerData,<m,false>);
        return false,_,_,_,_;
    end if;
end function;

// ------------------- //
// functions for equality testing.
// ------------------- //

has_same_Zspan_Q:=function(gensM,gensN)
// input: two sequence of Qvectors
// returns: whether the vectors generate the same Z-module
    M_mat:=Matrix(gensM);
    N_mat:=Matrix(gensN);
    d_M:=Denominator(M_mat);
    d_N:=Denominator(N_mat);
    if not d_M eq d_N then 
    	return false;
    else
	    M_matZ:=crQZ(d_M*M_mat); 
	    N_matZ:=crQZ(d_N*N_mat);
        return hnf(M_matZ) eq hnf(N_matZ);
    end if;
end function;

has_same_Zspan_AlgEtQ:=function(gensM,gensN)
// given generators in the Universal Algebra, we check if they generate the same Z-module
    abs:=AbsoluteBasis(Algebra(gensM[1]));
    return has_same_Zspan_Q(AbsoluteCoordinates(gensM,abs),AbsoluteCoordinates(gensN,abs));
end function;

// ------------------- //
// Multiplicator Ring
// ------------------- //

/// Given a module $M$ over an order $R$, returns the biggest overorder $S$ of $R$ such that $SM=M$, that is, the multiplicator ring of $M$.
intrinsic compute_multiplicator_overorder(M::AlgEtQMod)->AlgEtQOrd
{Given a module M over an order R, returns the biggest overorder S of R such that S*M=M, that is, the multiplicator ring of M.}
    if not assigned M`multiplicator_overorder then
        if assigned M`DirectSumRep then
            mult_rings:=[ MultiplicatorRing(J[1]) : J in M`DirectSumRep ];
            // is the smallest of the multiplicator rings
            // not an assert: the exists assigns mr, which would be skipped with SetAssertions(0)
            found:=exists(mr){ T : T in mult_rings | forall{ S : S in mult_rings | T subset S }  };
            assert found;
            assert mr in mult_rings;
            M`multiplicator_overorder:=mr;
        else
            gens:=ZBasis(M);
            _,map:=UniverseAlgebra(M);
            R:=Order(M);
            oo:=OverOrders(R);
            oo1:=[ S : S in oo | has_same_Zspan_AlgEtQ( [ g*map(s) : s in ZBasis(S) , g in gens ] cat gens , gens ) ];
            mr:=Order(&cat[ZBasis(S) : S in oo1]);
            assert mr in oo;
            M`multiplicator_overorder:=mr;
        end if;
    end if;
    return M`multiplicator_overorder;
end intrinsic;

// ------------------- //
// DirectSumRep
// ------------------- //

bass_factor:=function(gens_input,Rg,mAgs,embs,projs)
// Input: 
// - gens_input is a sequence of vectors in mAgs:Ag->Ag^s whose Zspan is an Rg-module M, where Ag is
//   the fraction field of Rg.
// - Rg : see above
// - mAgs: see above
// - embs,projs are the embeddings Ag->Ags and projections Ags->Ag
// Output: J,v,gens_M0 where 
// - J is a fractional Rg-ideal, 
// - v is an element of M c Ags
// - gens_M0 are the generators of a sub-Rg-module M0 of M 
// such that M = J*v + M0 (direct sum).

    Ag:=Algebra(Rg);
    Ags:=Algebra(gens_input[1]);
    n:=AbsoluteDimension(Ag);
    abs_Ags:=AbsoluteBasis(Ags);
    ns:=AbsoluteDimension(Ags);
    s:=ns div n;
    assert s eq #projs;

    // We search among OverOrder(Rg) for the biggest order such that TM = M.
    T:=Order(&cat [ZBasis(S):S in OverOrders(Rg)|has_same_Zspan_AlgEtQ([g*mAgs(s) :s in ZBasis(S), g in gens_input] cat gens_input,gens_input)]);

    // Let u be a unit of Ags. Write Ags = Ag*u + B where B is isomorphic to Ag^(s-1).
    // Let p_u be the projection along u defined by sending x*u+b (with x in Ag and b in B) to x.
    //
    // We need a generator u from gens such that the fractional Rg-ideal J:=p_u(M) satisfies
    // (J:J)=T. If no u in gens satisfies this property, we act with a matrix rU in GL_ns(Z) on
    // gens, so that the obtained set also has Zspan M, until we find one.
    // An element u with the property above exists in M, by a theorem of Bass.
    //
    // TODO It would be nice to find a deterministic method.
    k1:=1;
    tt:=false;
    gens_input_matrix:=MatrixAtoQ(gens_input); // matrix with Q entries
    //s0:=Rank(Matrix(gens_input));
    s0:=Rank(gens_input_matrix); // rank of M over Z
    rU:=IdentityMatrix(Rationals(),s0);
    repeat
        for k2 in [1..100] do
            gens:=MatrixQtoA(Ags,rU*gens_input_matrix);
            assert2 has_same_Zspan_AlgEtQ(gens,gens_input);
            for ui in [1..#gens] do
                u:=gens[ui];
                if not IsZeroDivisor(u) then
                    vprintf PowerBass,2: ".";
                    // We define the 'projection along u', as described above.
                    p_u:=[ projs[j](u) : j in [1..s] ]; // the projections of u onto the s
                                                        // Ag-components of Ags
                    n_u:=&+[ (p_u[j])^2 : j in [1..s] ]; // the 'Ag-norm', squared, of u
                    p_u:=Hom(Ags,Ag,[(&+[ projs[j](g)*p_u[j]:j in [1..s]])/n_u:g in abs_Ags]);
                    J:=Ideal(Rg,[ p_u(g) : g in gens ]); // J=p_u(M)
                    S:=MultiplicatorRing(J);
                    assert2 T subset S;
                    if S eq T then
                        SwapElements(~gens,1,ui); // we put u in first position
                        tt:=true;
                        break k2;
                    end if;
                end if;
            end for;
            rU:=crZQ(RandomUnimodularMatrix(s0,10^k1));
        end for;
        k1+:=1;
    until tt; //tt=true if S eq T
    
    // We got our factor J. Need to find v and M0
    Jinv:=ColonIdeal(S,ExtendToMultiplicatorRing(J)); // S is the multiplicator ring of J
    // generators of J^-1*M (not a ZBasis)
    gens_JinvM:=&cat[[ mAgs(j)*g :g in gens] : j in ZBasis(Jinv)];
    coeffsu_JinvM:=[ p_u(g) : g in gens_JinvM ]; // p_u(J^-1*M)
    assert2 Ideal(Rg,coeffsu_JinvM) eq Ideal(Rg,ZBasis(S));
    A:=MatrixAtoQ(coeffsu_JinvM);
    d_A:=Denominator(A);
    AZ:=crQZ(d_A*A); 
    assert #Rows(AZ) eq #gens_JinvM;
    // d_A*1 in the absolute basis of Ag: it is (d_A,0,...,0) only when Ag is a field, since
    // AbsoluteBasis(Ag) is the concatenation of the bases of the components
    vect:=Vector(Integers(),[ d_A*c : c in AbsoluteCoordinates(One(Ag)) ]);
    v:=DotProduct(Eltseq(Solution(AZ,vect)),gens_JinvM);

    // Define M0=J^-1*N0, where N0 is the set of elements of J^-1*M such that the projection onto u
    // is 0, that is, N0=ker(J^-1*M ->> Ag*u)
    
    mat:=MatrixAtoQ([p_u(g)*n_u : g in gens_JinvM]);
    den:=Denominator(mat);
    mat:=crQZ(den*mat); // over Z
    s,ker:=Solution(mat,Vector([0 : i in [1..NumberOfColumns(mat)]]));
    assert IsZero(s); // Zero is always a solution, s needs to be Zero. 
                      // If that is not the case I need to modify the generators of N0 accordingly.
    // N0 is generated by ker over Z.    
    if Dimension(ker) eq 0 then 
        gens_M0:=[];
    else
        gens_N0:=MatrixQtoA(Ags,crZQ(Matrix(Basis(ker)))*MatrixAtoQ(gens_JinvM));
        // M0 = J*N0
        gens_M0:=[ mAgs(j)*m : m in gens_N0 , j in ZBasis(J) ];
        // reduce the number using hnf
        mat_gensZ_M0:=MatrixAtoQ(gens_M0);
        den:=Denominator(mat_gensZ_M0);
        gens_M0:=MatrixQtoA(Ags,(1/den)*crZQ(hnf(crQZ(den*mat_gensZ_M0))));
    end if;
    vprint PowerBass : J,v,gens_M0;
    // We make J smaller, and modify v accordingly.
    J,sm:=SmallRepresentative(J);
    v:=v/mAgs(sm);
    if GetAssertions() ge 2 then // only checks
        gens_Jv:=[ mAgs(j)*v : j in ZBasis(J)];
        assert2 has_same_Zspan_AlgEtQ(gens_M0 cat gens_Jv,gens_input);
        assert #gens_M0 eq #gens - n;
        if not IsEmpty(gens_M0) then
            assert2 Rank(MatrixAtoQ(gens_M0)) eq Rank(MatrixAtoQ(gens_input))-n;
            assert2 Rank(Matrix([[p(g):p in projs]: g in gens_M0])) eq Rank(Matrix([[p(g):p in projs]: g in gens_input]))-1;
        else
            assert2 n eq Rank(MatrixAtoQ(gens_input));
            assert2 1 eq Rank(Matrix([[p(g):p in projs]: g in gens_input]));
        end if;
    end if;    
    return J,v,gens_M0;
end function;

/// Given an $R$-module $M$ in $V=K^s$, where $K$ is the algebra of $R$, returns a sequence of pairs $\langle J_i,v_i\rangle$, where $J_i$ is a fractional $R$-ideal and $v_i:K\to V$, such that $M = J_1v_1(1)\oplus\cdots\oplus J_sv_s(1)$. Also $(J_i:J_i)\subseteq(J_{i+1}:J_{i+1})$. The order $R$ must be Bass when $s>1$.
intrinsic DirectSumRepresentation(M::AlgEtQMod)->SeqEnum[Tup]
{Given an R-module M in V=K^s, where K is the algebra of R, returns a sequence of pairs <J,v> where J is a fractional R-ideal and v:K->V, such that M = J1*v1(1)+...+Js*vs(1), where the sum is direct. Also (Ji:Ji) subseteq (Ji+1:Ji+1). The order R must be Bass when s>1.}
    if not assigned M`DirectSumRep then    
        UA,mR:=UniverseAlgebra(M);
        Rg:=Order(M);
        // AGstoUA:Ags^s->UA isomorphism
        is_pure_power,ones,AgstoUA,embs,projs:=is_pure_power_internal(mR);
        require is_pure_power : "The universe algebra must be of the form K^r.";
        Ags:=Domain(AgstoUA);
        Ag:=Algebra(Rg);
        n:=Dimension(Ag);
        s:=Dimension(Ags) div n;
        if s gt 1 and IsBass(Rg) then
            T:=compute_multiplicator_overorder(M);
            UAtoAgs:=Inverse(AgstoUA);
            mAgs:=mR*UAtoAgs;
            gens:=[ UAtoAgs(g) : g in ZBasis(M) ]; // in Ags
            // We start working in Ags, instead of UA. We will go back at the end.
            gens_loop:=gens;
            Aloop:=Ags;
            embs_loop:=embs;
            projs_loop:=projs;
            mAg_Aloop:=mAgs;
            mAloop_Ags:=Hom(Aloop,Ags,AbsoluteBasis(Aloop)); //identity
            bass_decompI:=[];
            rank:=s;
            repeat
                vprintf PowerBass,2 : "\ngens_loop = %o",gens_loop;
                J,v0,gens_I0:=bass_factor(gens_loop,Rg,mAg_Aloop,embs_loop,projs_loop);
                rank-:=1; // rank=rk_Rg(<gens_I0>_Z)
                // v0 and gens_I0 are in Aloop
                // I need to move v0 to Ags
                v:=mAloop_Ags(v0);
                Append(~bass_decompI,<J,v>);
                assert #gens_I0 eq rank*n;
                // Assume that rk_Rg(<gens_loop>_Z) = r.
                // Then rk_Rg(<gens_I0>_Z) = r-1.
                // The next run of bass_factor should happen in Ag^(r-1), appropriately embedded in
                // Ag^s, where s=rk_Rg(M).
                if rank ge 1 then  
                    mI0:=Matrix([[p(g):p in projs_loop]:g in gens_I0]);
                    rkI0:=Rank(mI0);
                    rowsI0:=Rows(mI0);
                    repeat
                        m1_mat:=Matrix( [Random(rowsI0) : i in [1..rkI0]] );
                    until Rank(m1_mat) eq rkI0;
                    assert #Columns(m1_mat) eq #embs_loop;
                    // as elts of Aloop
                    m1:=[ &+[embs_loop[i](g[i]) : i in [1..#embs_loop]] : g in Rows(m1_mat) ];
                    Aold:=Aloop;
                    Aloop,embs_loop,projs_loop:=DirectProduct([Ag : i in [1..rank]]);
                    mAloop_Aold:=Hom(Aloop,Aold, 
                        [ &+[ mAg_Aloop(projs_loop[i](b))*m1[i] : i in [1..rank] ] : b in AbsoluteBasis(Aloop) ]);
                    // mAloop_Aold needs to send the i-th copy of 1_Ag to m1[i]. These copies are
                    // the orthogonal idempotents of Aloop only when Ag is a field.
                    assert2 forall{ i : i in [1..rank] | mAloop_Aold(embs_loop[i](One(Ag))) eq m1[i] };
                    mAloop_Ags:=mAloop_Aold*mAloop_Ags;
                    mAg_Aloop:=NaturalAction(Ag,Aloop);
                    gens_loop:=Rows(Solution(m1_mat,mI0)); //gens_loop*m1 eq mI0, as matrix
                    // as elts of Aloop
                    gens_loop:=[&+[embs_loop[i](g[i]):i in [1..rank]]:g in gens_loop];
                end if;
            until rank eq 0;
            assert #gens_I0 eq 0;

            // We need to push back all the v's from Ags to UA
            basisAg:=AbsoluteBasis(Ag);
            BC:= [ <bc[1],Hom(Ag,UA,[mR(basisAg[i])*AgstoUA(bc[2]): i in [1..Dimension(Ag)]]: ComputeInverse:=false)> : bc in bass_decompI ];
            if GetAssertions() ge 2 then // only checks: the sum is direct
                BC_test:=[[ bc[2](z) : z in ZBasis(bc[1]) ] : bc in BC ];
                assert2 has_same_Zspan_AlgEtQ( ZBasis(M) , &cat(BC_test)); // the sum is ok
                assert forall{bc : bc in BC | Codomain(bc[2]) eq UA};
                // test using abelian groups. I will test also the intersections
                mat_gens:=MatrixAtoQ(ZBasis(M));
                F:=FreeAbelianGroup(Dimension(Ags));
                subs:=[];
                for gens_Jv in BC_test do
                    mat_gens_Jv:=MatrixAtoQ(gens_Jv);
                    den:=Denominator(VerticalJoin(mat_gens,mat_gens_Jv));
                    coords_Jv:=Solution(crQZ(den*mat_gens),crQZ(den*mat_gens_Jv));
                    gensF_Jv:=[F!Eltseq(r) : r in Rows(coords_Jv) ];
                    subF_Jv:=sub<F|gensF_Jv>;
                    Append(~subs,subF_Jv);
                end for;
                assert2 &+subs eq F; //the sum is ok
                assert2 forall{H : H in subs | not exists{G : G in subs | G ne H and not IsTrivial(G meet H)}}; 
                    //the intersections are trivial, that is the sum is direct
            end if;
            assert forall{bc:bc in BC|Type(bc[1]) eq AlgEtQIdl};
            M`DirectSumRep:=BC;
        elif n eq Dimension(UA) then //squarefree case
            // UA can be a copy of Ag (for example the one made by IsomorphismClassesOverBassOrder):
            // the Z-basis of M is pulled back to Ag through the isomorphism Ag -> UA
            if UA cmpeq Ag then
                zbM:=ZBasis(M);
            else
                zbM:=[ projs[1](Inverse(AgstoUA)(z)) : z in ZBasis(M) ];
            end if;
            M`DirectSumRep:=[<Ideal(Rg,zbM),mR>];
        else
            error "Only implemented for the squarefree or power-of-Bass case.";
        end if;
    end if;
    return M`DirectSumRep;
end intrinsic;

// ------------------- //
// Compute all Modules up to isomorphism
// ------------------- //

chains_of_overorders:=procedure(r,~chain,~all_chains)
	if #chain eq r then 
		Append(~all_chains,chain); 
	else
		T:=chain[#chain];        
		for S in OverOrders(T) do
			chain1:=chain;
			Append(~chain1,S);
			$$(r,~chain1,~all_chains);
		end for;
	end if;
end procedure;

direct_sums_overorders:=function(R,r)
// Given a (Bass) order R and a rank r, returns all the chains S_1 c S_2 c ... c S_r of overorders
// of R, as a tuple of tuples
	choo:=<>;
	oo:=OverOrders(R);
	for S in oo do
		ch:=<S>;
		chains_of_overorders(r,~ch,~choo);
	end for;
	return choo;
end function;

/// Given a Bass order $R$ and a positive integer $r$, returns representatives of all the isomorphism classes of the torsion-free $R$-modules of rank $r$, as $R$-module lattices in $K^r$, where $K$ is the algebra of $R$. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IsomorphismClassesOverBassOrder(R::AlgEtQOrd, r::RngIntElt)->SeqEnum[AlgEtQMod]
{Given a Bass order R and a positive integer r, returns representatives of all the isomorphism classes of the torsion-free R-modules of rank r, as R-module lattices in K^r, where K is the algebra of R. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
	require r gt 0 : "The rank r must be a positive integer.";  
    Kis:=Components(Algebra(R));
    V:=EtaleAlgebra([Kis[j] : i in [1..r] , j in [1..#Kis]]); // V=K^r
    map:=NaturalAction(Algebra(R),V);
	return IsomorphismClassesOverBassOrder(R,map);
end intrinsic;

/// Given a Bass order $R$ and a map `map` $:K\to U$, where $K$ is the algebra of $R$, returns representatives of all the isomorphism classes of the $R$-module lattices in $U$. We need $U$ to be isomorphic to a power of $K$. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IsomorphismClassesOverBassOrder(R::AlgEtQOrd, map::Map )->SeqEnum[AlgEtQMod]
{Given a Bass order R and a map:K->U, where K is the algebra of R, returns representatives of all the isomorphism classes of the R-module lattices in U. We need U to be isomorphic to a power of K. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    is_pure_power,ones:=is_pure_power_internal(map);
    require is_pure_power : "The universe algebra must be of the form K^r.";
    require IsBass(R) : "The order R must be a Bass order.";
    UA:=Codomain(map);
    assert Type(UA) eq AlgEtQ;
    AR:=Algebra(R);
    assert Dimension(UA) mod Dimension(AR) eq 0;
    r:=Dimension(UA) div Dimension(AR);
    // [ICM, Corollary 8.2(b)]: the classes correspond to the chains S1 c ... c Sr of overorders of
    // R (the multiplicator rings) together with the classes of the Steinitz classes with
    // multiplicator ring Sr, which form Pic(Sr) since R is Bass [ICM, Proposition 3.7]. The modules
    // S1+...+S(r-1)+I, with I in Pic(Sr), are representatives.
    seqs:=<>;
    choo:=direct_sums_overorders(R,r);
    for ch in choo do
        P,p:=PicardGroup(ch[r]);
        pic:=[p(g) : g in P];
        ch_rem:=Prune(ch);
        for I in pic do
            Append(~seqs,Append(ch_rem,I));
        end for;
    end for;
    output:=[];
    for seq in seqs do
        assert #seq eq #ones;
        seqid:=[ Ideal(R,ZBasis(seq[i])) : i in [1..#seq] ];
        // the multiplicator rings are known: the first entries are overorders (an order is its own
        // multiplicator ring), the last one is an invertible ideal of its order. They are set, so
        // that the check of the chain in ModuleFromDirectSum is free here.
        for i in [1..#seq-1] do
            seqid[i]`MultiplicatorRing:=seq[i];
        end for;
        seqid[#seq]`MultiplicatorRing:=Order(seq[#seq]);
        // The lattice of seqid[i] is the one of seq[i]: when the hash of seq[i] is known, the hash
        // and the HNF basis of seqid[i] are read from it. They are the ones that ZBasis would
        // compute in ModuleFromDirectSum, from the HNF of the dim^2 products of the generators with
        // ZBasis(R). R!!OneIdeal(seq[i]) and R!!seq[#seq] would avoid that HNF as well, but they
        // keep the working Z-bases of the seq[i] (LLL-reduced): the Z-bases of the ideals and the
        // generators of the modules would change.
        for i in [1..#seq] do
            if assigned seq[i]`Hash then
                h:=seq[i]`Hash;
                seqid[i]`Hash:=h;
                seqid[i]`ZBasis:=zb_from_dM(Algebra(R),h[1],hnf_from_hash(h,h[1]) : hnf:=true);
            end if;
        end for;
        // the chain (J_i:J_i) c (J_i+1:J_i+1), assumed by the DirectSumRep attribute, checked on
        // fresh copies
        assert2 forall{ i : i in [2..#seqid] | MultiplicatorRing(Ideal(R,ZBasis(seqid[i-1]))) subset MultiplicatorRing(Ideal(R,ZBasis(seqid[i])))};
        M:=ModuleFromDirectSum(R,map,[<seqid[i],ones[i]> : i in [1..#seq]]);
        Append(~output,M);
    end for;
    return output;
end intrinsic;

// ------------------- //
// SteinitzClass
// ------------------- //

/// Given a module $M$, returns the product $J_1\cdots J_s$ of the fractional ideals $J_i$ of `DirectSumRepresentation(M)`, that is, the Steinitz class of $M$.
intrinsic SteinitzClass(M::AlgEtQMod)->AlgEtQIdl
{Given a module M, returns the product J1*...*Js of the fractional ideals Ji of DirectSumRepresentation(M), that is, the Steinitz class of M.}
    if not assigned M`SteinitzClass then
	    M`SteinitzClass:=&*[ D[1] : D in DirectSumRepresentation(M) ];
    end if;
	return M`SteinitzClass;
end intrinsic; 

// ------------------- //
// StandardDirectSumRep
// ------------------- //

std_Bass_map:=function(bc,UA,isom,embs,projs)
// Given the sequence bc of the fractional ideals I1,...,Is of the DirectSumRep of a module over a
// Bass order, with Si=(Ii:Ii) and S1 c S2 c ... c Ss, returns the hom:UA->UA that sends
// I1+...+Is to S1+...+S(s-1)+I1*...*Is, acting on column vectors. Note that
// Ss = (I1*...*Is:I1*...*Is).
    s:=#bc;
    AR:=Algebra(bc[1]);
    id:=IdentityMatrix(AR,s);
    M:=id;
    for i in [1..s-1] do
        I1:=bc[i];
        I2:=bc[i+1];
        S:=MultiplicatorRing(I1);
        // the ideals of bc are over the same order, which S contains
        c2I2,c2:=MakeIntegral(ExtendToOverorder(I2,S : Check:=false));
        c2:=AR!c2;
        c1,c1I1:=CoprimeRepresentative(ExtendToMultiplicatorRing(I1),c2I2);
        a2:=ChineseRemainderTheorem(c1I1,c2I2,AR!1,AR!0);
        a1:=1-a2;
        Mi:=InsertBlock(id,Matrix(2,2,[c1,-c2,a2/c2,a1/c1]),i,i); //acts on column vectors
        M:=Mi*M;
        bc[i+1]:=I1*I2; //this was missing
    end for;
    MT:=Transpose(M);
    ARstoUA:=func< vec | isom(&+[embs[i](vec[i]) : i in [1..#vec]])>;
    UAtoARs:=func< x | [projs[i](Inverse(isom)(x)) : i in [1..#projs]]>;
    images:=[ ARstoUA(Rows(Matrix(1,s,UAtoARs(b))*MT)[1]) : b in Basis(UA) ];
    hom_id:=Hom(UA,UA,images : ComputeInverse:=true);
    return hom_id;
end function;

/// Given a module $M$ over a Bass order $R$ in $V=K^s$, where $K$ is the algebra of $R$, with `DirectSumRepresentation(M)` equal to $[\langle J_1,v_1\rangle,\dots,\langle J_s,v_s\rangle]$, returns `seq` and `map`, where `seq` is a sequence of pairs $\langle S_i,e_i\rangle$ with:
/// - $e_i:K\to V$ the map $x\mapsto m(x)o_i$, where $m$ is the action map and $o_i$ is the $i$-th copy of $1_K$ in $V$ (an idempotent);
/// - $S_i=(J_i:J_i)$, as a fractional $R$-ideal, for $i=1,\dots,s-1$, and $S_s=J_1\cdots J_s$ the Steinitz class of $M$; note that $S_1\subseteq\cdots\subseteq S_{s-1}\subseteq(S_s:S_s)$;
/// - `map` an $R$-linear automorphism of $V$ that sends $M$ onto $S_1e_1(1)\oplus\cdots\oplus S_se_s(1)$.
intrinsic StandardDirectSumRepresentation(M::AlgEtQMod)->SeqEnum[Tup],Map
{Given a module M over a Bass order R in V=K^s, where K is the algebra of R, with DirectSumRepresentation(M) equal to [<J1,v1>,...,<Js,vs>], returns seq,map, where seq is a sequence of pairs <Si,ei> with:
    - ei:K->V the map x:->m(x)*oi, where m is the action map and oi is the i-th copy of 1_K in V (an idempotent);
    - Si=(Ji:Ji), as a fractional R-ideal, for i = 1,...,s-1, and Ss=J1*...*Js the Steinitz class of M;
      [ note : S1 in S2 in ... in Ss-1 in (Ss:Ss) ].
    - map:V->V an R-linear automorphism of V that sends M onto S1*e1(1)+...+Ss*es(1).}
    if not assigned M`StandardDirectSumRep then
        UA,mR:=UniverseAlgebra(M);
        R:=Order(M);
        require IsBass(R) : "The order of M must be a Bass order.";
        is_pure_power,oid,isom,embs,projs:=is_pure_power_internal(mR);
        require is_pure_power : "The universe algebra must be of the form K^r.";
        AR:=Algebra(R);
        oneAR:=One(AR);
        DRS:=DirectSumRepresentation(M);
        assert forall{d:d in DRS | Type(d[1]) eq AlgEtQIdl};
        s:=#DRS;
        assert #oid eq s;
        Si_s:=[ i lt s select Ideal(R,ZBasis(MultiplicatorRing(DRS[i,1]))) else SteinitzClass(M) : i in [1..s] ]; 
        ei_s:=[ Hom(AR,UA,[mR(b)*oid[i] : b in Basis(AR) ] : ComputeInverse:=false) : i in [1..s] ];
        seq:=[ < Si_s[j],ei_s[j] > : j in [1..s ]];
        //now we build map:
        hom_id:=std_Bass_map([D[1] : D in DRS],UA,isom,embs,projs);
        // hom_vs sends mR(a)*D[2](oneAR) to mR(a)*oid[i], for a in Basis(AR) and D the i-th pair of
        // DRS. Hom takes the images of AbsoluteBasis(UA), which is not ordered copy by copy in
        // general (EtaleAlgebra sorts the components of UA): we write AbsoluteBasis(UA) in the
        // basis dom of the mR(a)*oid[i].
        dom:=&cat[ [ mR(a)*oid[i] : a in Basis(AR) ] : i in [1..s] ];
        img:=&cat[ [ mR(a)*D[2](oneAR) : a in Basis(AR) ] : D in DRS ];
        hom_vs:=Inverse(Hom(UA,UA,MatrixQtoA(UA,MatrixAtoQ(dom)^-1*MatrixAtoQ(img)) : ComputeInverse:=true));
        // not as a composition to make it cleaner.
        map:=Hom(UA,UA,[hom_id(hom_vs(b)):b in Basis(UA)]:ComputeInverse:=true);
        M`StandardDirectSumRep:=<seq,map>;
        // TEST 
        if GetAssertions() gt 1 then
            gens_in:=&cat[[ mR(z)*D[2](oneAR) : z in ZBasis(D[1])] : D in DRS];
            gens_std:=&cat[[ mR(z)*D[2](oneAR) : z in ZBasis(D[1])] : D in M`StandardDirectSumRep[1]];
            assert2 has_same_Zspan_AlgEtQ(ZBasis(M),gens_in);
            assert2 has_same_Zspan_AlgEtQ([ map(g) : g in gens_in],gens_std);
        end if;
        // end test
    end if;
	return M`StandardDirectSumRep[1],M`StandardDirectSumRep[2];
end intrinsic;

// ------------------- //
// Isomorphism testing for AlgEtQMod over Bass Orders
// ------------------- //

/// Given two modules $M_1$ and $M_2$ over the same Bass order $R$, in the same universe algebra $V=K^s$, where $K$ is the algebra of $R$, returns whether they are isomorphic and, if so, also an $R$-linear automorphism of $V$ sending $M_1$ onto $M_2$. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).
intrinsic IsIsomorphicOverBassOrder( M1::AlgEtQMod, M2::AlgEtQMod )->BoolElt,Map
{Given two modules M1 and M2 over the same Bass order R, in the same universe algebra V=K^s, where K is the algebra of R, returns whether they are isomorphic and, if so, also an R-linear automorphism of V sending M1 onto M2. See Corollary 8.2(b) of S. Marseglia, "Computing the ideal class monoid of an order", J. Lond. Math. Soc. (2) 101 (2020).}
    UA,mR:=UniverseAlgebra(M1);
    R:=Order(M1);
    AR:=Algebra(R);
    require UniverseAlgebra(M2) eq UA : "The modules must be in the same universe algebra.";
    require R eq Order(M2) : "The modules must be over the same order.";
    require IsBass(R) : "The order of the modules must be a Bass order.";
    is_pure_power,ones,isom,embs,projs:=is_pure_power_internal(mR);
    require is_pure_power : "The universe algebra must be of the form K^r.";
    Std1,mStd1:=StandardDirectSumRepresentation(M1);   
    Std2,mStd2:=StandardDirectSumRepresentation(M2);
    s:=#Std1;
    // [ICM, Corollary 8.2(b)]: M1 and M2 are isomorphic if and only if they have the same
    // multiplicator rings S1,...,S(s-1) and isomorphic Steinitz classes
    test:=&and[ Std1[j,1] eq Std2[j,1] : j in [1..s-1] ];
    if test then
        test,x:=IsIsomorphic(Std1[s,1],Std2[s,1]); // Std1[s]=x*Std2[s]
        if test then
            ARstoUA:=func< vec | isom(&+[embs[i](vec[i]) : i in [1..#vec]])>;
            UAtoARs:=func< x | [projs[i](Inverse(isom)(x)) : i in [1..#projs]]>;
            images:=[ARstoUA([ j lt s select UAtoARs(b)[j] else UAtoARs(b)[j]/x :j in [1..s]]):b in Basis(UA)];
            map_x:=Hom(UA,UA,images); 
            // TEST
            if GetAssertions() gt 1 then
                oneAR:=AR!1;
                gens1:=&cat[[ mR(z)*D[2](oneAR) : z in ZBasis(D[1])] : D in Std1 ];
                gens2:=&cat[[ mR(z)*D[2](oneAR) : z in ZBasis(D[1])] : D in Std2 ];
                assert2 has_same_Zspan_AlgEtQ([map_x(g) : g in gens1] , gens2);
            end if;
            // end test
            map:=Hom(UA,UA,[ Inverse(mStd2)(map_x(mStd1(g))) : g in Basis(UA) ]);
            // TEST
            assert2 has_same_Zspan_AlgEtQ([map(g) : g in ZBasis(M1)] , ZBasis(M2));
            // end test
            return true,map;
         else
            return false,_;
         end if;
    else
        return false,_;
    end if;
end intrinsic;       

/* TESTS
    // see also all_tests_AlgEtQMod.m

    printf "### Testing PowerBass:";
    //AttachSpec("../spec");
    //AttachSpec("../specMod");
    //AttachSpec("../specMtrx");
    SetAssertions(2);
    // Modules over a Bass order in an algebra with several components, built from generators, so
    // that DirectSumRepresentation has to compute the decomposition. Before the fix, bass_factor
    // took (1,0,...,0) for the coordinates of 1 (they are those of the idempotent of the first
    // component) and IsIsomorphic(M,u*M) failed with "No solution exists";
    // StandardDirectSumRepresentation assumed that AbsoluteBasis(UA) is ordered copy by copy.
    _<x>:=PolynomialRing(Integers());
    A:=EtaleAlgebra((x^2+5)*(x^2+20));
    E:=EquationOrder(A);
    assert IsBass(E);
    Ks:=Components(A);
    V:=EtaleAlgebra([Ks[j] : i in [1..2], j in [1..#Ks]]);
    m:=NaturalAction(A,V);
    // the two copies of 1_A in V (EtaleAlgebra does not keep the order of the components of A x A)
    Vp:=[ DefiningPolynomial(L) : L in Components(V) ];
    Ap:=[ DefiningPolynomial(L) : L in Ks ];
    pos:=[ [ j : j in [1..#Vp] | Vp[j] eq Ap[i] ] : i in [1..#Ap] ];
    ones:=[ V!< j in [ p[k] : p in pos ] select 1 else 0 : j in [1..#Vp] > : k in [1..2] ];
    P,p:=PicardGroup(E);
    I:=p(P.1);
    assert not IsPrincipal(I);
    M1:=Module(E,m,ones); // E+E
    M2:=Module(E,m,[ones[1]] cat [ m(z)*ones[2] : z in ZBasis(I) ]); // E+I
    for M in [M1,M2] do
        assert #DirectSumRepresentation(M) eq 2;
        repeat u:=Random(V,3); until not IsZeroDivisor(u);
        N:=Module(E,m,[u*z : z in ZBasis(M)]);
        test,phi:=IsIsomorphic(M,N);
        assert test and Module(E,m,[phi(z) : z in ZBasis(M)]) eq N;
        printf ".";
    end for;
    assert not IsIsomorphic(M1,M2);
    printf ".";

    // compute_multiplicator_overorder from the DirectSumRep also with assertions off: the
    // multiplicator ring was found inside an assert. The computations run at level 0, and the
    // checks are plain errors, because an assert would not be evaluated at level 0.
    SetAssertions(0);
    A:=EtaleAlgebra(x^2+x+2);
    R:=Order([2*PrimitiveElement(A)]);
    cl:=IsomorphismClassesOverBassOrder(R,2);
    error if not ( #cl eq 3 and
           [ Index(MaximalOrder(A),compute_multiplicator_overorder(M)) : M in cl ] eq [ 2, 2, 1 ] ),
           "IsomorphismClassesOverBassOrder: wrong classes or multiplicator rings";
    printf ".";
    // a universe algebra which is not a power: the error of the require
    _<x>:=PolynomialRing(Integers());
    K1:=NumberField(x^2+5); K2:=NumberField(x^2+7);
    K:=EtaleAlgebra([K1,K2]); V:=EtaleAlgebra([K1,K1,K2]); m:=NaturalAction(K,V);
    M:=Module(EquationOrder(K),m,AbsoluteBasis(V));
    // Magma breaks long error messages into lines at its line width, which differs between
    // machines: the words of the messages are compared without the line breaks.
    failed:=false;
    try
        _:=DirectSumRepresentation(M);
    catch e
        failed:="of the form K^r" in Join(Split(e`Object," \n")," ");
    end try;
    error if not failed, "DirectSumRepresentation: the error of the require was not raised";
    printf ".";
    // DirectSumRepresentation of a module rebuilt in a universe algebra which is a copy of
    // Algebra(R)
    _<x>:=PolynomialRing(Integers());
    K:=EtaleAlgebra(x^2+20); R:=EquationOrder(K);
    cl:=IsomorphismClassesOverBassOrder(R,1);
    V,m:=UniverseAlgebra(cl[1]);
    N:=Module(R,m,ZBasis(cl[1]));
    error if not ( #DirectSumRepresentation(N) eq 1 and IsIsomorphic(N,cl[1]) ),
        "DirectSumRepresentation of the rebuilt module is wrong";
    printf ".";
    // IsomorphismClassesOverBassOrder reads the hashes and the HNF bases of the ideals of the
    // DirectSumRep from the hashes of the overorders and of the Picard representatives: they are
    // the ones computed from the generators
    SetAssertions(2);
    _<x>:=PolynomialRing(Integers());
    K1:=NumberField(x^2-x+3); K2:=NumberField(x^2+x+3); K:=EtaleAlgebra([K1,K2]);
    R:=Order([PrimitiveElement(K)]);
    cl:=IsomorphismClassesOverBassOrder(R,2);
    assert #cl eq 15;
    for M in cl do
        for D in DirectSumRepresentation(M) do
            J:=Ideal(R,Generators(D[1]));
            assert myHash(J) eq myHash(D[1]) and ZBasis(J) eq ZBasis(D[1]);
        end for;
    end for;
    printf ".";
    SetAssertions(1);
    printf " all good!";
*/

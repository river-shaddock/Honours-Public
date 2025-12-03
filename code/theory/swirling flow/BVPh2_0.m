(* ::Package:: *)

(* history: *)
(* update 2012.06.07 *)
(* sigma is unknown, similar to the eigenvalue problem *)
(* sigma is considered as the eigenvalue lambda *)

(* update 2012.06.12 *)
(* c0[[i]]->c0[i] *)
(* set c to local *)
(* add int[] *)

(* update 2012.06.13 *)
(* add GetErr[] *)

(* update 2012.06.19 *)
(* the integral interval is specified for each equuation *)
(* zLintegral[i], zRintegral[i] *)
(* zR[i] *)
(* PowerExpand[U[i,k - 1] + u[i,k]] *)
(* update 2012.06.28 *)
(* OrderL[[i]]->OrderL[i] *)
(* GetConstants: eq[i] = Limit[eq[i], infinity -> Infinity]; *)
(* GetInit:  OrderL[i] = Max[] *)
(* Getu: Abs[Limit[base[i, j], z -> Infinity]] == Infinity *)
(* OrderL[i] = -Exponent[L[i, z^n]/z^n // Expand, z, Min] *)
(* ErrMax->ErrTotal*)

(*update 2012.07.03*)
(*OrderL[i] = Max[Cases[Level[{L[i, w[z]]//Expand}, -1], D[w[z], {z, n_}] :> n]]*)

(*update 2012.12.17 *)
(* set different value to PRN to print different level of details *)

(*update 2013.01.05*)
(*rewrite GetDigit to deal with complex number *)
(* truncated[z^n.] *)

(*update 2013.01.08*)
(* GetDigit[c_]:=SetAccuracy[c,Naccu]/;NumericQ[c]; may result in red number, no significant digit *)
(* GetDigitL[c_]:=N[IntegerPart[c*10^Naccu]/10^Naccu,Naccu]/;NumericQ[c]; it is not accurate after bout 18 digits *)
(* GetDigitM[c_]:=Module[{d},If[NumberQ[c],d=MantissaExponent[c];Rationalize[d[[1]],0]*10^d[[2]]*SetAccuracy[1,Naccu]]]; perfect, but lenthy *)

(* update 2013.01.09 *)
(* N[IntegerPart[c*10^Naccu]/10^Naccu,Naccu]/;NumericQ[c] *)

(* update 2013.01.10 10:38 *)
(* SetPrecision[Apply[Rationalize[#1]*10^#2&,MantissaExponent[c]],Naccu]/;NumericQ[c] *)

(* update 2013.01.11 16:31 *)
(* Comments on ChebyshevApproximation[] *)

(* update 2013.01.22 11:24 *)
(* When FLOAT=0, GetApproxRHS does not work *)

(* update 2013.03.22 10:28 *)
(* add the module hp[f,m,n] *)
(* apply Simplify to u[i,k] = u[i,k]//Simplify//Expand;*)

(* update 2013.03.28 17:06 *)
(* add module ExpSimplify[expr] *)
(* u[i,k] = u[i,k]//ExpSimplify; *)

(* update 2013.04.09 22:08 *)
(* in ChebyshevApproximation[] T = Table[Cos[Pi*i*(j -1/2)/(M + 1)] , {i, 0, M}, {j, 1, M+ 1}]; *)

(* update 2013.04.15 11:56 *)
(* The parameter HYBRID is added, to decide wheather the hybrid-base functions are used ou not *)

(* update 2013.04.25 21:22 *)
(* Parallelize the Linv *)
(* Expand takes lots of time *)
(* ParallelExpand[] *)
(* rewrite GetRHS[] *)
(* Decorate[]  *)

(* update 2013.04.26 00:22 *)
(* rewrite int[] *)
(* GetData[] in parallel *)


(************************************************************************)
(*             Default of control parameters                            *)
(************************************************************************)
Ntruncated  =  10;
NtermMax    =  90;
ComplexQ    =  0;
Nintegral   =  50;
PRN         =  1;
NgetErr     =  2;
ErrReq      =  10^(-20); 
ApproxQ     =  0;(*2012.12.17*)   
FLOAT       =  1;


u[i_,0]:=U[i,0]; (* 2012.12.29 *)
zLintegral[i_]:=zL[i]/;FreeQ[zL[i],infinity];
zRintegral[i_]:=zR[i]/;FreeQ[zR[i],infinity];

(*  Default auxiliary function  *)
H[i_,z_] := 1;

(************************************************************************)
(*                            Define Linv[i,f]                          *)
(*         Find solution u of the linear equation:  L[i,u] =  f         *)
(************************************************************************)
Linv[i_,f_] := Module[{temp,w}, 
	temp = DSolve[ L[i,w[z]] == f, w[z], z];
	(*temp[[1,1,2]] /. C[_]->0//TrigReduce (*2012.12.31*)*) 
	Decorate[temp[[1,1,2]]/.C[_]->0](* 2012.04.25 *)
];

Decorate[f_]:=f//TrigReduce//Expand;

(************************************************************************)
(*            the property of the inverse operator of L                 *)
(*                 Linv[i_,f_+g_]  := Linv[i,f] + Linv[i,g]             *)
(************************************************************************)
Linv[i_,c_*f_]  := c*Linv[i,f] /; FreeQ[c,z];

(************************************************************************)
(*                         Define Getdelta[k]                           *)
(*   Get delta[i,k] automatically based on the definition of f[i,z,u]   *)
(************************************************************************)
Getdelta[k_] := Module[{dephi, i, eq, tmp, w, phi, q, LAMBDA, lamb},  
	dephi = Table[phi[i, z, q], {i, 1, NumEQ}];
	For[i = 1, i <= NumEQ, i++,
		eq[i] = f[i, z, dephi, LAMBDA[q]];
        tmp[0] = D[eq[i], {q, k}]/k! // Expand;
  	  tmp[1] = tmp[0] /.D[phi[i_, z, q], {z, m_}, {q, n_}] -> n!*diff[w[i, n], {z, m}];
  	  tmp[2] = tmp[1] /. phi[i_, z, q] -> w[i, 0];
  	  tmp[3] = tmp[2] /. D[LAMBDA[q], {q, n_}] -> n!*lamb[n];
  	  tmp[4] = tmp[3] /. LAMBDA[q] -> lamb[0];
  	  tmp[5] = tmp[4] /. diff[w[i_, m_], {z, 0}] -> w[i, m];
  	  tmp[6] = tmp[5] /. {w -> u, diff -> D, lamb -> lambda};
    	delta[i, k] = tmp[6];
	];
];
   

(************************************************************************)
(*                         Define GetBC[k]                              *)
(*  Get B.C. automatically based on the definition of BC[n,z,u]         *)
(************************************************************************)
GetBC[i_, k_] := Module[{dephi, tmp, q, m},
	dephi = Table[Sum[u[m, j]*q^j, {j, 0, k}], {m, 1, NumEQ}];
	tmp[0] = BC[i, z, dephi];
	tmp[1] = Series[tmp[0], {q, 0, k}] // Normal;
    If[k==0,
		tmp[2]=tmp[1]/.q->0,
		tmp[2] = Coefficient[tmp[1], q^k]
	];
	If[PossibleZeroQ[tmp[2]],
		Print["Warning: The ",i," th  BC has already satisfied!"]
	];
	tmp[2] = tmp[2] //Expand;
	If[FLOAT==1,tmp[2] // GetDigit,tmp[2]]
];
   

(************************************************************************)
(*                        Define functions chi[m]                       *)
(************************************************************************)
chi[m_] := If[m <= 1, 0, 1];

 
(************************************************************************)
(*                          Define GetRHS[k]                            *)
(*                            Get the  RHS[i,k]                         *)
(************************************************************************)
(*GetRHS[k_] := Module[{i},
	For[i = 1, i <= NumEQ, i++,
		RHS[i, k] = c0[i]*H[i, z]*delta[i, k];
		(*RHS[i, k] = c0[i]*H[i, z]*delta[i, k]//Expand;*) (* 2013.04.25 *)
	];
];*) (* This module is merged into GetApproxRHS, and still called GetRHS *)
   
(************************************************************************)
(*                     Define GetuSpecial[k]                            *)
(*                  Get the  L[i,w[z]]=RHS[i,k]                         *)
(************************************************************************)
GetuSpecial[k_]:= Module[{i, tmp, f},
	For[i = 1, i <= NumEQ, i++,
        If[Head[RHS[i,k-1]]===Plus,
			tmp[0]=Level[RHS[i,k-1],1],
			tmp[0]={RHS[i,k-1]}
		];
		f=Linv[i, #]&;
		tmp[1]=ParallelMap[f,tmp[0],Method->"CoarsestGrained"];
		tmp[2]=Total[tmp[1]];
		uSpecial[i] = tmp[2] + chi[k]*u[i, k-1]//Expand;
	];
]; 

(************************************************************************)
(*                       Get base functions and OrderL                  *)
(************************************************************************)
GetInfo[] := Module[{i, tmp, j},
	For[i = 1, i <= NumEQ, i++,
		(* get the order of L*)
		OrderL[i] = Max[Max[Cases[Level[{L[i, w[z]] // Expand}, -1],D[w[z], {z, n_}] :> n]],0];
	];   
	For[i = 1, i <= NumEQ, i++,
		(* get base functions *)
		tmp[1] = DSolve[L[i, w[z]] == 0, w[z], z];
		tmp[2] = tmp[1][[1, 1, 2]];
		For[j = 1, j <= OrderL[i], j++,
			base[i, j] = Coefficient[tmp[2], C[j]];
		];
	];
];

(************************************************************************)
(*                          Define Getu[k]                              *)
(* Get the formal solution of L[i,w[z]]=RHS[i,k] including constants    *)
(************************************************************************)   
Getu[k_] := Module[{i, j}, Unknown = {};
	For[i = 1, i <= NumEQ, i++, For[j = 1, j <= OrderL[i], j++,
		If[! FreeQ[zR[i], infinity] && (Abs[Limit[base[i, j], z -> Infinity]] == Infinity),
			c[i, j, k] = 0,
			Unknown = Union[Unknown, {c[i, j, k]}]];
		];
	];
	For[i = 1, i <= NumEQ, i++,
		uBasic[i] = Sum[base[i, j]*c[i, j, k], {j, 1, OrderL[i]}];
		u[i, k] = uSpecial[i] + uBasic[i];
	];
];

(************************************************************************)
(*                          Define GetConstants[k]                      *)
(*  to determine the constants of the constants in u[i,k] from Getu[k]  *)
(************************************************************************)  
GetConstants[k_] := Module[{i, j, eq, solSize, solNum, tmp,st},
	EQ = {};
	If[TypeEQ==2,Unknown=Union[Unknown,{lambda[k - 1]}]];
	(* update 2012.11.19, NumBC is independent of TypeEQ *)
	For[i = 1, i <= NumBC, i++,
		eq[i] = GetBC[i, k];
		If[! FreeQ[eq[i], infinity],
			eq[i] = Limit[eq[i], infinity -> Infinity];
		];
		EQ = Union[EQ, {eq[i] == 0}];
	];
	(* protection *)
	If[PRN>=3,Print["EQ = ",EQ]];
	sol = Check[Solve[EQ, Unknown],
			Print["In GetConstants: the number of variables is greater than the number of equations."];
			Abort[],Solve::svars];   
	solSize = Length[sol];
	If[solSize==0,
		Print["In GetConstants: there is no solution."];
		Abort[]
	];
	If[solSize == 1, solNum = 1];
	If[k == 1 && solSize > 1,
		Print["There are possible ", solSize, " Solutions: "];
		Print["Which solution is chosen ?"];
		solNum = Max[1, Input[]];
	];
   
	For[i = 1, i <= NumEQ, i++,
		For[j = 1, j <= OrderL[i], j++,
			c[i, j, k] = c[i, j, k] /. sol[[solNum]];
		];
	];
   
	If[TypeEQ != 1,
		tmp = lambda[k - 1] /. sol[[solNum]];
		lambda[k - 1] = tmp // Expand;
		If[FLOAT==1,lambda[k - 1]=lambda[k - 1]// GetDigit];
		Lambda[k - 1] = Sum[lambda[i], {i, 0, k - 1}];
		If[PRN >= 1&&NumberQ[Lambda[k - 1]],(* 2012.11.16 && NumberQ[Lambda[k - 1]]*)
			Print["    ",k - 1, "th-order Lambda = ", Lambda[k - 1] // N];
		];
	];
];

(************************************************************************)
(*                        Define truncated[z^n_.]                       *)
(************************************************************************)
truncated[a_]:=a/;FreeQ[a,z];
truncated[a_*f_]:=a*truncated[f]/;FreeQ[a,z];
truncated[p_Plus]:=Map[truncated,p];
truncated[z^n_.]:=If[n>NtermMax,0,z^n];

(************************************************************************)
(*                             Define  GetDigit[]                       *)
(************************************************************************)
(* 2012.01.05, 12:21, happy!! *)
Naccu=100;
GetDigit[p_Plus] := Map[GetDigit, p];
GetDigit[p_List] := Map[GetDigit, p];
GetDigit[p_Complex]:=GetDigit[Re[p]]+I*GetDigit[Im[p]];
GetDigit[c_Real]    := 0 /;Abs[c] < 10^(-Naccu+1);
GetDigit[c_*f_] := GetDigit[c]*f /; NumericQ[c];
GetDigit[f_] := f /; !NumericQ[f];
(*GetDigit[c_]:=N[IntegerPart[c*10^Naccu]/10^Naccu,Naccu]/;NumericQ[c];*)(*2013.01.10 10:37*)
GetDigit[c_] := SetPrecision[Apply[Rationalize[#1]*10^#2&,MantissaExponent[c]],Naccu]/;NumericQ[c]

(************************************************************************)
(*                     Define int[f,x,x0,x1,Nintegral]                  *)
(*      Integration of f in the interval [x0,x1] by Nintegral points    *)
(************************************************************************)
(*int[f_, x_, x0_, x1_, Nintegral_] := Module[{M, dx, tmp, i, t, s},
	M = Nintegral;
	dx = N[x1 - x0, 100]/M;
	(* deal with movable sigularity at x=x0 *)
	(*tmp[0]=Check[f/.x->x0,Coefficient[Series[f,{x,0,0}],x,0]/.x->x0]//Quiet;*) (* 2013.01.10 10:37 x0!=0 *)
	tmp[0]=Check[f/.x->x0,Coefficient[Series[f,{x,x0,0}],x,0]/.x->x0]//Quiet;
	tmp[M]=f/.x->x1;
	s = (tmp[0] + tmp[M])/2;
	For[i = 1, i <= M - 1, i++,
		t = x0 + i*dx;
		tmp[i] = f /. x -> t;
		s = s + tmp[i];
	];
	s*dx
];*)

int[f_, x_, x0_, x1_, M_] := Module[{v},(* 2013.04.25 *)
   v=GetData[f,x,x0,x1,M];
   int[v,x0,x1,M]
];

int[v_List, x0_, x1_, M_]:=Module[{s,dx,i},(*2013.01.03 20:50 *)
	If[Length[v]!=M+1,
		Print["Size of the list is not ", Nintegral+1];
		Abort[];
	];
	dx = N[x1 - x0, 100]/M;
	s = (v[[1]] + v[[M+1]])/2;
	For[i = 2, i <= M , i++,
		s = s + v[[i]];
	];
	s*dx
];

GetData[f_,x_,x0_,x1_,M_]:=Module[{dx,tmp,i,nodes,values, g},(* 2012.4.25 *)
	dx = N[x1 - x0, 100]/M;	
	tmp[0]=Check[f/.x->x0,Coefficient[Series[f,{x,x0,0}],x,0]/.x->x0]//Quiet;
	tmp[M]=f/.x->x1;
	nodes=Table[x0+i*dx,{i,1,M-1}];
	g=(f/.x->#)&;
	values=ParallelMap[g,nodes];
	Join[{tmp[0]},values,{tmp[M]}]
];

(************************************************************************)
(*                         Chebyshev approximation                      *)
(************************************************************************)
ChebyshevApproximation[f_, x_, a_, b_, M_] := Module[{tmp, i, j, z, F, A},
   (* M: {1,x,x^2,...,x^M} *)
   (* Comment: A[j] is only accurate for polynomials of degree less than 2M+1 *)
   (* There is an easy way to compute T, since  T_j(x_k) is obvious *)
   (* The accuracy of the approximation depends on M and Naccu(!) *)
	If[FreeQ[f,x],Return[f]];
	tmp[0] = f /. x -> a + (b - a)*(z + 1)/2;
	If[Length[nodes] != M+ 1, 
         (* global nodes and T to avoid reduplicate computation*)
		 nodes = Table[Cos[Pi*(j -1/2)/(M+ 1)] , {j, 1, M+1}];
         nodes=N[nodes, Naccu];
         T = Table[Cos[Pi*i*(j -1/2)/(M + 1)] , {i, 0, M}, {j, 1, M+ 1}];
         T = N[T, Naccu];
	];
	F = tmp[0] /. z -> nodes // Expand;
	For[j = 0, j <= M, j++,
		A[j] = 2/(M+ 1)*F.T[[j + 1]] // GetDigit;
	];
	tmp[1] = A[0]/2 + Sum[A[j]*ChebyshevT[j, z], {j, 1, M}];
	tmp[2] = tmp[1] /. z -> -1 + 2*(x - a)/(b - a) // Expand//GetDigit
];
(************************************************************************)
(*             Define TrigApprox[f,x,xR,Ntruncated,TypeBase]            *)
(************************************************************************)
(* 2013. 4. 14 11:10, HYBRID = 0 or 1  to decide wheather the hybrid-base functions are used or not *)
(* 2013.01.10 11:31 Note: the roles Ntruncated and Nintegral play are different *)
TrigApprox[f_,x_,xR_,Ntruncated_,TypeBase_,HYBRID_]:=Module[{temp,a,b,c,y,i,j,t,d1,d2,d3},(*2013.01.03 21:02*)
    If[HYBRID==0,
        temp[0]=f/.x->t;
    ];
	If[HYBRID==1&&TypeBase==1,
		temp[1]=Check[f/.x->0,Coefficient[Series[f,{x,0,0}],x,0]/.x->0]//Quiet;
		temp[2]=f/.x->xR;
		temp[3]=temp[1]+(temp[2]-temp[1])/xR*x;
		y=temp[3];
		temp[0]=f-y/.x->t;
	];
	If[HYBRID==1&&TypeBase==2,
		temp[0]=D[f,x];
		temp[1]=Check[temp[0]/.x->0,Coefficient[Series[temp[0],{x,0,0}],x,0]/.x->0]//Quiet;
		temp[2]=temp[0]/.x->xR;
		a=temp[1];
		b=-(temp[1]+temp[2])/2/xR;
		temp[3]=(a*x+b*x^2)*Cos[Pi*x/xR];
		y=temp[3];
		temp[0]=f-y/.x->t;
	];

	d1=GetData[temp[0],t,0,xR,Nintegral];

	If[TypeBase==1,	
		For[i=1,i<=Ntruncated,i++,
			d2=GetData[Sin[i*t*Pi/xR],t,0,xR,Nintegral];
			d3=d1*d2;
			c[i]=2*int[d3,0,xR,Nintegral]/xR;
		];
		temp[4]=Sum[c[j]*Sin[j*x*Pi/xR],{j,1,Ntruncated}];
	];
	If[TypeBase==2,
		For[i=0,i<=Ntruncated,i++,
			d2=GetData[Cos[i*t*Pi/xR],t,0,xR,Nintegral];
			d3=d1*d2;
			c[i]=2*int[d3,0,xR,Nintegral]/xR;
		];
		temp[4]=c[0]/2+Sum[c[j]*Cos[j*x*Pi/xR],{j,1,Ntruncated}];
	];
	If[HYBRID==0, temp[5]=temp[4]];
    If[HYBRID==1, temp[5]=temp[4]+y];
    temp[5]
];

(************************************************************************)
(*                           Define GetApproxRHS[k]                     *)
(************************************************************************)
GetRHS[k_] := Module[{i}, (* rewrite 2013.04.25 *)
	If[ApproxQ==1 && TypeL == 1,
		For[i = 1, i <= NumEQ, i++,
			RHS[i, k] =c0[i]*H[i, z]*delta[i, k];
			If[Not[PolynomialQ[RHS[i, k],z]&&Exponent[RHS[i, k],z]<=Ntruncated], 
				RHS[i, k] = ChebyshevApproximation[RHS[i, k], z, zL[i], zR[i], Ntruncated]];
		];
	];

	If[ApproxQ==1 && TypeL == 2,
		For[i = 1, i <= NumEQ, i++,
			RHS[i, k] =c0[i]*H[i, z]*delta[i, k];     
			If[zL[i]==0,
				RHS[i, k] = TrigApprox[RHS[i, k], z, zR[i], Ntruncated, TypeBase, HYBRID],
				Print["Warning: zL[",i,"] is not zeoro!"];
				Return[];
			];
		];
	]; 

	If[ApproxQ==0,
		For[i = 1, i <= NumEQ, i++,
			delta[i, k]=ParallelExpand[delta[i, k]];
			RHS[i, k] =c0[i]*H[i, z]*delta[i, k];
			If[FLOAT==0,
				RHS[i, k] = RHS[i, k]//Expand,
				RHS[i, k] = RHS[i, k]//Expand//GetDigit;
			];  
			If[TypeL==2,
				RHS[i,k]=TrigReduce[RHS[i,k]];
			];        
		];   
	];
];

(************************************************************************)
(*                      Define ParallelExpand[]                         *)
(*         This module expand the expression in parallel if possible    *)
(************************************************************************)
ParallelExpand[expr_]:=Module[{tmp,i}, 
	If[Head[expr]===Plus,
		tmp=Level[expr,1],
		tmp={expr}
	];
	tmp=ParallelMap[Expand,tmp];
	Total[tmp]
];

(************************************************************************)
(*                            Define GetErr[m]                          *)
(*             This module gives averaged squared residual              *)
(************************************************************************)
GetErr[k_] := Module[{Uk, tmp, i, err},
	Uk = Table[U[i, k], {i, 1, NumEQ}];
	For[i = 1, i <= NumEQ, i++,
		error[i, k] = f[i, z, Uk, Lambda[k - 1]];
		If[ComplexQ == 0,
			tmp[i, 0] = error[i, k]^2,
			(* else *)
			tmp[i, 1] = Re[error[i, k]];
			tmp[i, 2] = Im[error[i, k]];
			tmp[i, 0] = tmp[i, 1]^2 + tmp[i, 2]^2;
		];
  
		If[! NumericQ[zLintegral[i]],
			Print["Input zLintegral[", i, "]:"];
			zLintegral[i] = Input[];
		];
		If[! NumericQ[zRintegral[i]],
			Print["Input zRintegral[", i, "]:"];
			zRintegral[i] = Input[];
		];                   
		(*Print["    The " , i, "th integral interval: [" , zLintegral[i], ",", zRintegral[i],"]"];*)   
		err[i, k] = int[tmp[i, 0], z, zLintegral[i], zRintegral[i], Nintegral];
		(* the averaged squared residual *)
		err[i, k] = err[i, k]/(zRintegral[i] - zLintegral[i]);
	];  
	Err[k]=Table[err[i, k], {i, 1, NumEQ}]//Expand//GetDigit;
	ErrTotal[k]=Total[Err[k]]//Expand//GetDigit;   
];

(************************************************************************)
(*                            Define GetOpti[m]                         *)
(*                   This module gives optimal parameters               *)
(************************************************************************)
SetAttributes[GetOptiVar,HoldAll];
GetOptiVar[k_, CONS_, Var_] := Module[{opti, i, time},
	time[0] = SessionTime[];  
	ClearList[Var];
	If[PRN>=1,
		Print["Computing optimal values..."]
	];
	Block[{PRN=0,NgetErr=k}, BVPh[1, k]];(*2012.12.29*)
	GetErr[k];
	obj = Insert[CONS, ErrTotal[k], 1];
	opti = Check[Minimize[obj, Var],NMinimize[obj, Var]]//Quiet;(*overflow occured*)
	If[PRN>=1,
		Print["    The minimum error at ",k,"th order: "];
		Print["    ", opti//N]
	];(* 2012.12.18 *)
	For[i = 1, i <= Length[Var], ++i,
		If[FLOAT==0,Evaluate[Var[[i]]] = Rationalize[(Var /. opti[[2]])[[i]],0.01],
			Evaluate[Var[[i]]] = (Var /. opti[[2]])[[i]]
		];
	]; 
	If[PRN>=1,
		time[1]=SessionTime[]-time[0];
		Print["    Used CPU time = ",time[1]//N," (seconds)"];
	];
];

(************************************************************************)
(*                        Clear values for a list of symbols            *)
(************************************************************************)
SetAttributes[ClearList,HoldAll];
ClearList::nnarg="The argument `1` is not a list.";
ClearList[syml_]/;If[Head[Evaluate[syml]]===List,True,Message[ClearList::nnarg,syml];False]:=Module[{str,seq},
	str[1]=ToString[HoldForm[syml]];
	If[StringFreeQ[str[1],"{"~~__~~"}"],
	str[1]=ToString[Trace[syml][[2]]]];
	str[2]=StringReplace[str[1],{"{"->"","}"->"","["~~__~~"]"->""}];
	str[3]=StringSplit[str[2],{", "}];
	seq=str[3]/.List->Sequence;
	Clear[Evaluate[seq]];
];

(************************************************************************)
(*                         Get initial solution(s)                      *)
(************************************************************************)
SetAttributes[GetGuess,HoldAll]; 
GetGuess[guesses_, vars_] := Module[{i,tmp},
	ClearList[vars];
	EQ = {};
    (* update 2012.11.19, NumBC is independent of TypeEQ *)
	For[i = 1, i <= NumBC, i++,
		eq[i] = BC[i, z, guesses];
		If[! FreeQ[eq[i], infinity],
			eq[i] = Limit[eq[i], infinity -> Infinity];
		];
		EQ = Union[EQ, {eq[i] == 0}];
	];
	If[PRN>=3,Print["EQ = ",EQ]];(*2012.12.07*)
	(* If there is no solution, or the error Solve::svars occurs,break and give warning *)
	sol = Check[Solve[Reduce[EQ], vars],
			Print["In GetGuess: the number of variables is greater than the number of equations."];
			Abort[],Solve::svars];   
	If[Length[sol]==0,
		Print["In GetGuess: there is no solution."];
		Abort[]
	];
	(* 2012.11.20 *)
	For[i = 1, i <= NumEQ, i++,
		U[i, 0] = guesses[[i]]/.sol[[1]];(*2012.12.27*)
		If[PRN>=1,Print["U[", i, ",0] = ", U[i, 0]]];
	];
];
      
(************************************************************************)
(*                           Define CheckBC[k]                          *)
(*     This function checks if the boundary conditions are satisfied    *)
(************************************************************************)
CheckBC[k_] := Module[{i, Uk, st},
	Uk = Table[U[i, k], {i, 1, NumEQ}];
	(* update 2012.11.19, NumBC is independent of TypeEQ *)
	For[i = 1, i <= NumBC, i++,
		If[FreeQ[BC[i, z, Uk], infinity],
			Print[i, "th BC = ",  BC[i, z, Uk]//Expand//N],
			Print[i, "th BC = ", Limit[  BC[i, z, Uk], infinity -> Infinity]//Expand//N]
		];
	];
];

(************************************************************************)
(*     Print equations, boundary conditions and control parameters      *)
(************************************************************************)
PrintInput[s_]:=Module[{i},
	Print["The values of control parameters in BVPh:  "];
	Print["    ","Ntruncated  =  ",Ntruncated];
    Print["    ","NtermMax    =  ",NtermMax];
	Print["    ","Nintegral   =  ",Nintegral];
	Print["    ","ErrReq      =  ",ErrReq//N];
	Print["    ","NgetErr     =  ",NgetErr];
	Print["    ","ComplexQ    =  ",ComplexQ];
	Print["    ","PRN         =  ",PRN];
	Print["    ","ApproxQ     =  ",ApproxQ];
    Print["    ","TypeL       =  ",TypeL];
    Print["    ","TypeBase    =  ",TypeBase];(*2013.4.15*)
    Print["    ","HYBRID      =  ",HYBRID];(*2013.4.15*)
    Print["    ","FLOAT       =  ",FLOAT];
    Print["    ","Naccu       =  ",Naccu]; 
	Print["About the system of ODEs:"];
	Print["    ","It has ",NumEQ, " differential equation(s) subject to ",
            NumBC," boundary conditions."];
	If[TypeEQ==2,Print["    ","It has an unknown parameter to be determined. "]];
	Print["(1) ","Governing equation(s):"];
	For[i=1,i<=NumEQ,++i,
		Print["    ", i,"th ODE: ", f[i,z,s,Lambda]," = 0, "];
	];
	Print["(2) ","Boundary conditions:"];
	For[i=1,i<=NumBC,++i,
		Print["    ", i,"th BC: ", BC[i,z,s]," = 0, "];
	];
	Print["(3) ","Domain of the ODE:"];
	For[i=1,i<=NumEQ,++i,
		Print["    ", i,"th ODE: ", zL[i]," <= z <= ", zR[i]];
	];
	Print["(4) ","Integral interval of the error:"];
	For[i=1,i<=NumEQ,++i,
		Print["    ",i,"th ODE: ", zLintegral[i]," <= z <= ", zRintegral[i]];
	];
	Print["Convergence-control parameters in HAM:"];
	Print["(1) ","Initial guess(es):"];
	For[i=1,i<=NumEQ,++i,
		Print["    ","u[",i,", 0] = ", u[i,0]];
	];
	Print["(2) ","Auxiliary linear operator(s):"];
	For[i=1,i<=NumEQ,++i,
		Print["    ","L[",i,", u] = ", L[i,u[z]]];
	];
	Print["(3) ","Auxiliary function(s):"];
	For[i=1,i<=NumEQ,++i,
		Print["    ","H[",i,", z] = ", H[i,z]];
	];
	Print["(4) ","Convergence-control parameter(s):"];
	For[i=1,i<=NumEQ,++i,
		Print["    ", "c0[",i,"] = ", c0[i]];
	];
];

 (*  update 2013. 03. 14 *)
(************************************************************************)
(*                Define the homotopy-pade approximation                *)
(************************************************************************)
hp[f_List,m_,n_]:=Block[{df,k,q,res,tmp},
    If[Head[f]=!=List,
        Print[" The first parameter must be a list, but given ",f];
        Abort[];
    ];
    If[Length[f]<m+n+1,
        Print["Need more approximations! "];
        Abort[];
    ];
    df[1]=f[[1]];(* index increased by 1 *)
    For[k=2,k<=m+n+1,k++,
        df[k]=f[[k]]-f[[k-1]]//Expand;
    ];
    res=df[1]+Sum[df[i]*q^(i-1),{i,2,m+n+1}];
    (*Print[" res = ",res];*)
    tmp=PadeApproximant[res,{q,0,{m,n}}]/.q->1;
    tmp//Simplify
];

(************************************************************************)
(*                    Simplify exponential function                     *)
(************************************************************************)
(* 2013. 03. 28 *)
ExpSimplify[expr_]:=Module[{tmp, rule},
	(* assuming expr is already expanded *)
	tmp=expr//Expand;
	rule={c_.*Exp[x_]:>Simplify[c*Exp[x]]};
	If[FreeQ[tmp, c_.*Exp[x_]],
		tmp,
		tmp/.rule
	]
];
(************************************************************************)
(*                              Main Code                               *)
(*                   HAM approach without iteration                     *)
(************************************************************************)
BVPh[begin_, end_] := Block[{time, k, uSpecial, i, tmp, c},
   time[0] = SessionTime[];          
   If[begin == 1, 
   	Clear[lambda];   	
   	GetInfo[];
   ];
   If[PRN >= 1, 
		Print["Computing higher order approximations..."]];
   If[PRN>=0,		
		Print["    ApproxQ    = ",ApproxQ];
		If[ApproxQ==1,Print["    Ntruncated = ",Ntruncated]];
		Print["    TypeL      = ",TypeL];		      
		If[TypeL==2&&ApproxQ==1,
            Print["    HYBRID     = ",HYBRID ];(*2013.4.15*)
            Print["    TypeBase   = ",TypeBase];
        ];
	];
   For[k = begin, k <= end, k++,
       If[PRN>=0,Print["    k = ", k]]; (* 2012.12.18 *)
       Getdelta[k - 1];
       GetRHS[k - 1];
       GetuSpecial[k];
       Getu[k];
       GetConstants[k];
       For[i=1,i<=NumEQ,i++,
       	u[i,k] = u[i,k]//ExpSimplify;(* Simplify the exponent part 2013.03.28*)
		   If[FLOAT==1,u[i,k]=u[i,k]//GetDigit];
		   U[i,k] = Expand[U[i,k - 1] + u[i,k]];
           If[FLOAT==1,U[i,k]=U[i,k]//GetDigit];
    	   Uz[i,k] = D[U[i,k],z];
		];
		If[IntegerQ[k/NgetErr] && PRN >= 1,   
			GetErr[k];
			If[NumberQ[ErrTotal[k]], (* c should be protected *)         	 
				Print["    Err[",k,"]= ",Err[k]//N];      	     
				If[ErrTotal[k] < ErrReq, 
					Print["Congratulation: the required squared residual is satisfied ! "]; 
					Return[]     
				];
			];
		];
		If[PRN>=1,
			time[k]=SessionTime[]-time[0];
			Print["    Used CPU time = ",time[k]//N," (seconds)"];
		];
    ];
	If[PRN>=1,Print["Successful !"]];   
];

iter[begin_,end_,OrderIter_]:=Block[{nIter,time,i,tmp},
	If[PRN>=0,		
		Print["    OrderIter  = ",OrderIter];
        Print["    ApproxQ    = ",ApproxQ];
		If[ApproxQ==1,Print["    Ntruncated = ",Ntruncated]];
		Print["    TypeL      = ",TypeL];
		If[TypeL==1,Print["    NtermMax  = ",NtermMax]];(*2013.01.05 14:58 *)		
        If[TypeL==2&&ApproxQ==1,
            Print["    HYBRID     = ",HYBRID];(*2013.4.15*)
            Print["    TypeBase   = ",TypeBase];
        ];
	];
	time[0]=SessionTime[];
	For[nIter=Max[1,begin],nIter<=end,nIter++,
		If[nIter==1,
			For[i=1,i<=NumEQ,i++,
                (*V[i,0] stores the initial guesses *)
				If[Head[V[i,0]]===V,V[i,0]=U[i,0],U[i,0]=V[i,0]];
			];
		];
		If[nIter>1,
			For[i=1,i<=NumEQ,i++,				
				U[i,0]=V[i,nIter-1]
			]           
		];
		If[PRN>=0,Print["    ", nIter, " th iteration: "]];
		Block[{PRN=-1},BVPh[1,OrderIter]];(* 2012.12.28 *)
		If[TypeEQ==2,
			LAMBDA[nIter]=Lambda[OrderIter - 1];
			Print["    Lambda = ",LAMBDA[nIter]//N];
		];
		GetErr[OrderIter];
		If[PRN>=1,
			time[nIter]=SessionTime[]-time[0];
			Print["    Used CPU time = ",time[nIter]//N," (seconds)"];
		];
		ERR[nIter]=Err[OrderIter];
		ERRTotal[nIter]=ErrTotal[OrderIter];		
		For[i=1,i<=NumEQ,i++,
			(* record the intermediate result *)
			(*truncated to NtermMax if is polynomial 2013.01.05 *)
			(*V[i,nIter]=U[i,OrderIter];
			Vt[i,nIter]=Uz[i,OrderIter];*)
			tmp[0] = U[i,OrderIter];
			If[PolynomialQ[tmp[0],z]&&IntegerQ[NtermMax],
				tmp[0]=truncated[tmp[0]];	
			];
			V[i,nIter]=tmp[0];
			Vz[i,nIter]=D[V[i,nIter],z];
		];
		If[NumberQ[ERRTotal[nIter]],
			Print["    ERR[",nIter,"] = ",ERR[nIter]//N ];
            If[ERRTotal[nIter] < ErrReq, 
			    Print["Congratulation: Required accuracy satisfied! "]; 
				Return[]       
			];
			If[nIter>1&&ERRTotal[nIter]>ERRTotal[nIter-1]&&ERRTotal[nIter]<10^(-7),
				Print["Squared residual does NOT decrease! "];
				Return[]
			];
		];		
	];
	If[PRN>=1,Print["End of iteration ! "]];
];

Print["Package BVPh.m was successfully loaded from ",$InputFileName," !"];
Print["Last updated by Yin-long Zhao, 00:22, Apr. 26, 2013."];     

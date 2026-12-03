(* Symbolic derivations for Part B1 and Part B2 of why_helix.
   Run with: wolframscript -file b_toy_models.wl *)

$Assumptions = {J > 0, g > 0, gA > 0, gB > 0, t >= 0, Delta \[Element] Reals, p > 0, q > 0, R >= 0, th \[Element] Reals};

Print["=== PART B1: Phenomenological dephased CZ(theta)|++> model ==="];
rhoB1[th_, p_, q_, R_] := (1/4) * {
  {1, q, p, R Exp[-I th]},
  {q, 1, R, p Exp[-I th]},
  {p, R, 1, q Exp[-I th]},
  {R Exp[I th], p Exp[I th], q Exp[I th], 1}
};

ptB[m_] := ArrayReshape[Transpose[ArrayReshape[m, {2, 2, 2, 2}], {1, 4, 3, 2}], {4, 4}];

ptMatGen = 4 * ptB[rhoB1[th, p, q, R]];
evalsGen = Simplify[ComplexExpand[Eigenvalues[ptMatGen]]];
Print["B1 (general p, q, R=p*q*r) exact eigenvalues of 4*rho^{T_B}:"];
Do[Print["  4*lam[", k, "] = ", evalsGen[[k]]], {k, Length[evalsGen]}];

(* Verify r=1 identity (1 - p*q)^2 - (p - q)^2 == (1 - p^2)*(1 - q^2) *)
Print["B1 r=1 identity check: (1-pq)^2 - (p-q)^2 - (1-p^2)(1-q^2) = ",
  Simplify[(1 - p q)^2 - (p - q)^2 - (1 - p^2) (1 - q^2)]];

(* Pure state p=q=r=1 concurrence check *)
rhoPure = rhoB1[th, 1, 1, 1];
yy = KroneckerProduct[PauliMatrix[2], PauliMatrix[2]];
rMat = rhoPure . yy . ComplexExpand[Conjugate[rhoPure]] . yy;
Print["B1 p=q=r=1 eigenvalues of rho * rho_tilde: ", Simplify[ComplexExpand[Eigenvalues[rMat]]]];

Print["\n=== PART B2: Two-site XXZ bulk (A-1-2-B, no transverse field) ==="];
site2[op_, k_] := KroneckerProduct @@ ReplacePart[{IdentityMatrix[2], IdentityMatrix[2]}, k -> op];
{sx, sy, sz} = Table[Table[site2[PauliMatrix[q]/2, k], {k, 2}], {q, 3}];
HE = J (sx[[1]].sx[[2]] + sy[[1]].sy[[2]] + Delta sz[[1]].sz[[2]]);
signs = {{1, 1}, {1, -1}, {-1, 1}, {-1, -1}};
HaList[g1_, g2_] := Table[HE + (g1 s[[1]] sz[[1]] + g2 s[[2]] sz[[2]])/2, {s, signs}];

(* Explicit closed-form conditional unitaries using Om = Sqrt[J^2 + g^2]/2 *)
UListSym = ComplexExpand[MatrixExp[-I t #]] & /@ HaList[g, g];

gammaOf[psi_] := Simplify[ComplexExpand[
  With[{branches = (# . psi) & /@ UListSym},
    Outer[Conjugate[#2].#1 &, branches, branches, 1]
  ]
]];

(* Bell-like parity basis Upar = {{1,0,0,1},{0,1,1,0},{1,0,0,-1},{0,1,-1,0}}/Sqrt[2]
   with i on the 4th vector to make antisymmetric block real! *)
Vbell = Transpose[{
  {1, 0, 0, 1}/Sqrt[2],
  {0, 1, 1, 0}/Sqrt[2],
  {1, 0, 0, -1}/Sqrt[2],
  {0, I, -I, 0}/Sqrt[2]
}];

psiSinglet = {0, 1, -1, 0}/Sqrt[2];
psiTriplet0 = {0, 1, 1, 0}/Sqrt[2];
psiNeel = {0, 1, 0, 0};
psiPol = {1, 0, 0, 0};

ForEachState = {
  {"Singlet |S>", psiSinglet},
  {"Triplet |T0>", psiTriplet0},
  {"Neel |up,down>", psiNeel},
  {"Polarized |up,up>", psiPol}
};

Do[
  name = st[[1]]; psi = st[[2]];
  gam = gammaOf[psi];
  Print["\n--- State: ", name, " (gA = gB = g) ---"];
  Print["  Gamma_00_01 = ", gam[[1, 2]]];
  Print["  Gamma_00_10 = ", gam[[1, 3]]];
  Print["  Gamma_00_11 = ", gam[[1, 4]]];
  Print["  Gamma_01_10 = ", gam[[2, 3]]];
  Print["  Gamma_01_11 = ", gam[[2, 4]]];
  Print["  Gamma_10_11 = ", gam[[3, 4]]];
  ptBell = Simplify[ComplexExpand[ConjugateTranspose[Vbell] . ptB[gam/4] . Vbell]];
  Print["  Bell-basis rho^{T_B} = ", MatrixForm[ptBell]];
  (* Check if 2x2 block-diagonal *)
  offBlockNorm = Simplify[ComplexExpand[Total[Abs[Flatten[ptBell[[{1, 2}, {3, 4}]]]]]]];
  Print["  Off-diagonal block L1 norm = ", offBlockNorm];
  If[offBlockNorm === 0,
    evPlus = Simplify[Eigenvalues[ptBell[[{1, 2}, {1, 2}]]]];
    evMinus = Simplify[Eigenvalues[ptBell[[{3, 4}, {3, 4}]]]];
    Print["  Symmetric block eigenvalues: ", evPlus];
    Print["  Antisymmetric block eigenvalues: ", evMinus];
    Print["  Small-t series of lam_min: ", Series[evMinus[[1]], {t, 0, 6}]],
    (* Otherwise expand char poly and small-g / numeric check *)
    Print["  Small-t series of Tr[(rho^{T_B})^k] or numeric check for Neel:"];
    ptNum = ptB[gam/4] /. {J -> 1, Delta -> 1/2, g -> 1/10};
    tVals = Range[0., 500., 0.5];
    minNeel = Table[Min[Re[Eigenvalues[ptNum /. t -> tv]]], {tv, tVals}];
    Print["  Numeric min_{t in [0,500]} lam_min (J=1,g=0.1) = ", Min[minNeel]];
    idxCross = FirstPosition[minNeel, x_ /; x < -10^-8];
    Print["  First crossing index (dt=0.5): ", idxCross];
  ],
  {st, ForEachState}
];

(* Singlet with unequal couplings gA != gB: check omega and birth threshold *)
Print["\n--- Singlet |S> with unequal couplings (gA, gB) ---"];
(* In S^z=0 sector, H_a = -(J Delta/4) I + {{del_a, J/2},{J/2, -del_a}} with del_a = (gA sA - gB sB)/2 *)
OmPlus = Sqrt[J^2 + (gA - gB)^2 / 4] / 2;
OmMinus = Sqrt[J^2 + (gA + gB)^2 / 4] / 2;
omegaSingGen = Simplify[2 (-OmPlus) - 2 (-OmMinus)];
Print["  Exact omega_{|S>}(gA, gB) = E00 + E11 - E01 - E10 = ", omegaSingGen];
Print["  Small-g expansion of omega_{|S>}(gA, gB) = ", Normal[Series[omegaSingGen /. {gA -> eps ga, gB -> eps gb}, {eps, 0, 4}]] /. eps -> 1];

(* Generic product state check across several angles *)
Print["\n--- Generic product state numeric check (J=1, Delta=1/2, g=0.1) ---"];
UListNum = MatrixExp[-I t #] & /@ (HaList[0.1, 0.1] /. {J -> 1., Delta -> 0.5});
psiProd[a1_, a2_, p1_, p2_] := Flatten[KroneckerProduct[{Cos[a1/2], Exp[I p1] Sin[a1/2]}, {Cos[a2/2], Exp[I p2] Sin[a2/2]}]];
Do[
  v0 = N[psiProd[ang[[1]], ang[[2]], ang[[3]], ang[[4]]]];
  tGrid = Range[0., 500., 0.5];
  evsP = Table[
    With[{br = (MatrixExp[-I tv #] . v0) & /@ (HaList[0.1, 0.1] /. {J -> 1., Delta -> 0.5})},
      Min[Re[Eigenvalues[ptB[Outer[Conjugate[#2].#1 &, br, br, 1]/4]]]]
    ],
    {tv, tGrid}
  ];
  minVal = Min[evsP];
  pos = FirstPosition[evsP, x_ /; x < -10^-8];
  Print["  Angles ", ang, ": min lam_min = ", minVal, ", first crossing idx = ", pos],
  {ang, {{1.1, 2.1, 0.4, -0.9}, {Pi/2, Pi/2, 0., 0.}, {Pi/2, Pi/2, 0., Pi/2}, {0.8, 1.9, 1.2, 2.5}}}
];

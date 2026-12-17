(* =========================================================================
   validity_scan.wl
   Reproducible Mathematica sector-restricted XXZ eigenstate validity scan
   for the second-order cumulant expansion (Comment C-9).
   Run from this folder via:
     wolframscript -file validity_scan.wl
   ========================================================================= *)

Print["=== Starting XXZ Eigenstate Validity Scan (C-9) ==="];
tStartAll = AbsoluteTime[];

(* 1. Build fixed-magnetization XXZ sector (m2 = 2*M, so m2=0 is M=0, m2=2 is M=+1) *)
buildXXZSector[n_, m2_, J_, delta_] := Module[
  {upCount = (n + m2)/2, states, dim, idxMap, rules = {}, sz1Diag, szNDiag,
   s, diagVal, hasJ, hasJp1, flipped, jIdx},
  states = Subsets[Range[n], {upCount}];
  dim = Length[states];
  idxMap = AssociationThread[states -> Range[dim]];
  sz1Diag = N[Table[If[MemberQ[states[[i]], 1], 0.5, -0.5], {i, dim}]];
  szNDiag = N[Table[If[MemberQ[states[[i]], n], 0.5, -0.5], {i, dim}]];
  Do[
    s = states[[i]];
    diagVal = 0.0;
    Do[
      hasJ = MemberQ[s, k];
      hasJp1 = MemberQ[s, k + 1];
      If[hasJ === hasJp1,
        diagVal += 0.25 * J * delta,
        diagVal -= 0.25 * J * delta;
        flipped = Sort[If[hasJ, Append[DeleteCases[s, k], k + 1], Append[DeleteCases[s, k + 1], k]]];
        jIdx = idxMap[flipped];
        AppendTo[rules, {i, jIdx} -> 0.5 * J];
      ],
      {k, 1, n - 1}
    ];
    AppendTo[rules, {i, i} -> diagVal],
    {i, 1, dim}
  ];
  {Normal[SparseArray[rules, {dim, dim}]], sz1Diag, szNDiag}
];

(* 2. Diagonalize H_E and resolve exact degeneracies by diagonalizing V_{00}/g = (S_1^z+S_N^z)/2
      (and V_{01}/g = (S_1^z-S_N^z)/2 on any remaining sub-degeneracy) inside each degenerate subspace.
      Note: when P_D (S_1^z+S_N^z) P_D and P_D (S_1^z-S_N^z) P_D do not commute inside a degenerate
      level D, the adapted basis is branch-dependent, leaving nonzero off-diagonal <m|S_{1,N}^z|k>
      within D and yielding r_k = 0 (C1 failure F3). *)
adaptedEigensystem[Hmat_, sz1_, szN_] := Module[
  {es0, vs0, ord, es, vs, dim = Length[sz1], tolDeg = 10^-10,
   groups = {}, curGroup = {1}, vPlus, vMinus, newVs, blockIdx, Vblk, subProj, subE, subV, subOrd},
  {es0, vs0} = Eigensystem[Hmat];
  ord = Ordering[es0];
  es = es0[[ord]];
  vs = Orthogonalize[vs0[[ord]]]; (* rows are orthonormal eigenvectors *)
  vPlus = 0.5 * (sz1 + szN);
  vMinus = 0.5 * (sz1 - szN);

  Do[
    If[Abs[es[[i]] - es[[First[curGroup]]]] < tolDeg,
      AppendTo[curGroup, i],
      AppendTo[groups, curGroup]; curGroup = {i}
    ],
    {i, 2, dim}
  ];
  AppendTo[groups, curGroup];

  newVs = vs;
  Do[
    If[Length[grp] > 1,
      Vblk = vs[[grp]]; (* d_deg x dim *)
      (* Diagonalize projected (S_1^z + S_N^z)/2 + pi/10 * ... no: first vPlus, then vMinus on ties *)
      subProj = Vblk . (vPlus * Transpose[Vblk]);
      subProj = 0.5 * (subProj + ConjugateTranspose[subProj]);
      {subE, subV} = Eigensystem[subProj];
      subOrd = Ordering[subE];
      Vblk = Orthogonalize[subV[[subOrd]] . Vblk];
      subE = subE[[subOrd]];
      (* Resolve any remaining ties in vPlus using vMinus *)
      Module[{sGrps = {}, cG = {1}},
        Do[
          If[Abs[subE[[j]] - subE[[First[cG]]]] < tolDeg,
            AppendTo[cG, j],
            AppendTo[sGrps, cG]; cG = {j}
          ],
          {j, 2, Length[subE]}
        ];
        AppendTo[sGrps, cG];
        Do[
          If[Length[sg] > 1,
            Module[{Vb2 = Vblk[[sg]], sp2, se2, sv2, so2},
              sp2 = Vb2 . (vMinus * Transpose[Vb2]);
              sp2 = 0.5 * (sp2 + ConjugateTranspose[sp2]);
              {se2, sv2} = Eigensystem[sp2];
              so2 = Ordering[se2];
              Vblk[[sg]] = Orthogonalize[sv2[[so2]] . Vb2];
            ]
          ],
          {sg, sGrps}
        ];
      ];
      newVs[[grp]] = Vblk;
    ],
    {grp, groups}
  ];
  {es, newVs, Count[Length /@ groups, x_ /; x > 1]}
];

(* Partial transpose on B for 4x4 matrix *)
ptB[mat_] := Table[
  With[{x = r - 1, y = c - 1},
    mat[[2*Quotient[x, 2] + Mod[y, 2] + 1, 2*Quotient[y, 2] + Mod[x, 2] + 1]]
  ],
  {r, 1, 4}, {c, 1, 4}
];
lmin4[gam_] := Min[Re[Eigenvalues[ptB[gam]/4.0]]];

sA = {0.5, 0.5, -0.5, -0.5};
sB = {0.5, -0.5, 0.5, -0.5};
Pmat = Table[sA[[a]]*sB[[a]] - sA[[b]]*sB[[b]], {a, 1, 4}, {b, 1, 4}];
Qmat = Table[sA[[a]]*sB[[b]] - sA[[b]]*sB[[a]], {a, 1, 4}, {b, 1, 4}];
xi1Mat = Table[sA[[a]] - sA[[b]], {a, 1, 4}, {b, 1, 4}];
xiNMat = Table[sB[[a]] - sB[[b]], {a, 1, 4}, {b, 1, 4}];

(* Stratified sample indices for N=12: always keep lowest 6, highest 4, and 40 stratified interior states = 50 total *)
sampleIndices[dim_, maxCount_] := If[dim <= maxCount,
  Range[dim],
  Union[
    Range[1, 6],
    Round[Subdivide[7, dim - 4, maxCount - 11]],
    Range[dim - 3, dim]
  ]
];

(* Core scan over one (N, m2, Delta) across a list of couplings gList *)
scanSector[n_, m2_, delta_, gList_, maxSample_] := Module[
  {Hmat, sz1, szN, es, vs, nDegSub, dim, sz1Eig, szNEig, idxList,
   rTildeList, phiDotUnitList, coupledDegList, results = {},
   tolDeg = 10^-10, tolMat = 10^-12},
  {Hmat, sz1, szN} = buildXXZSector[n, m2, 1.0, delta];
  dim = Length[sz1];
  {es, vs, nDegSub} = adaptedEigensystem[Hmat, sz1, szN];
  sz1Eig = vs . (sz1 * Transpose[vs]);
  szNEig = vs . (szN * Transpose[vs]);
  idxList = sampleIndices[dim, maxSample];

  (* Precompute g-independent rTilde_k = g * r_k and unit-g perturbative rate phiDot_k / g^2 *)
  rTildeList = Association[];
  phiDotUnitList = Association[];
  coupledDegList = Association[];

  Do[
    Module[{Ek = es[[k]], maxMel, ratios, cDeg = False, pUnit = 0.0},
      ratios = Table[
        If[m == k, Infinity,
          maxMel = Max[Abs[sz1Eig[[m, k]]], Abs[szNEig[[m, k]]]];
          If[maxMel < tolMat,
            Infinity,
            If[Abs[es[[m]] - Ek] < tolDeg, cDeg = True; 0.0, Abs[es[[m]] - Ek] / maxMel]
          ]
        ],
        {m, 1, dim}
      ];
      rTildeList[k] = Min[ratios];
      coupledDegList[k] = cDeg;
      pUnit = 2.0 * Sum[
        If[m == k || Abs[es[[m]] - Ek] < tolDeg, 0.0,
          Re[sz1Eig[[k, m]] * szNEig[[m, k]]] / (Ek - es[[m]])
        ],
        {m, 1, dim}
      ];
      phiDotUnitList[k] = pUnit;
    ],
    {k, idxList}
  ];

  (* Loop over couplings g *)
  Do[
    Module[{bsys},
      bsys = Table[
        Module[{Ha, eb, vb},
          Ha = Hmat + DiagonalMatrix[gVal * (sA[[a]] * sz1 + sB[[a]] * szN)];
          {eb, vb} = Eigensystem[Ha];
          {eb, vb} (* rows of vb are eigenvectors *)
        ],
        {a, 1, 4}
      ];

      Do[
        Module[{psiK = vs[[k]], Ek = es[[k]], rk, phiPT, ebTracked, phiEx, relRateErr,
                Tmax, Nt = 50, tVec, phisEx, wVec, nonDegMask, wSafe,
                re11, reNN, re1N, im1N, cosM, sinM, m1t, mNt, C11t, CNNt, C1Nt, Phit, Kapt,
                errLmin = 0.0, errAbsG = 0.0, minLex = 0.0, minL2 = 0.0},
          rk = rTildeList[k] / gVal;
          phiPT = (gVal^2) * phiDotUnitList[k];
          ebTracked = Table[
            Module[{eb = bsys[[a, 1]], vb = bsys[[a, 2]], ov},
              ov = Abs[vb . Conjugate[psiK]];
              eb[[First[Ordering[ov, -1]]]]
            ],
            {a, 1, 4}
          ];
          phiEx = ebTracked[[1]] + ebTracked[[4]] - ebTracked[[2]] - ebTracked[[3]];
          relRateErr = If[Abs[phiPT] < 10^-14, 0.0, Abs[phiEx - phiPT] / Abs[phiPT]];

          Tmax = If[Abs[phiPT] < 10^-12, 10000.0, Clip[4.0 * Pi / Abs[phiPT], {500.0, 10000.0}]];
          (* Include both early/mid times and full window up to Tmax *)
          tVec = Union[
            N[Subdivide[0.0, Min[200.0, Tmax], 15]],
            N[Subdivide[0.0, Tmax, Nt]]
          ];

          (* Exact branch wavefunctions at all times in tVec: 4 matrices of shape dim x Length[tVec] *)
          phisEx = Table[
            Module[{eb = bsys[[a, 1]], vb = bsys[[a, 2]], c},
              c = Conjugate[vb] . psiK;
              Transpose[vb] . (Exp[-I * Outer[Times, eb, tVec]] * c)
            ],
            {a, 1, 4}
          ];

          (* Closed-form 2nd-order eigenstate evolution (Slide 28) *)
          wVec = es - Ek;
          nonDegMask = Table[If[m == k || Abs[wVec[[m]]] < tolDeg, 0.0, 1.0], {m, 1, dim}];
          wSafe = Table[If[nonDegMask[[m]] == 0.0, 1.0, wVec[[m]]], {m, 1, dim}];

          re11 = nonDegMask * Abs[sz1Eig[[k, All]]]^2;
          reNN = nonDegMask * Abs[szNEig[[k, All]]]^2;
          re1N = nonDegMask * Re[sz1Eig[[k, All]] * szNEig[[All, k]]];
          im1N = nonDegMask * Im[sz1Eig[[k, All]] * szNEig[[All, k]]];

          cosM = (1.0 - Cos[Outer[Times, wSafe, tVec]]) / (wSafe^2);
          sinM = Sin[Outer[Times, wSafe, tVec]] / (wSafe^2);

          m1t = Re[sz1Eig[[k, k]]] * tVec;
          mNt = Re[szNEig[[k, k]]] * tVec;
          C11t = 2.0 * (re11 . cosM);
          CNNt = 2.0 * (reNN . cosM);
          C1Nt = 2.0 * (re1N . cosM);
          Phit = phiPT * tVec + 2.0 * (gVal^2) * (re1N . sinM);
          Kapt = -2.0 * (gVal^2) * (im1N . cosM);

          (* Vectorized 6 independent pairs {12, 13, 14, 23, 24, 34} across all Nt times at once *)
          Module[{g12, g13, g14, g23, g24, g34,
                  g12c, g13c, g14c, g23c, g24c, g34c},
            g12 = Total[Conjugate[phisEx[[2]]] * phisEx[[1]], {1}];
            g13 = Total[Conjugate[phisEx[[3]]] * phisEx[[1]], {1}];
            g14 = Total[Conjugate[phisEx[[4]]] * phisEx[[1]], {1}];
            g23 = Total[Conjugate[phisEx[[3]]] * phisEx[[2]], {1}];
            g24 = Total[Conjugate[phisEx[[4]]] * phisEx[[2]], {1}];
            g34 = Total[Conjugate[phisEx[[4]]] * phisEx[[3]], {1}];

            (* Second-order closed-form pairs:
               (1,2)=00,01: xi={0,1}, P=1/2, Q=-1/2
               (1,3)=00,10: xi={1,0}, P=1/2, Q=+1/2
               (1,4)=00,11: xi={1,1}, P=0,   Q=0
               (2,3)=01,10: xi={1,-1},P=0,   Q=0
               (2,4)=01,11: xi={1,0}, P=-1/2,Q=-1/2
               (3,4)=10,11: xi={0,1}, P=-1/2,Q=+1/2 *)
            g12c = Exp[Clip[-0.5*(gVal^2)*CNNt, {-80.0, 0.0}] - I*gVal*mNt - 0.5*I*Kapt - 0.5*I*Phit];
            g13c = Exp[Clip[-0.5*(gVal^2)*C11t, {-80.0, 0.0}] - I*gVal*m1t + 0.5*I*Kapt - 0.5*I*Phit];
            g14c = Exp[Clip[-0.5*(gVal^2)*(C11t + 2.0*C1Nt + CNNt), {-80.0, 0.0}] - I*gVal*(m1t + mNt)];
            g23c = Exp[Clip[-0.5*(gVal^2)*(C11t - 2.0*C1Nt + CNNt), {-80.0, 0.0}] - I*gVal*(m1t - mNt)];
            g24c = Exp[Clip[-0.5*(gVal^2)*C11t, {-80.0, 0.0}] - I*gVal*m1t - 0.5*I*Kapt + 0.5*I*Phit];
            g34c = Exp[Clip[-0.5*(gVal^2)*CNNt, {-80.0, 0.0}] - I*gVal*mNt + 0.5*I*Kapt + 0.5*I*Phit];

            errAbsG = Max[
              Max[Abs[Abs[g12] - Abs[g12c]]], Max[Abs[Abs[g13] - Abs[g13c]]],
              Max[Abs[Abs[g14] - Abs[g14c]]], Max[Abs[Abs[g23] - Abs[g23c]]],
              Max[Abs[Abs[g24] - Abs[g24c]]], Max[Abs[Abs[g34] - Abs[g34c]]]
            ];

            Do[
              Module[{ptEx, pt2, lEx, l2},
                (* Build Gam^{T_B} directly without nested Quotient/Mod calls *)
                ptEx = {
                  {1.0, Conjugate[g12[[ti]]], g13[[ti]], g23[[ti]]},
                  {g12[[ti]], 1.0, g14[[ti]], g24[[ti]]},
                  {Conjugate[g13[[ti]]], Conjugate[g14[[ti]]], 1.0, Conjugate[g34[[ti]]]},
                  {Conjugate[g23[[ti]]], Conjugate[g24[[ti]]], g34[[ti]], 1.0}
                };
                pt2 = {
                  {1.0, Conjugate[g12c[[ti]]], g13c[[ti]], g23c[[ti]]},
                  {g12c[[ti]], 1.0, g14c[[ti]], g24c[[ti]]},
                  {Conjugate[g13c[[ti]]], Conjugate[g14c[[ti]]], 1.0, Conjugate[g34c[[ti]]]},
                  {Conjugate[g23c[[ti]]], Conjugate[g24c[[ti]]], g34c[[ti]], 1.0}
                };
                lEx = 0.25 * Min[Eigenvalues[0.5*(ptEx + ConjugateTranspose[ptEx])]];
                l2 = 0.25 * Min[Eigenvalues[0.5*(pt2 + ConjugateTranspose[pt2])]];
                errLmin = Max[errLmin, Abs[lEx - l2]];
                minLex = Min[minLex, lEx];
                minL2 = Min[minL2, l2];
              ],
              {ti, 1, Length[tVec]}
            ];
          ];

          AppendTo[results, <|
            "N" -> n, "M" -> m2/2, "Delta" -> delta, "g" -> gVal,
            "k" -> k, "Ek" -> Ek, "Erel" -> (Ek - es[[1]]) / Max[es[[-1]] - es[[1]], 10^-12],
            "rk" -> rk, "coupledDeg" -> coupledDegList[k],
            "phiPT" -> phiPT, "phiEx" -> phiEx, "relRateErr" -> relRateErr,
            "errLmin" -> errLmin, "errAbsG" -> errAbsG,
            "entEx" -> (minLex < -10^-5), "ent2" -> (minL2 < -10^-5),
            "nDegSub" -> nDegSub
          |>];
        ],
        {k, idxList}
      ];
    ],
    {gVal, gList}
  ];
  results
];

(* Cross-check closed-form Slide 28 formula against Richardson finite-difference extraction on N=10 GS *)
{H10chk, sz1chk, szNchk} = buildXXZSector[10, 0, 1.0, 0.5];
{esChk, vsChk, ndChk} = adaptedEigensystem[H10chk, sz1chk, szNchk];
psi0Chk = vsChk[[1]];
richGam2[tVal_] := Module[{del = 10^-3, K, B1, B2, A1, A2, k1, k2},
  K[ep_] := Module[{phis},
    phis = Table[
      MatrixExp[-I * tVal * SparseArray[H10chk + DiagonalMatrix[ep * 0.1 * (sA[[a]]*sz1chk + sB[[a]]*szNchk)]], psi0Chk],
      {a, 1, 4}
    ];
    Log[Table[Conjugate[phis[[b]]] . phis[[a]], {a, 1, 4}, {b, 1, 4}]]
  ];
  B1 = (K[del] - K[-del])/2.0; B2 = (K[2*del] - K[-2*del])/2.0;
  k1 = (8.0*B1 - B2)/(6.0*del);
  A1 = (K[del] + K[-del])/2.0; A2 = (K[2*del] + K[-2*del])/2.0;
  k2 = (16.0*A1 - A2)/(12.0*del^2);
  Exp[k1 + k2]
];
(* Closed-form at t=350 *)
sz1Echk = vsChk . (sz1chk * Transpose[vsChk]);
szNEchk = vsChk . (szNchk * Transpose[vsChk]);
wC = Drop[esChk - esChk[[1]], 1];
c11C = 2.0 * Total[Abs[Drop[sz1Echk[[1, All]], 1]]^2 * (1 - Cos[wC * 350.0])/(wC^2)];
c1NC = 2.0 * Total[Re[Drop[sz1Echk[[1, All]], 1] * Drop[szNEchk[[All, 1]], 1]] * (1 - Cos[wC * 350.0])/(wC^2)];
phiC = 2.0 * 0.01 * Total[Re[Drop[sz1Echk[[1, All]], 1] * Drop[szNEchk[[All, 1]], 1]] * (-350.0/wC + Sin[wC * 350.0]/(wC^2))];
gamClosed350 = Exp[-0.5 * 0.01 * (xi1Mat^2 * c11C + 2*xi1Mat*xiNMat*c1NC + xiNMat^2 * c11C) - I * phiC * Pmat];
Print["Cross-check closed-form vs Richardson at N=10, t=350: max diff = ",
      ScientificForm[Max[Flatten[Abs[gamClosed350 - richGam2[350.0]]]], 3]];

(* Run Full Scan:
   1) M=0 across all N in {6,8,10,12}, all Delta in {0,0.25,0.5,0.75,1,1.5,2,3}, g in {0.025, 0.05, 0.1, 0.2}
      (full sector for N<=10, stratified 50 for N=12 at g=0.1 and stratified 50 across all g for N=12!)
   2) M=+1 (and M=-1 symmetry verification) across N in {6,8,10}, Delta in {0, 0.5, 1, 2}, g = 0.1 *)
deltaGrid = {0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0};
nGrid = {6, 8, 10, 12};
gGrid = {0.025, 0.05, 0.1, 0.2};

allDataM0 = Flatten[Table[
  Module[{res},
    res = scanSector[nVal, 0, dVal, gGrid, If[nVal <= 10, Infinity, 50]];
    Print["Done M=0, N=", nVal, ", Delta=", dVal, " (", Length[res], " records)"];
    res
  ],
  {nVal, nGrid}, {dVal, deltaGrid}
], 2];

allDataM1 = Flatten[Table[
  scanSector[nVal, 2, dVal, {0.1}, If[nVal <= 10, Infinity, 50]],
  {nVal, {6, 8, 10, 12}}, {dVal, {0.0, 0.5, 1.0, 2.0}}
], 2];
(* Verify M=-1 matches M=+1 at N=8, Delta=0.5, g=0.1 *)
chkMm1 = scanSector[8, -2, 0.5, {0.1}, 56];
chkMp1 = Select[allDataM1, (#N == 8 && #Delta == 0.5) &];
Print["M=+1 vs M=-1 max errLmin discrepancy at N=8, Delta=0.5: ",
      ScientificForm[Max[Abs[(#errLmin & /@ chkMp1) - (#errLmin & /@ chkMm1)]], 3]];

(* --- Compact Summary Tables --- *)
Print["\n=== 1. GROUND STATE vs DELTA AND N (M=0, g=0.1) ==="];
Do[
  gsRows = Select[allDataM0, (#Delta == dVal && #g == 0.1 && #k == 1) &];
  k2Rows = Select[allDataM0, (#Delta == dVal && #g == 0.1 && #k == 2) &];
  Print["Delta = ", dVal, ":"];
  Do[
    gRow = First[Select[gsRows, #N == nVal &]];
    k2Row = First[Select[k2Rows, #N == nVal &]];
    Print["  N=", nVal, ": E1-E0=", ScientificForm[k2Row["Ek"] - gRow["Ek"], 4],
          " | r0=", NumberForm[gRow["rk"], 4],
          " | errLmin=", ScientificForm[gRow["errLmin"], 3],
          " | errAbsG=", ScientificForm[gRow["errAbsG"], 3],
          " | phiPT=", ScientificForm[gRow["phiPT"], 4],
          " | phiEx=", ScientificForm[gRow["phiEx"], 4],
          " | ent(Ex/2nd)=", gRow["entEx"], "/", gRow["ent2"]],
    {nVal, nGrid}
  ],
  {dVal, deltaGrid}
];

Print["\n=== 2. FRACTION OF M=0 EIGENSTATES WITH errLmin < 10^-2 AT g=0.1 ==="];
Do[
  lineStr = "N=" <> ToString[nVal] <> ": ";
  Do[
    sub = Select[allDataM0, (#N == nVal && #Delta == dVal && #g == 0.1) &];
    frac = N[Count[sub, r_ /; r["errLmin"] < 0.01] / Length[sub]];
    fracC1 = N[Count[sub, r_ /; r["rk"] > 10.0] / Length[sub]];
    lineStr = lineStr <> "D=" <> ToString[dVal] <> ":" <> ToString[NumberForm[frac, {3, 2}]] <> "(r>10:" <> ToString[NumberForm[fracC1, {3, 2}]] <> ") ",
    {dVal, deltaGrid}
  ];
  Print[lineStr],
  {nVal, nGrid}
];

Print["\n=== 3. FRACTION WITH errLmin < 10^-2 VS COUPLING g (Delta=0.5 and Delta=2.0, M=0) ==="];
Do[
  Do[
    sub = Select[allDataM0, (#N == nVal && #Delta == dVal) &];
    gsUsed = Union[#g & /@ sub];
    Print["Delta=", dVal, ", N=", nVal, ": ",
      Table[
        With[{s2 = Select[sub, #g == gv &]},
          {gv, N[Count[s2, r_ /; r["errLmin"] < 0.01] / Length[s2]]}
        ],
        {gv, gsUsed}
      ]
    ],
    {nVal, {6, 8, 10, 12}}
  ],
  {dVal, {0.5, 2.0}}
];

Print["\n=== 4. M=+1 vs M=0 COMPARISON AT g=0.1 (N=6,8,10) ==="];
Do[
  Do[
    s0 = Select[allDataM0, (#N == nVal && #Delta == dVal && #g == 0.1) &];
    s1 = Select[allDataM1, (#N == nVal && #Delta == dVal && #g == 0.1) &];
    f0 = N[Count[s0, r_ /; r["errLmin"] < 0.01] / Length[s0]];
    f1 = N[Count[s1, r_ /; r["errLmin"] < 0.01] / Length[s1]];
    Print["N=", nVal, ", Delta=", dVal, ": frac(M=0)=", NumberForm[f0, 3], " vs frac(M=+1)=", NumberForm[f1, 3],
          " | M=+1 GS r0=", NumberForm[First[s1]["rk"], 4], " errLmin=", ScientificForm[First[s1]["errLmin"], 3]],
    {dVal, {0.0, 0.5, 1.0, 2.0}}
  ],
  {nVal, {6, 8, 10}}
];

Print["\n=== 5. ENTANGLEMENT VERDICT AGREEMENT AT g=0.1 (M=0) ==="];
sub01 = Select[allDataM0, #g == 0.1 &];
Print["Total M=0 states tested at g=0.1: ", Length[sub01]];
Print["  r_k > 10 count: ", Count[sub01, r_ /; r["rk"] > 10.0],
      " | max errLmin when r_k > 10: ", ScientificForm[Max[Append[#errLmin & /@ Select[sub01, #rk > 10.0 &], 0]], 3],
      " | verdict mismatches when r_k > 10: ", Count[Select[sub01, #rk > 10.0 &], r_ /; r["entEx"] =!= r["ent2"]]];
Print["  r_k < 2 count: ", Count[sub01, r_ /; r["rk"] < 2.0],
      " | median errLmin when r_k < 2: ", ScientificForm[Median[#errLmin & /@ Select[sub01, #rk < 2.0 &]], 3],
      " | verdict mismatches when r_k < 2: ", Count[Select[sub01, #rk < 2.0 &], r_ /; r["entEx"] =!= r["ent2"]]];

(* Export compact JSON summary to scratch or local data file for pgfplots coordinate generation *)
Export["validity_scan_results.json", <|
  "M0_g01" -> Select[allDataM0, #g == 0.1 &],
  "M0_allg" -> Select[allDataM0, (#Delta == 0.5 || #Delta == 2.0) &],
  "M1_g01" -> allDataM1
|>];

Print["\nTotal elapsed time: ", NumberForm[AbsoluteTime[] - tStartAll, 4], " s"];
Print["=== Validity Scan Complete ==="];

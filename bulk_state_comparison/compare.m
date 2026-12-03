(* Run with wolframscript -file compare.m. The archived grid is the default.
   Set BULK_SAMPLE_STRIDE=25 for a preview on every 25th archived sample. *)
ClearAll["BulkComparison`*"];
Begin["BulkComparison`"];
folder = DirectoryName[ExpandFileName[$InputFileName]];
root = DirectoryName[folder];
cfg = Get[FileNameJoin[{root, "reports", "Phantom_ZZ_N10", "settings.txt"}]];
p = cfg["Model"]; n = p["N"]; dim = 2^n;
If[n != 10 || p["Regime"] != "ZZ" || cfg["BulkChoice"] != "UploadedPhantom" ||
   Max[Abs[Flatten[cfg["InitialEdgeDensityMatrix"]-ConstantArray[1/4,{4,4}]]]]>10^-12,
   Print["This comparison requires the archived N=10 ZZ run with |++> probes."];
   Abort[]];
strideText = Environment["BULK_SAMPLE_STRIDE"];
stride = If[StringQ[strideText] && StringMatchQ[strideText, DigitCharacter..],
   FromDigits[strideText], 1];
If[stride < 1, Abort[]];
times = cfg["Times"][[1 ;; ;; stride]];
out = CreateDirectory[FileNameJoin[{folder, "results-" <>
    DateString[{"Year","Month","Day","-","Hour","Minute","Second"}]}]];
site[op_, k_] := KroneckerProduct @@ ReplacePart[
    ConstantArray[SparseArray[IdentityMatrix[2]], n], k -> SparseArray[op]];
{sx, sy, sz} = Table[Table[site[N[PauliMatrix[q]/2], k], {k,n}], {q,3}];
bulk = p["J"] (Sum[sx[[k]].sx[[k+1]] + sy[[k]].sy[[k+1]] +
    p["Delta"] sz[[k]].sz[[k+1]], {k,n-1}] +
    (sx[[1]] + Cos[p["Phi"]] sx[[-1]] + Sin[p["Phi"]] sy[[-1]])/2);
signs = Tuples[{1,-1},2];
fields = Table[p["g"] (a[[1]] sz[[1]] + a[[2]] sz[[-1]])/2,{a,signs}];
fieldDiagonal=Normal[Diagonal[#]]& /@ fields;
(* Load the uploaded numerical ket without executing the archived workflow. *)
source = Import[FileNameJoin[{root,"xxz_helix_states","XXZ_Phantom_edge_dynamics.m"}],"Text"];
ketText = First[StringCases[Last[StringSplit[source,"10-><|\"Phi\"->",2]],
    "\"UploadedPhantom\"->" ~~ v:("{" ~~ Shortest[__] ~~ "}") :> v,1]];
helix = Normalize[ToExpression[ketText]];
If[Length[helix] != dim || Norm[bulk.helix - 0.875 helix] > 10^-9, Abort[]];
(* Fixed product of independent, uniformly distributed Bloch directions.
   Store seed and spinors for reproduction across implementations. *)
seed = 271828; uniform[] := (seed = Mod[16807 seed,2147483647])/2147483647.;
spinors = Table[With[{u=uniform[], phi=2 Pi uniform[]},
    {Sqrt[u], Exp[I phi] Sqrt[1-u]}],{n}];
product[v_] := Flatten[KroneckerProduct @@ v];
states = <|"Helix"->helix, "RandomProduct"->product[spinors],
   "PolarizedZ"->UnitVector[dim,1],
   "NeelZ"->UnitVector[dim,1+FromDigits[Table[Mod[k-1,2],{k,n}],2]]|>;
Put[<|"Model"->p,"EdgeState"->cfg["InitialEdgeDensityMatrix"],"Stride"->stride,
  "RandomSeed"->271828,"RandomSpinors"->spinors|>,FileNameJoin[{out,"inputs.wl"}]];
(* Eigenvectors are rows as returned by Eigensystem. Solve the same four
   conditional Hamiltonians once for all initial states. *)
spectra = Eigensystem[Normal[N[bulk+#]]] & /@ fields;
gBasis = {{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}}/2.;
pt[m_] := ArrayReshape[Transpose[ArrayReshape[m,{2,2,2,2}],{1,4,3,2}],{4,4}];
pairs = Subsets[Range[4],{2}]; tags = {"00","01","10","11"};
pairNames = (StringJoin@@Riffle[tags[[#]],"_"])& /@ pairs;
headers = Join[{"Time","Negativity","MinPPT","BulkReturn","FullReturn","MinOverlap",
   "Rate1Active","Rate2Active","Rate3Active","Jzz","PPTSlopeH","PPTSlopeD","SlopeResidual"},
   ("Return_"<>#)& /@ tags, ("ReGamma_"<>#)& /@ pairNames, ("ImGamma_"<>#)& /@ pairNames];
row[t_, branches_, psi_] := Module[{gamma,rho,velocity,dgamma,eta,h,d,
    rates,vals,vecs,index,w,partH,partD,expect,return,minOverlap,gap},
  gamma=branches.ConjugateTranspose[branches]; rho=gamma/4;
  (* The common bulk Hamiltonian cancels from the derivative of each overlap. *)
  velocity=-I fieldDiagonal branches;
  dgamma=velocity.ConjugateTranspose[branches]+branches.ConjugateTranspose[velocity];
  (* Two qubits are entangled iff their partial transpose has a negative
     eigenvalue. For a simple minimum w, its slope is <w|(d rho/dt)^TB|w>.
     The two projected terms give additive instantaneous slopes on this trajectory. *)
  {vals,vecs}=Eigensystem[pt[rho]]; index=First[Ordering[vals,1]]; w=vecs[[index]];
  gap=Subtract@@Reverse[Take[Sort[vals],2]];
  (* BulkReturn = <psi|rho_E(t)|psi> and FullReturn is the squared
     overlap with the full initial state |++> tensor |psi>. *)
  return=branches.Conjugate[psi]; minOverlap=Min[Abs[Flatten[gamma]]];
  Join[{t,Total[Clip[-vals,{0,Infinity}]],vals[[index]],Mean[Abs[return]^2],
      Abs[Mean[return]]^2,minOverlap},
    If[minOverlap<10^-8,ConstantArray[Missing["IllConditioned"],7],
      eta=dgamma/gamma; h=-(Mean /@ Im[eta]); d=Transpose[gBasis].eta.gBasis;
      rates=Sort[Eigenvalues[(d+ConjugateTranspose[d])/2]];
      partH=-I Outer[Subtract,h,h] rho;
      (* Evaluate the canonical dissipator directly in its fixed basis. *)
      With[{k=gBasis.d.Transpose[gBasis]},
        partD=(k-Outer[Plus,Diagonal[k],Diagonal[k]]/2) rho];
      expect[m_]:=Re[Conjugate[w].pt[m].w];
      Join[rates,{Last[Transpose[gBasis].h]},
        If[gap>10^-9,{expect[partH],expect[partD]},ConstantArray[Missing["Degenerate"],2]],
        {Max[Abs[Flatten[dgamma/4-partH-partD]]]}]],
    Abs[return]^2,Re[Extract[gamma,pairs]],Im[Extract[gamma,pairs]]]];
(* Refine sign-changing PPT roots from fresh conditional states. Filter the
   degenerate product-state origin using the same 10^-8 detection tolerance. *)
branchesAt[t_] := Table[(coeff[[a]] Exp[-I t spectra[[a,1]]]).spectra[[a,2]],{a,4}];
atTime[t_, psi_] := row[t,branchesAt[t],psi];
crossing[left_,right_,psi_] := Module[{lo=left[[1]],hi=right[[1]],mid,sign=Sign[left[[3]]],
   b,g,q,eta,w,values,vectors,result,derivative,pairSlopes},
  Do[mid=(lo+hi)/2;
    If[Sign[atTime[mid,psi][[3]]]==sign,lo=mid,hi=mid],{24}];
  mid=(lo+hi)/2; b=branchesAt[mid]; result=row[mid,b,psi];
  If[result[[6]]<10^-8 || MissingQ[result[[11]]],
    Return[Join[result,ConstantArray[Missing["UndefinedSlope"],2+Length[pairs]]]]];
  g=b.ConjugateTranspose[b];
  q=(-I fieldDiagonal b).ConjugateTranspose[b];
  derivative=q+ConjugateTranspose[q]; eta=derivative/g;
  {values,vectors}=Eigensystem[pt[g/4]]; w=vectors[[First[Ordering[values,1]]]];
  (* In the Schur description, Re[eta] changes the overlap magnitude
     and Im[eta] changes its phase. Both contributions include all six pairs. *)
  pairSlopes=Table[With[{v=Extract[derivative,pair]/4},
      Re[Conjugate[w].pt[Normal[SparseArray[
        {pair->v,Reverse[pair]->Conjugate[v]},{4,4}]]].w]],{pair,pairs}];
  Join[result,(Re[Conjugate[w].pt[g #/4].w]& /@ {Re[eta],I Im[eta]}),pairSlopes]];
Do[
 psi=states[name]; coeff=Table[Conjugate[spectra[[a,2]]].psi,{a,4}];
 records=Join@@Table[
   branchBatch=Table[With[{e=spectra[[a,1]],v=spectra[[a,2]],c=coeff[[a]]},
     ((c Exp[-I # e])& /@ batch).v],{a,4}];
   (* Reorder (branch,time,component) into groups of four vectors per time. *)
   MapThread[row[#1,#2,psi]&,{batch,Transpose[branchBatch,{2,1,3}]}],
   {batch,Partition[times,UpTo[64]]}];
 Export[FileNameJoin[{out,name<>".csv"}],Prepend[records,headers]];
 If[name=="Helix",
   (* Compare the observed 01/10 overlap with interference of the eight most
      populated eigenstates in each conditional Hamiltonian. Keep the original
      amplitudes: the projection is deliberately not renormalized. *)
   keepA=Ordering[Abs[coeff[[2]]],-8]; keepB=Ordering[Abs[coeff[[3]]],-8];
   energiesA=spectra[[2,1,keepA]]; energiesB=spectra[[3,1,keepB]];
   gaps=Transpose[Outer[Subtract,energiesA,energiesB]];
   weights=Outer[Times,Conjugate[coeff[[3,keepB]]],coeff[[2,keepA]]] *
      (Conjugate[spectra[[3,2,keepB]]].Transpose[spectra[[2,2,keepA]]]);
   spectrumRows=Flatten[Table[{energiesB[[i]],energiesA[[j]],gaps[[i,j]],
       Re[weights[[i,j]]],Im[weights[[i,j]]]},{i,8},{j,8}],1];
   Export[FileNameJoin[{out,"Helix_branch_spectrum.csv"}],
     Prepend[spectrumRows,{"Energy10","Energy01","Frequency01minus10","CoefficientRe","CoefficientIm"}]];
   approx=(Exp[-I # Flatten[gaps]].Flatten[weights])& /@ times;
   exact=records[[All,First@FirstPosition[headers,"ReGamma_01_10"]]]+
       I records[[All,First@FirstPosition[headers,"ImGamma_01_10"]]];
   spectrumPlotPoints=Union[Range[1,Length[times],Max[1,Ceiling[Length[times]/2500]]],
     Ordering[Abs[exact],1],{Length[times]}];
   Export[FileNameJoin[{out,"Helix_branch_spectrum.pdf"}],Grid[{{ListLinePlot[
     (Transpose[{times,Abs[#]}][[spectrumPlotPoints]]& /@ {exact,approx}),
     PlotLegends->{"Exact","Eight eigenstates per branch"},Frame->True,
     FrameLabel->{"Jt","Abs[Gamma(01,10)]"},PlotRange->All,ImageSize->600]}}]];
   Export[FileNameJoin[{out,"Helix_spectrum_check.csv"}],{
      {"Weight01","Weight10","MagnitudeCorrelation","ComplexRMSError"},
      {Total[Abs[coeff[[2,keepA]]]^2],Total[Abs[coeff[[3,keepB]]]^2],
       Correlation[Abs[exact],Abs[approx]],Sqrt[Mean[Abs[exact-approx]^2]]}}]];
 brackets=Select[Partition[records,2,1],
    (Min[#[[All,3]]]<-10^-8 && Max[#[[All,3]]]>0)&];
 Export[FileNameJoin[{out,name<>"_crossings.csv"}],
   Prepend[(crossing[#[[1]],#[[2]],psi]& /@ brackets),
     Join[headers,{"PPTSlopeOverlapMagnitudes","PPTSlopeOverlapPhases"},
       ("PPTSlope_"<>#)& /@ pairNames]]];
 (* Retain local extrema in the figures; CSVs contain every archived time. *)
 plotSeries[col_] := Join@@Table[With[{points=Select[bin,NumericQ[Last[#]]&]},
    If[points=={},{},SortBy[DeleteDuplicates[Join[{First[points],Last[points]},
      MinimalBy[points,Last,1],MaximalBy[points,Last,1]]],First]]],
    {bin,Partition[records[[All,{1,col}]],UpTo[Max[1,Ceiling[Length[times]/1200]]]]}];
 panels=Table[ListLinePlot[plotSeries /@ cols,
    PlotLegends->headers[[cols]],PlotRange->All,Frame->True,FrameLabel->{"t",None},
    ImageSize->470],{cols,{{2},{4,5},{6},{7,8,9},{10},{11,12}}}];
 Export[FileNameJoin[{out,name<>"_diagnostics.pdf"}],Grid[Partition[panels,2]]];
 Print[name," peak negativity ",Max[records[[All,2]]]],
 {name,Keys[states]}];
(* Transverse magnetization projected onto the initial helix. Its modulus
   measures retained helical order and its argument measures global rotation.
   The bulk marginal is the equally weighted mixture of the four branches. *)
helixOrder = -2/n Sum[Exp[-I (k-2) p["Gamma"]] (sx[[k]]+I sy[[k]]),{k,n}];
orderTimes=cfg["Times"][[1;; ;;25]];
Do[
 psi=states[name]; coeff=Table[Conjugate[spectra[[a,2]]].psi,{a,4}];
 orderRows=Join@@Table[
   conditional=Table[
     branch=((coeff[[a]] Exp[-I # spectra[[a,1]]])& /@ batch).spectra[[a,2]];
     Total[Conjugate[branch] Transpose[helixOrder.Transpose[branch]],{2}],
     {a,4}];
   meanOrder=Mean[conditional];
   Transpose[Join[{batch,Re[meanOrder],Im[meanOrder],Abs[meanOrder]},
     Re[conditional],Im[conditional]]],
   {batch,Partition[orderTimes,UpTo[64]]}];
 Export[FileNameJoin[{out,name<>"_helix_order.csv"}],
   Prepend[orderRows,Join[{"Time","ReHelixOrder","ImHelixOrder","AbsHelixOrder"},
     ("ReOrder_"<>#)& /@ tags,("ImOrder_"<>#)& /@ tags]]];
 Export[FileNameJoin[{out,name<>"_helix_order.pdf"}],Grid[{{ListLinePlot[
   Table[orderRows[[All,{1,k}]],{k,{2,3,4}}],PlotLegends->{"Real","Imaginary","Magnitude"},
   Frame->True,FrameLabel->{"Jt","Projected helical order"},PlotRange->All,ImageSize->600]}}]],
 {name,Keys[states]}];
End[];

(* Full phase-resummed linear-spin orbits, synchronized in coordinate time.
   For ISSO the zero-spin comparison is at r0, not the shifted reference R. *)
Begin["Spherical3DCompute`"];
root=DirectoryName[$InputFileName];out=FileNameJoin[{root,"Data"}];
If[!DirectoryQ[out],CreateDirectory[out]];
Get[FileNameJoin[{root,"..","Package","SphericalOrbits.wl"}]];
(* Editable presentation parameters. *)
a=9/10;xg=7/10;p=10;qsParallel=1/10;polarPeriods=3;wp=50;
plotIntervals=1500;rawPerPeriod=800;
checks={};check[name_,value_]:=AppendTo[checks,<|"Name"->name,"Passed"->TrueQ[value]|>];
xyz[r_,z_,phi_]:={r Sqrt[1-z^2]Cos[phi],r Sqrt[1-z^2]Sin[phi],r z};
panelData=Table[
 Print["Computing ",kind," full trajectories..."];
 orbit=If[kind==="Stable",SphericalOrbits`SphericalOrbit[a,p,xg,WorkingPrecision->wp],
  SphericalOrbits`SphericalISSO[a,xg,qsParallel,ReferenceGauge->"ISSOAligned",WorkingPrecision->wp]];
 If[!AssociationQ[orbit],Print["Orbit initialization failed."];Abort[]];
 d=orbit["Data"];co=Lookup[d,"CoefficientData",d];
 tend=N[2Pi polarPeriods co["UpsilonTg"]/co["UpsilonWg"],wp];
 qmax=N[2Pi polarPeriods 23/20,wp];rawIntervals=Ceiling[rawPerPeriod polarPeriods 23/20];
 curves=Association@Table[
   s0=sp;freq=d["UpsilonWg"]+s0 d["dUpsilonW"];
   qgrid=N[Subdivide[0,qmax,rawIntervals],wp];
   raw=Table[tr=SphericalOrbits`OrbitTrajectory[orbit,q/freq,s0];{tr["t"],q},{q,qgrid}];
   check[kind<>" monotonic time qsParallel="<>ToString[sp],Min[Differences[raw[[All,1]]]]>0];
   check[kind<>" sufficient time coverage qsParallel="<>ToString[sp],Last[raw][[1]]>tend];
   inv=Interpolation[raw,InterpolationOrder->3];
   residuals=Table[tt=tend f;q=inv[tt];
     Abs[SphericalOrbits`OrbitTrajectory[orbit,q/freq,s0]["t"]-tt],
     {f,N[{0,1/79,1/13,3/17,2/7,1/3,7/15,1/2,8/13,5/7,4/5,13/15,17/19,1},wp]}];
   check[kind<>" time inversion qsParallel="<>ToString[sp],Max[residuals]<10^-8 Max[1,tend]];
   rows=Table[tt=N[tend j/plotIntervals,wp];q=inv[tt];lambda=q/freq;
     tr=SphericalOrbits`OrbitTrajectory[orbit,lambda,s0];point=xyz@@Lookup[tr,{"r","z","phi"}];
     Join[{tt,lambda,q},Lookup[tr,{"r","z","phi"}],point],{j,0,plotIntervals}];
   check[kind<>" finite real trajectory qsParallel="<>ToString[sp],
     MatrixQ[rows,NumberQ] && Max[Abs[Im[rows]]]<10^-35];
   check[kind<>" outside horizon qsParallel="<>ToString[sp],Min[rows[[All,4]]]>1+Sqrt[1-a^2]];
   check[kind<>" polar range qsParallel="<>ToString[sp],Max[Abs[rows[[All,5]]]]<1];
   check[kind<>" Cartesian radius qsParallel="<>ToString[sp],
     Max[Abs[(Total[#^2]& /@ rows[[All,7;;9]])-rows[[All,4]]^2]]<10^-35];
   If[sp===0,check[kind<>" zero-spin radius is true geodesic radius",
     Max[Abs[rows[[All,4]]-co["p"]]]<10^-35]];
   label=If[sp===0,"Geodesic","Spinning"];
   label-><|"qsParallel"->s0,"Rows"->N[rows,MachinePrecision],
     "TimeInversionMaxResidual"->Max[residuals],"RadiusRange"->MinMax[rows[[All,4]]],
     "ZRange"->MinMax[rows[[All,5]]],"InitialPoint"->First[rows][[7;;9]],
     "FinalPoint"->Last[rows][[7;;9]],"FinalPhase"->Last[rows][[3]]|>,
   {sp,{0,qsParallel}}];
 separation=MapThread[Norm[#1-#2]&,{curves["Spinning"]["Rows"][[All,7;;9]],curves["Geodesic"]["Rows"][[All,7;;9]]}];
 fractional=qsParallel Lookup[d,{"dUpsilonW","dUpsilonT","dUpsilonPhi"}]/Lookup[d,{"UpsilonWg","UpsilonTg","UpsilonPhig"}];
 sampleValues=SphericalOrbits`OrbitValues[orbit,N[#,wp]]& /@ Subdivide[0,2Pi,160];
 localDr=Max[Abs[qsParallel (Lookup[sampleValues,"dr"]-d["MeanDr"])]];
 localDz=Max[Abs[qsParallel Lookup[sampleValues,"dz"]]];
 check[kind<>" corrected frequencies positive",Min[Lookup[d,{"UpsilonWg","UpsilonTg","UpsilonPhig"}]+
   qsParallel Lookup[d,{"dUpsilonW","dUpsilonT","dUpsilonPhi"}]]>0];
 If[kind==="ISSO",check["ISSO mean shift included",Abs[d["R"]-co["p"]-qsParallel d["MeanISSOShift"]]<10^-40]];
 Print[kind," radius ranges = ",N[{curves["Geodesic"]["RadiusRange"],curves["Spinning"]["RadiusRange"]},8],
   "; max separation = ",Max[separation]];
 <|"Kind"->kind,"a"->a,"xg"->xg,"qsParallel"->qsParallel,"GeodesicRadius"->co["p"],
   "SpinningMeanRadius"->Lookup[d,"R",d["p"]],"CoordinateTimeEnd"->tend,
   "GeodesicPolarPeriods"->polarPeriods,"Curves"->curves,
   "MaxEqualTimeSeparation"->Max[separation],"FinalEqualTimeSeparation"->Last[separation],
   "FractionalMinoFrequencyChanges"->fractional,"MaxLocalRadialShift"->localDr,
   "MaxLocalPolarShift"->localDz,"HorizonRadius"->1+Sqrt[1-a^2]|>,
 {kind,{"Stable","ISSO"}}];
result=<|"Parameters"-><|"a"->a,"xg"->xg,"pStable"->p,"qsParallel"->qsParallel|>,
 "Representation"->"Full phase-resummed linear-spin trajectories, equal coordinate-time endpoints; auxiliary spherical Cartesian coordinates",
 "PackageVersion"->SphericalOrbits`Private`$packageVersion,"WorkingPrecision"->wp,
 "PlotIntervals"->plotIntervals,"RawPerPolarPeriod"->rawPerPeriod,
 "Panels"->panelData,"Checks"->checks,"Passed"->Count[Lookup[checks,"Passed"],True],
 "Failed"->Count[Lookup[checks,"Passed"],False]|>;
If[result["Failed"]>0,Print[Select[checks,!#["Passed"]&]];Abort[]];
Put[result,FileNameJoin[{out,"Trajectories.wl"}]];
Print["3D sampling checks passed: ",result["Passed"]];
End[];


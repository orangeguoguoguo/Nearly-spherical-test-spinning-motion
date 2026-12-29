(* High-precision checks and the fixed-phase data for the ISSO correction figure. *)
Begin["ISSOAlignedValidation`"];
root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"..","Package","SphericalOrbits.wl"}]];
wp=65;
checks={};
check[name_,condition_]:=AppendTo[checks,<|"Name"->name,"Passed"->TrueQ[condition]|>];
maxAbs[values_]:=Max[Abs[Flatten[values]]];
tol=10^-35;
cases=Table[
 {a,xg,qsParallel}=parameters;
 dh=SphericalOrbits`SphericalISSO[a,xg,qsParallel,WorkingPrecision->wp];
 aligned=SphericalOrbits`SphericalISSO[a,xg,qsParallel,
   SphericalOrbits`ReferenceGauge->"ISSOAligned",WorkingPrecision->wp];
 If[!AssociationQ[dh] || !AssociationQ[aligned],Abort[]];
 d=dh["Data"];n=aligned["Data"];mu=d["MeanISSOShift"];
 slopes=mu Lookup[d,{"dVtrdr","dVphirdr"}]/d["UpsilonWg"];
 check["Reference labels and common mean radius",
   maxAbs[{n["p"]-n["r0"],d["p"]-d["R"],d["R"]-n["R"],n["R"]-n["p"]-qsParallel mu}]<tol];
 check["Constants and polar frequency coefficient",
   maxAbs[Lookup[n,{"Eg","Lzg","Kg","dE","dLz","dK","dUpsilonW"}]-
   Lookup[d,{"Eg","Lzg","Kg","dE","dLz","dK","dUpsilonW"}]]<tol];
 check["Mean radial correction",Abs[n["MeanDr"]-mu]<tol];
 check["Common full Mino frequencies",
   maxAbs[Lookup[d,{"UpsilonWg","UpsilonTg","UpsilonPhig"}]+qsParallel Lookup[d,{"dUpsilonW","dUpsilonT","dUpsilonPhi"}]-
   Lookup[n,{"UpsilonWg","UpsilonTg","UpsilonPhig"}]-qsParallel Lookup[n,{"dUpsilonW","dUpsilonT","dUpsilonPhi"}]]<tol];
 phases=N[Subdivide[0,6Pi,96],wp];
 fields={"dr","dz","dt","dphi","dtOsc","dphiOsc","dVt","dVphi"};
 phaseError=Max[Table[
   v=SphericalOrbits`OrbitValues[dh,w];u=SphericalOrbits`OrbitValues[aligned,w];
   maxAbs[Lookup[u,fields]-Lookup[v,fields]-Join[{mu,0},w slopes,{0,0},d["UpsilonWg"]slopes]],
   {w,phases}]];
 check["Fixed-phase corrections and velocity shifts",phaseError<tol];
 fixedPhase[v_,ref_]:={ref+qsParallel v["dr"],v["zg"]+qsParallel v["dz"],
   v["tg"]+qsParallel v["dt"],v["phig"]+qsParallel v["dphi"]};
 reconstructionError=Max[Table[
   maxAbs[fixedPhase[SphericalOrbits`OrbitValues[dh,w],d["p"]]-
     fixedPhase[SphericalOrbits`OrbitValues[aligned,w],n["p"]]],{w,phases}]];
 check["Fixed-phase full reconstruction",reconstructionError<tol];
 trajectoryError=Max[Table[
   maxAbs[Values[SphericalOrbits`OrbitTrajectory[dh,w/d["UpsilonWg"],q]]-
     Values[SphericalOrbits`OrbitTrajectory[aligned,w/d["UpsilonWg"],q]]],
   {q,{0,qsParallel,-qsParallel}},{w,phases}]];
 check["Full trajectory at common Mino time with explicit spin override",trajectoryError<tol];
 check["Stored spin matches explicit spin",
   maxAbs[Values[SphericalOrbits`OrbitTrajectory[aligned,1]]-
     Values[SphericalOrbits`OrbitTrajectory[aligned,1,qsParallel]]]<tol];
 If[parameters==={9/10,7/10,1/1000},
   plotRows=Table[Join[{w/Pi},Lookup[SphericalOrbits`OrbitValues[aligned,w],{"dz","dt","dphi"}]],
     {w,N[Subdivide[0,2Pi,480],wp]}];
   Put[<|"a"->a,"xg"->xg,"qsParallel"->qsParallel,"r0"->n["r0"],"R"->n["R"],
     "Rows"->plotRows|>,FileNameJoin[{root,"Data","ISSOCorrections.wl"}]]];
 <|"Parameters"->parameters,"r0"->n["r0"],"R"->n["R"],"CumulativeSlopeShift"->slopes,
   "MaxCoefficientResidual"->phaseError,"MaxFixedPhaseReconstructionResidual"->reconstructionError,
   "MaxTrajectoryResidual"->trajectoryError|>,
 {parameters,{{9/10,7/10,1/1000},{9/10,7/10,1/10},{9/10,1/5,-1/100},{7/10,4/5,1/100}}}];
check["Unknown gauges are rejected",FailureQ[Quiet[SphericalOrbits`SphericalISSO[9/10,7/10,
  SphericalOrbits`ReferenceGauge->"Unknown"],SphericalOrbits`SphericalISSO::gauge]]];
report=<|"Passed"->Count[Lookup[checks,"Passed"],True],"Failed"->Count[Lookup[checks,"Passed"],False],
 "Cases"->cases,"Checks"->checks|>;
stream=OpenWrite[FileNameJoin[{root,"Data","ISSOAlignedChecks.json"}]];
WriteString[stream,ExportString[N[report],"RawJSON"]];Close[stream];
Print[N[report]];
If[report["Failed"]>0,Abort[]];
End[];

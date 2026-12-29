(* Regression and consistency checks for the 0.2 DH ISSO representation.
   previous_results.wl is an immutable numerical fixture from package 0.1.0.
   This checks the change of reference, not independent physical marginal stability. *)
root=DirectoryName[$InputFileName];
Get[FileNameJoin[{root,"..","Package","SphericalOrbits.wl"}]];
fixture=Get[FileNameJoin[{root,"Data","PriorValidation","DHRegressionFixture.wl"}]];
angles=fixture["Angles"];checks={};maxOrdinary=0;maxReconstruction=0;maxTrajectory=0;maxMean=0;
assert[name_,condition_]:=AppendTo[checks,<|"Name"->name,"Passed"->TrueQ[condition]|>];
error[v_]:=Max[Abs[Flatten[{v}]]];
Do[
 o=SphericalOrbit@@sample["Parameters"];d=o["Data"];old=sample["Data"];
 fields={"Eg","Lzg","Kg","dE","dLz","dK","w2s","w3s","w34s",
   "UpsilonWg","UpsilonTg","UpsilonPhig","dUpsilonW","dUpsilonT","dUpsilonPhi"};
 er=error[Lookup[d,fields]-Lookup[old,fields]];maxOrdinary=Max[maxOrdinary,er];
 assert["ordinary constants and frequencies "<>ToString[sample["Parameters"]],er<10^-34];
 Do[
  actual=OrbitValues[o,angles[[j]]];expected=sample["Values"][[j]];
  er=error[Lookup[actual,Keys[expected]]-Values[expected]];maxOrdinary=Max[maxOrdinary,er];
  assert["ordinary phase values "<>ToString[{sample["Parameters"],j}],er<10^-34],
 {j,Length[angles]}];
 er=error[Values[OrbitTrajectory[o,1/5,1/1000]]-Values[sample["Trajectory"]]];
 maxOrdinary=Max[maxOrdinary,er];assert["ordinary trajectory",er<10^-34],
{sample,fixture["Ordinary"]}];

Do[
 {aa,xx}=sample["Parameters"];old=sample["Data"];
 oldMu=old["MeanDr"];
 Do[
  o=SphericalISSO[aa,xx,ss,WorkingPrecision->65];
  assert["ISSO construction "<>ToString[{aa,xx,ss}],AssociationQ[o]];
  If[!AssociationQ[o],Print["ISSO construction failure ",InputForm[{aa,xx,ss,o}]];Continue[]];d=o["Data"];co=d["CoefficientData"];
  assert["coefficient radius r0",Abs[d["r0"]-old["p"]]<10^-34];
  assert["mean ISSO shift preserved",Abs[d["MeanISSOShift"]-oldMu]<10^-34];
  assert["reference radius",Abs[d["p"]-d["r0"]-ss d["MeanISSOShift"]]<10^-34];
  assert["no division by radial curvature",And@@(SphericalOrbits`Private`finiteRealQ /@
    Lookup[d,{"dE","dLz","dK","dUpsilonW","dUpsilonT","dUpsilonPhi","RadialConstant"}])];
  assert["constants retained at r0",error[Lookup[d,{"Eg","Lzg","Kg","dE","dLz","dK"}]-
    Lookup[old,{"Eg","Lzg","Kg","dE","dLz","dK"}]]<10^-34];
  assert["w1s removed before evaluation",d["w1s"]===0];
  assert["stored radial mean",Abs[d["MeanDr"]]<10^-34];
  mean=NIntegrate[o["dr"][phase],{phase,0,Pi/2},WorkingPrecision->48,
    AccuracyGoal->30,PrecisionGoal->30]/(Pi/2);
  maxMean=Max[maxMean,Abs[mean]];assert["independent radial mean",Abs[mean]<10^-28];
  assert["frequency repartition t",Abs[d["UpsilonTg"]+ss d["dUpsilonT"]-
    old["UpsilonTg"]-ss old["dUpsilonT"]]<10^-32];
  assert["frequency repartition phi",Abs[d["UpsilonPhig"]+ss d["dUpsilonPhi"]-
    old["UpsilonPhig"]-ss old["dUpsilonPhi"]]<10^-32];
  assert["background radial frequency not misreported as stable",MissingQ[d["UpsilonRg"]]];
  Do[
   v=OrbitValues[o,angles[[j]]];before=sample["Values"][[j]];
   er=error[Lookup[v,{"drFromR0","dtFromR0","dphiFromR0"}]-Lookup[before,{"dr","dt","dphi"}]];
   maxReconstruction=Max[maxReconstruction,er];assert["original r0 decomposition reconstructed",er<10^-32];
   assert["centered dr",Abs[v["dr"]-before["dr"]+oldMu]<10^-32];
   assert["polar and oscillatory corrections preserved",
     error[Lookup[v,{"dz","dw","dtOsc","dphiOsc"}]-Lookup[before,{"dz","dw","dtOsc","dphiOsc"}]]<10^-32];
   assert["finite ISSO state",And@@(SphericalOrbits`Private`finiteRealQ /@ Values[v])];
   assert["closure and OrbitValues agree",error[{o["dr"][angles[[j]]]-v["dr"],
     o["tg"][angles[[j]]]-v["tg"],o["dtFromR0"][angles[[j]]]-v["dtFromR0"]}]<10^-32],
  {j,Length[angles]}];
  quarter=OrbitValues[o,Pi/2];
  assert["quarter frequency uses coefficient background at r0",
    Abs[d["dUpsilonT"]-co["UpsilonTg"]/co["UpsilonWg"]d["dUpsilonW"]-
      2co["UpsilonWg"]/Pi quarter["dt"]]<10^-32];
  assert["spin override updates R",error[Values[OrbitTrajectory[o,1/5,-ss]]-
    Values[OrbitTrajectory[SphericalISSO[aa,xx,-ss,WorkingPrecision->65],1/5]]]<10^-32],
 {ss,{0,1/1000,-1/1000}}];
 Do[
  ss={1/1000,-1/1000}[[si]];
  o=SphericalISSO[aa,xx,ss,WorkingPrecision->65];
  Do[
   lam={0,1/5,1,2}[[li]];
   trajectory=OrbitTrajectory[o,lam];before=sample["Trajectories"][[si,li]];
   er=error[Values[trajectory]-Values[before]];maxTrajectory=Max[maxTrajectory,er];
   assert["physical trajectory unchanged by reference split",er<10^-32];
   assert["two-argument coefficient constructor plus spin override",
     error[Values[OrbitTrajectory[SphericalISSO[aa,xx,WorkingPrecision->65],lam,ss]]-
       Values[trajectory]]<10^-32],
  {li,4}],
 {si,2}];
 Print["PASS ISSO parameters ",{aa,xx}],
{sample,fixture["ISSO"]}];

assert["machine-precision ISSO input",AssociationQ[SphericalISSO[0.9,0.7,0.001]]];
assert["no artificial precision for machine spin",FailureQ[Quiet[SphericalISSO[9/10,7/10,0.001,WorkingPrecision->50]]]];
assert["complex spin rejected",FailureQ[Quiet[SphericalISSO[9/10,7/10,I/1000]]]];
assert["negative L-aE ISSO branch accepted",AssociationQ[SphericalISSO[9/10,1/20,1/1000]]];
assert["reference beyond domain rejected",FailureQ[Quiet[SphericalISSO[9/10,7/10,10]]]];
assert["ordinary stable-domain guard retained",FailureQ[Quiet[SphericalOrbit[9/10,2,7/10]]]];
report=<|"PackageVersion"->SphericalOrbits`Private`$packageVersion,"Checks"->Length[checks],
 "AllPassed"->And@@Lookup[checks,"Passed"],"Failures"->Select[checks,!#Passed&],
 "MaxOrdinaryRegressionDifference"->N[maxOrdinary,MachinePrecision],
 "MaxOriginalDecompositionDifference"->N[maxReconstruction,MachinePrecision],
 "MaxPhysicalTrajectoryDifference"->N[maxTrajectory,MachinePrecision],
 "MaxRadialMeanByQuadrature"->N[maxMean,MachinePrecision],
 "Scope"->"Implementation regression, zero-mean DH split and linear-order reconstruction; not an independent physical marginal-stability proof"|>;
stream=OpenWrite[FileNameJoin[{root,"Data","DHRegression.json"}],CharacterEncoding->"UTF-8"];
WriteString[stream,ExportString[report,"RawJSON"]];Close[stream];Print[report];
If[$FrontEnd===Null,Quit[If[report["AllPassed"],0,1]]];

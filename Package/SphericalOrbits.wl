(* ::Package:: *)
(* Source notebook SHA256: 68b56e67ee8705535ff9caf7fb3d5a03b46e66ca5cc6f064fb6c2a1d8e9518aa *)
(* DH spherical orbits, parallel spin, M=1. Source: testspherical.nb, 2026-10-22.
   All dE, dr, dt, ... are coefficients of q s_parallel.
   Background: BHPT KerrGeodesics. No xAct or derivation notebook is evaluated.
   Public API: SphericalOrbit, SphericalISSO, OrbitValues, OrbitTrajectory. *)

BeginPackage["SphericalOrbits`"];
(* Permit reloading over 0.1.x in an existing notebook kernel. *)
Clear[SphericalOrbit,SphericalISSO,OrbitValues,OrbitTrajectory,ReferenceGauge];
SphericalOrbit::usage = "SphericalOrbit[a,p,x] initializes a stable DH spherical orbit (M=1, e=0, 0<a<1, 0<x<1). Use orbit[\"dr\"][omega], orbit[\"dtOsc\"][omega], etc. WorkingPrecision->Automatic respects the input precision.";
SphericalISSO::usage = "SphericalISSO[a,x,qsParallel] initializes a spinning ISSO through first order in q s_parallel. ReferenceGauge selects the DH reference at the physical mean radius or the ISSO-aligned reference at r0. Omitting qsParallel sets it to zero.";
ReferenceGauge::usage = "ReferenceGauge is an option for SphericalISSO. Use \"DH\" (default) or \"ISSOAligned\".";
OrbitValues::usage = "OrbitValues[orbit,omega] returns the background and unit-spin corrections at fixed uniform polar phase omega. omega=0 starts at z=0 with increasing z.";
OrbitTrajectory::usage = "OrbitTrajectory[orbit,lambda,qsParallel] returns r,z,t,phi at Mino time lambda with the linear correction included in the phase frequency. Omitting qsParallel uses the stored q s_parallel for ISSO and zero for ordinary orbits.";
SphericalOrbit::dependency = "KerrGeodesics could not be loaded. Install it, or keep Dependencies/KerrGeodesics beside this .wl file.";
SphericalOrbit::domain = "This implementation uses 0<a<1, 0<x<1 and a stable spherical background p>pISSO. Use SphericalISSO[a,x] for the dedicated ISSO branch.";
SphericalOrbit::precision = "Requested precision exceeds the precision of the input. Use exact inputs such as 9/10, or genuine arbitrary-precision inputs.";
SphericalOrbit::failure = "Initialization did not produce finite real data. Details: `1`.";
Options[SphericalOrbit] = {WorkingPrecision -> Automatic};
Options[SphericalISSO] = Join[Options[SphericalOrbit],{ReferenceGauge->"DH"}];
SphericalISSO::spin = "The spin parameter q s_parallel must be a finite real number.";
SphericalISSO::gauge = "ReferenceGauge must be \"DH\" or \"ISSOAligned\". Received `1`.";
SphericalISSO::branch = "Both signs of Lzg-a Eg are supported for 0<x<1. Negative Lzg-a Eg is not the same as retrograde motion.";
SphericalISSO::reference = "The first-order ISSO reference radius is outside the usable domain. Details: `1`.";

Begin["`Private`"];
$packageDirectory = DirectoryName[$InputFileName];
$packageVersion = "0.4.0";

loadKerr[] := Module[{local},
  If[Length[DownValues[KerrGeodesics`ConstantsOfMotion`KerrGeoEnergy]]>0, Return[True]];
  If[PacletFind["KerrGeodesics"] === {},
    local=FileNameJoin[{$packageDirectory,"Dependencies","KerrGeodesics"}];
    If[DirectoryQ[local],PacletDirectoryLoad[local]]
  ];
  Quiet[Check[Needs["KerrGeodesics`"],Null]];
  Length[DownValues[KerrGeodesics`ConstantsOfMotion`KerrGeoEnergy]]>0
];

inputPrecision[values_,requested_] := Module[{available},
  available=Min[(Precision /@ values)/.MachinePrecision->$MachinePrecision];
  If[requested===Automatic,
    Which[available===Infinity,50,available<=$MachinePrecision,MachinePrecision,True,Floor[available]],
    If[!TrueQ[requested===MachinePrecision || (NumericQ[requested] && requested>=16 && requested<=available)],
      Message[SphericalOrbit::precision];$Failed,requested]
  ]
];
finiteRealQ[x_] := NumberQ[x] && TrueQ[Im[x]==0] && FreeQ[x,Indeterminate|_DirectedInfinity];

(* The following four helper definitions are generated from saved scalar formulas.
   Velocity decomposition was verified symbolically before export. *)
(* Scalar velocity coefficients extracted from notebook outputs 18648 and 20393. *)
velocityCoefficients[aa_,rr_,ee_,ll_,bb_,de_,dl_,cr_] := {{(2*aa^4*bb^3*cr*ee - 2*aa^3*bb^3*cr*ll + 2*aa^4*bb^3*de*rr - 2*aa^3*bb^3*dl*rr + 2*aa^4*bb^3*cr*ee*rr - aa^6*ee^2*rr - 2*aa^4*bb^2*ee^2*rr + 2*aa^5*ee*ll*rr + 2*aa^3*bb^2*ee*ll*rr - aa^4*ll^2*rr - 4*aa^2*bb^3*de*rr^2 + aa^4*bb^3*de*rr^2 + 4*aa*bb^3*dl*rr^2 + 2*aa^4*bb*cr*ee*rr^2 - 4*aa^2*bb^3*cr*ee*rr^2 + 4*aa^2*bb^2*ee^2*rr^2 - 2*aa^3*bb*cr*ll*rr^2 + 2*aa*bb^3*cr*ll*rr^2 - 4*aa*bb^2*ee*ll*rr^2 + 2*aa^4*bb*de*rr^3 - 2*aa^3*bb*dl*rr^3 - 2*aa*bb^3*dl*rr^3 + 2*aa^4*bb*cr*ee*rr^3 + 4*aa^2*bb^3*cr*ee*rr^3 - 3*aa^4*ee^2*rr^3 - 4*aa^2*bb^2*ee^2*rr^3 + 2*aa^3*ee*ll*rr^3 + 2*aa*bb^2*ee*ll*rr^3 + aa^2*ll^2*rr^3 - 4*aa^2*bb*de*rr^4 + aa^4*bb*de*rr^4 + 2*aa^2*bb^3*de*rr^4 + 4*aa*bb*dl*rr^4 - 4*aa^2*bb*cr*ee*rr^4 - 6*bb^3*cr*ee*rr^4 + 4*aa^2*ee^2*rr^4 + 4*bb^2*ee^2*rr^4 + 2*aa*bb*cr*ll*rr^4 - 4*aa*ee*ll*rr^4 - 2*bb^3*de*rr^5 - 2*aa*bb*dl*rr^5 + 4*aa^2*bb*cr*ee*rr^5 + 2*bb^3*cr*ee*rr^5 - 3*aa^2*ee^2*rr^5 - 2*bb^2*ee^2*rr^5 + 2*aa^2*bb*de*rr^6 + bb^3*de*rr^6 - 6*bb*cr*ee*rr^6 + 4*ee^2*rr^6 - 2*bb*de*rr^7 + 2*bb*cr*ee*rr^7 - ee^2*rr^7 + bb*de*rr^8)/(bb*(bb^2 + rr^2)*(aa^2 - 2*rr + rr^2)^2), aa^2*de, -((rr*(aa^2*ee - aa*ll + ee*rr^2)*(-(aa^4*ee) + aa^3*ll + 4*aa^2*ee*rr + 2*aa^4*ee*rr - 4*aa*ll*rr - 12*aa^2*ee*rr^2 + 3*aa*ll*rr^2 + 12*ee*rr^3 + 4*aa^2*ee*rr^3 - 11*ee*rr^4 + 2*ee*rr^5))/(aa^2*bb*(aa^2 - 2*rr + rr^2)^2)), (-4*rr^3*(aa^2*ee - aa*ll + ee*rr^2)^2)/(aa^4*bb*(aa^2 - 2*rr + rr^2))}, {(aa*(-(aa^3*bb^3*dl) + 2*aa^2*bb^3*cr*ee - aa^4*bb^2*ee^2 - 2*aa*bb^3*cr*ll + aa^3*bb^2*ee*ll + 2*aa^2*bb^3*de*rr + 2*aa*bb^3*dl*rr - aa^4*ee^2*rr + 2*aa^2*bb^2*ee^2*rr + 2*aa*bb^3*cr*ll*rr + 2*aa^3*ee*ll*rr - 2*aa*bb^2*ee*ll*rr - aa^2*ll^2*rr - 4*bb^3*de*rr^2 - aa^3*bb*dl*rr^2 - aa*bb^3*dl*rr^2 + 2*aa^2*bb*cr*ee*rr^2 - 2*bb^3*cr*ee*rr^2 - 2*aa^2*bb^2*ee^2*rr^2 - 2*aa*bb*cr*ll*rr^2 - aa^3*ee*ll*rr^2 + aa*bb^2*ee*ll*rr^2 + aa^2*ll^2*rr^2 + 2*aa^2*bb*de*rr^3 + 2*bb^3*de*rr^3 + 2*aa*bb*dl*rr^3 + 2*bb^2*ee^2*rr^3 + 2*aa*bb*cr*ll*rr^3 - 4*bb*de*rr^4 - aa*bb*dl*rr^4 - 2*bb*cr*ee*rr^4 - bb^2*ee^2*rr^4 - aa*ee*ll*rr^4 + 2*bb*de*rr^5 + ee^2*rr^5))/(bb*(bb^2 + rr^2)*(aa^2 - 2*rr + rr^2)^2), -((aa^3*bb^2 + aa^4*bb*dl + aa^4*ee*ll - aa^3*ll^2 + aa^3*rr^2 + aa*bb^2*rr^2 + 2*aa^2*bb*dl*rr^2 + aa*ll^2*rr^2 + aa*rr^4 + bb*dl*rr^4 - ee*ll*rr^4)/(bb*(aa^2 + rr^2)^2)), (rr*(aa^8*ee^2 - 2*aa^7*ee*ll + aa^6*ll^2 - aa^6*bb^2*rr - 4*aa^6*ee^2*rr + aa^8*ee^2*rr + 8*aa^5*ee*ll*rr - 4*aa^7*ee*ll*rr - 4*aa^4*ll^2*rr + 3*aa^6*ll^2*rr + 4*aa^4*bb^2*rr^2 + 4*aa^6*ee^2*rr^2 + 2*aa^5*ee*ll*rr^2 - 6*aa^4*ll^2*rr^2 - aa^6*rr^3 - 4*aa^2*bb^2*rr^3 - 3*aa^4*bb^2*rr^3 - 12*aa^4*ee^2*rr^3 + 4*aa^6*ee^2*rr^3 + 8*aa^3*ee*ll*rr^3 - 12*aa^5*ee*ll*rr^3 + 4*aa^2*ll^2*rr^3 + 6*aa^4*ll^2*rr^3 + 4*aa^4*rr^4 + 8*aa^2*bb^2*rr^4 + 6*aa^4*ee^2*rr^4 + 10*aa^3*ee*ll*rr^4 - 7*aa^2*ll^2*rr^4 - 4*aa^2*rr^5 - 3*aa^4*rr^5 - 4*bb^2*rr^5 - 3*aa^2*bb^2*rr^5 - 12*aa^2*ee^2*rr^5 + 6*aa^4*ee^2*rr^5 - 12*aa^3*ee*ll*rr^5 + 3*aa^2*ll^2*rr^5 + 8*aa^2*rr^6 + 4*bb^2*rr^6 + 4*aa^2*ee^2*rr^6 + 6*aa*ee*ll*rr^6 - 4*rr^7 - 3*aa^2*rr^7 - bb^2*rr^7 - 4*ee^2*rr^7 + 4*aa^2*ee^2*rr^7 - 4*aa*ee*ll*rr^7 + 4*rr^8 + ee^2*rr^8 - rr^9 + ee^2*rr^9))/(aa*bb*(aa^2 + rr^2)^2*(aa^2 - 2*rr + rr^2)^2), (-4*rr^3*(aa^2*ee - aa*ll + ee*rr^2)^2)/(aa^3*bb*(aa^2 + rr^2)*(aa^2 - 2*rr + rr^2))}};

(* Notebook line 29444: coefficient of epsilon s_parallel in (dz/dlambda)^2. *)
polarCorrection[ww_,aa_,rr_,ee_,ll_,bb_,de_,dl_,dk_] := dk - 2*aa^2*de*ee + 2*aa*dl*ee + 2*aa*de*ll - 2*dl*ll - dk*ww + 4*aa^2*de*ee*ww - 2*aa*dl*ee*ww - 2*aa*de*ll*ww - 2*aa^2*de*ee*ww^2 - (2*aa^2*bb*ee*rr^2)/(rr^2 + aa^2*ww)^2 + (2*aa^4*ee^3*rr^2)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa*bb*ll*rr^2)/(rr^2 + aa^2*ww)^2 - (6*aa^3*ee^2*ll*rr^2)/(bb*(rr^2 + aa^2*ww)^2) + (6*aa^2*ee*ll^2*rr^2)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa*ll^3*rr^2)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa*rr^4)/(rr^2 + aa^2*ww)^2 - (2*aa^2*ee*rr^4)/(bb*(rr^2 + aa^2*ww)^2) - (2*bb*ee*rr^4)/(rr^2 + aa^2*ww)^2 + (2*aa^2*ee^3*rr^4)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa*ll*rr^4)/(bb*(rr^2 + aa^2*ww)^2) - (4*aa*ee^2*ll*rr^4)/(bb*(rr^2 + aa^2*ww)^2) + (2*ee*ll^2*rr^4)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^4*bb*ee*ww)/(rr^2 + aa^2*ww)^2 - (2*aa^6*ee^3*ww)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^3*bb*ll*ww)/(rr^2 + aa^2*ww)^2 + (6*aa^5*ee^2*ll*ww)/(bb*(rr^2 + aa^2*ww)^2) - (6*aa^4*ee*ll^2*ww)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^3*ll^3*ww)/(bb*(rr^2 + aa^2*ww)^2) - (4*aa^3*rr^2*ww)/(rr^2 + aa^2*ww)^2 + (2*aa^2*bb*ee*rr^2*ww)/(rr^2 + aa^2*ww)^2 - (6*aa^4*ee^3*rr^2*ww)/(bb*(rr^2 + aa^2*ww)^2) - (4*aa*bb*ll*rr^2*ww)/(rr^2 + aa^2*ww)^2 + (12*aa^3*ee^2*ll*rr^2*ww)/(bb*(rr^2 + aa^2*ww)^2) - (6*aa^2*ee*ll^2*rr^2*ww)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa*rr^4*ww)/(rr^2 + aa^2*ww)^2 + (4*aa^2*ee*rr^4*ww)/(bb*(rr^2 + aa^2*ww)^2) + (2*bb*ee*rr^4*ww)/(rr^2 + aa^2*ww)^2 - (4*aa^2*ee^3*rr^4*ww)/(bb*(rr^2 + aa^2*ww)^2) - (4*aa*ll*rr^4*ww)/(bb*(rr^2 + aa^2*ww)^2) + (4*aa*ee^2*ll*rr^4*ww)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^5*ww^2)/(rr^2 + aa^2*ww)^2 - (2*aa^6*ee*ww^2)/(bb*(rr^2 + aa^2*ww)^2) - (4*aa^4*bb*ee*ww^2)/(rr^2 + aa^2*ww)^2 + (4*aa^6*ee^3*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^5*ll*ww^2)/(bb*(rr^2 + aa^2*ww)^2) - (8*aa^5*ee^2*ll*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (4*aa^4*ee*ll^2*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (4*aa^3*rr^2*ww^2)/(rr^2 + aa^2*ww)^2 - (2*aa^4*ee*rr^2*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (6*aa^4*ee^3*rr^2*ww^2)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^3*ll*rr^2*ww^2)/(bb*(rr^2 + aa^2*ww)^2) - (6*aa^3*ee^2*ll*rr^2*ww^2)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^2*ee*rr^4*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^2*ee^3*rr^4*ww^2)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^5*ww^3)/(rr^2 + aa^2*ww)^2 + (2*aa^6*ee*ww^3)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^4*bb*ee*ww^3)/(rr^2 + aa^2*ww)^2 - (2*aa^6*ee^3*ww^3)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^5*ll*ww^3)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^5*ee^2*ll*ww^3)/(bb*(rr^2 + aa^2*ww)^2) + (2*aa^4*ee*rr^2*ww^3)/(bb*(rr^2 + aa^2*ww)^2) - (2*aa^4*ee^3*rr^2*ww^3)/(bb*(rr^2 + aa^2*ww)^2);

(* A simpler solution, notebook line 39857 / output 40497; w1s=0. *)
thirdRootShift[aa_,rr_,ee_,ll_,bb_,de_,dl_,dk_,v2s_] := (-2*aa*bb + bb*dk - 2*aa^2*ee - 2*bb^2*ee - 2*aa^2*bb*de*ee + 2*bb^3*de*ee + 2*aa*bb*dl*ee + 2*aa*bb*ee^2 - bb*dk*ee^2 + 4*aa^2*ee^3 + 2*bb^2*ee^3 - 2*aa*bb*dl*ee^3 - 2*aa^2*ee^5 + 2*aa*ll + 2*aa*bb*de*ll - 4*aa*ee^2*ll + 2*aa*bb*de*ee^2*ll + 2*aa*ee^4*ll - 2*ee*rr^2 + 4*ee^3*rr^2 - 2*ee^5*rr^2 - aa^2*bb*v2s + 2*aa^2*bb*ee^2*v2s - aa^2*bb*ee^4*v2s)/(2*aa^2*bb*(-1 + ee^2)^2);

(* Author's dpISSOdx[a,p,x], SpinningISSO.nb; derivative at fixed a. *)
issoDerivative[aa_,rr_,xx_] := (2 (aa)^(2) xx (-3 (rr)^(8) (-4+(rr)^(2))+(aa)^(10) ((-1+(xx)^(2)))^(3)-3 (aa)^(8) rr ((-1+(xx)^(2)))^(2) (-4+rr+4 (xx)^(2)+2 rr (xx)^(2))+(aa)^(2) (rr)^(6) (rr (36-60 (xx)^(2))+44 (-1+(xx)^(2))+3 (rr)^(2) (-3+5 (xx)^(2)))+(aa)^(6) (rr)^(2) (-1+(xx)^(2)) (36 ((-1+(xx)^(2)))^(2)-28 rr ((-1+(xx)^(2)))^(2)+(rr)^(2) (6+9 (xx)^(4)))+(aa)^(4) (rr)^(4) (36 ((-1+(xx)^(2)))^(2)-12 rr (1-7 (xx)^(2)+6 (xx)^(4))+(rr)^(2) (-10-8 (xx)^(2)+27 (xx)^(4)))))/(3 (-(rr)^(9) (30-11 rr+(rr)^(2))+(aa)^(10) ((-1+(xx)^(2)))^(3) (-1+rr+(xx)^(2)+rr (xx)^(2))+(aa)^(2) (rr)^(7) (21 rr-32 (-1+(xx)^(2))+5 (rr)^(2) (-1+2 (xx)^(2)))+(aa)^(8) rr (-6 ((-1+(xx)^(2)))^(4)+7 rr ((-1+(xx)^(2)))^(4)-(rr)^(2) ((-1+(xx)^(2)))^(2) (5+2 (xx)^(2)+3 (xx)^(4)))-2 (aa)^(6) (rr)^(3) (-1+(xx)^(2)) (8 ((-1+(xx)^(2)))^(2)+rr (5+15 (xx)^(2)-20 (xx)^(4))+(rr)^(2) (-5+5 (xx)^(2)+9 (xx)^(4)))-2 (aa)^(4) (rr)^(5) (22 ((-1+(xx)^(2)))^(2)-7 rr (1-6 (xx)^(2)+5 (xx)^(4))+(rr)^(2) (5-12 (xx)^(2)+10 (xx)^(4)))));


radialData[a_,r_,e_,l_,k_] := Module[{del,delp,p,rr,rsep,rsepp},
  del=r^2-2r+a^2;delp=2(r-1);p=e(r^2+a^2)-a l;
  rr=4e p+8r^2 e^2-2(k+r^2)-4r delp-2del;
  rsep=2del(Sqrt[k]p/(k+r^2)+a);
  rsepp=2delp(Sqrt[k]p/(k+r^2)+a)+
    2del Sqrt[k](2r e/(k+r^2)-2r p/(k+r^2)^2);
  {rr,rsep,rsepp}
];

(* Notebook lines 54535,54925,55832: MC.deltaC=-VS, before any radial division. *)
dhConstants[a_,r_,e_,l_,k_,w1_,m_,rdata_] := Module[
  {del,p,pz,zprime,mat,vec,rpp,rsep,rsepp,n,sigma,kShift,vecRef,dcRef,dc},
  del=r^2-2r+a^2;p=e(r^2+a^2)-a l;pz=l-a(1-w1)e;
  zprime=-k-a^2+2a^2 w1-2a e pz;
  {rpp,rsep,rsepp}=rdata;n=-a^2 w1/r^2;
  mat={
    {2(r^2+a^2)p,-2a p,-del},
    {4r p+4r e(r^2+a^2),-4a r e,-2(r-1)},
    4w1{2a(1-w1)pz,-2pz,1-w1}
  };
  vec={rsep,
    rsepp+rpp r p/(Sqrt[k](k+r^2))((k+r^2)EllipticPi[n,m]/(r^2 EllipticK[m])-1),
    8w1(1-w1)(a Sqrt[k]pz/(k-a^2 w1)-a+
      zprime w1 a(k+r^2)pz/(Sqrt[k](1-w1)(r^2+a^2 w1)(k-a^2 w1)))
  };
  (* Signed source of 2506, followed by conversion back to the notebook's
     fixed +a convention. vecRef-vec=kShift*MC[[All,3]] incorporates BOTH
     the radial +a Sign[L-aE] and polar -a Sign[L-aE] counterterms.
     All downstream formulas, and the returned residual vector, use vec. *)
  sigma=Sign[l-a e];kShift=2a(1-sigma);
  vecRef=vec+kShift mat[[All,3]];
  dcRef=LinearSolve[mat,-vecRef];dc=dcRef+{0,0,kShift};
  {dc,mat,vec}
];

(* DH primitives only: Iw1g is deliberately absent, not evaluated and multiplied by zero.
   Order: I1,Iwg,Iminus,Iw2g,Iw3g,Iw3g2. For the real physical domain all characteristics <1. *)
localPrimitives[d_,angle_,amplitude_,sqrtW_] := Module[{m,n,w1,w2,w3,om,f,e,p2,p3,p1},
  {m,n,w1,w2,w3,om}=Lookup[d,{"m","n","w1g","w2g","w3g","OmegaW"}];
  f=angle om/d["UpsilonWg"];e=EllipticE[amplitude,m];
  p1=EllipticPi[w1,amplitude,m];p2=EllipticPi[m,amplitude,m];p3=EllipticPi[n,amplitude,m];
  {f/om,w2(f-e)/om,-p1/om,-p2/(w2 om),-p3/(w3 om),
   (p3+(n e+(m-n)f+(n^2-m)p3-n^2 sqrtW/(2om w1(1-n Sin[amplitude]^2)))/
      (2(m-n)(n-1)))/(w3^2 om)}
];

(* Real branch continuation: one w-cycle has angle pi. z changes sign each cycle.
   Integrals are reconstructed using their quarter-cycle values; oscillatory terms
   are evaluated locally to avoid cancellation after many cycles. *)
phaseData[d_,angle_] := Module[{turns,q,m,psi,s,c,dn,w,sqrtW,holdM},
  turns=Floor[angle/Pi+1/2];q=angle-turns Pi;m=d["m"];
  psi=JacobiAmplitude[2EllipticK[holdM]q/Pi,holdM]/.holdM->m;
  s=Sin[psi];c=Cos[psi];dn=Sqrt[1-m s^2];w=d["w1g"]s^2;
  sqrtW=2d["w1g"]d["OmegaW"]s c dn;
  <|"LocalAngle"->q,"Turns"->turns,"Amplitude"->psi,"w"->w,
    "z"->(-1)^turns Sqrt[d["w1g"]]s,"sqrtW"->sqrtW,
    "zPrime"->(-1)^turns Sqrt[d["w1g"]]d["OmegaW"]c dn|>
];

(* All phase-independent quantities, including quarter-cycle accumulations, are
   initialized here. No general-gauge singular terms or xAct dependencies enter. *)
makeOrbit[a0_,p0_,x0_,type_,requested_] := Module[
  {wp,a,r,x,ri,e,l,q,k,b,w1,w2,w3,m,n,om,u,ugT,ugP,p,del,rd,dc,mat,vec,
   de,dl,dk,zp2,w2s,w3s,w34s,cr,cisso,der,vc,tv,pv,tw,pw,ct,cp,base,d,
   quarter,du,dtQuarter,dpQuarter,dtFreq,dpFreq,rmean,rootsMean,rootProd,r3,r4,
   reference,keys,functions,diag},
  If[!loadKerr[],Message[SphericalOrbit::dependency];Return[Failure["Dependency",<||>]]];
  wp=inputPrecision[If[type==="ISSO",{a0,x0},{a0,p0,x0}],requested];
  If[wp===$Failed,Return[Failure["InputPrecision",<||>]]];
  {a,x}=N[{a0,x0},wp];
  If[!TrueQ[0<a<1 && 0<x<1],Message[SphericalOrbit::domain];Return[Failure["Domain",<||>]]];
  ri=KerrGeodesics`SpecialOrbits`KerrGeoISSO[a,x];
  r=If[type==="ISSO",ri,N[p0,wp]];
  If[!TrueQ[type==="ISSO" || r>ri],Message[SphericalOrbit::domain];Return[Failure["UnstableBackground",<|"pISSO"->ri|>]]];
  e=KerrGeodesics`ConstantsOfMotion`KerrGeoEnergy[a,r,0,x];
  l=KerrGeodesics`ConstantsOfMotion`KerrGeoAngularMomentum[a,r,0,x];
  q=KerrGeodesics`ConstantsOfMotion`KerrGeoCarterConstant[a,r,0,x];
  k=q+(l-a e)^2;b=Sqrt[k];w1=1-x^2;w2=q/(a^2(1-e^2)w1);w3=-r^2/a^2;
  m=w1/w2;n=w1/w3;om=Sqrt[a^2(1-e^2)w2];u=Pi om/(2EllipticK[m]);
  p=e(r^2+a^2)-a l;del=r^2-2r+a^2;
  tv={(r^2+a^2)p/del-a^2 e+a l,a^2 e};pv={a p/del-a e,-l};
  ugT=tv[[1]]+tv[[2]]w2(1-EllipticE[m]/EllipticK[m]);
  ugP=pv[[1]]-pv[[2]]EllipticPi[w1,m]/EllipticK[m];
  rd=radialData[a,r,e,l,k];
  {dc,mat,vec}=dhConstants[a,r,e,l,k,w1,m,rd];{de,dl,dk}=dc;
  zp2=-k-a^2+2a^2 w2-2a e(l-a(1-w2)e);
  w2s=-polarCorrection[w2,a,r,e,l,b,de,dl,dk]/zp2;
  w3s=thirdRootShift[a,r,e,l,b,de,dl,dk,w2s];
  w34s=4r^2 p/(b a^4);
  If[type==="ISSO",
    der=issoDerivative[a,r,x];
    cisso=-der a w1(l-a e x^2)/(x b(r^2+a^2 w1));
    (* DH radial oscillation: <F>-F. CISSO-<F> moves the mean reference
       radius and must not be included in dr a second time. No 1/R'' here. *)
    cr=p/(r b)EllipticPi[n,m]/EllipticK[m],
    der=Missing["NotRequired"];cisso=Missing["NotISSO"];
    cr=-(mat[[2]].dc+rd[[3]])/rd[[1]]+r p/(b(k+r^2))
  ];
  vc=velocityCoefficients[a,r,e,l,b,de,dl,cr];
  (* Notebook line 53557, with every w1s term removed before evaluation. *)
  tw={-tv[[1]]e de/(1-e^2)-tv[[2]](w2s/2+w3s),-tv[[2]]e de/(1-e^2),
    0,-(tv[[1]]+tv[[2]]w2)w2s/2,
    -(tv[[1]]+tv[[2]]w3)w3s-tv[[2]]w34s/2,-(tv[[1]]+tv[[2]]w3)w34s/2};
  pw={-pv[[1]]e de/(1-e^2),
    -pv[[2]]e de/(1-e^2)+pv[[2]]w2s/(2(w2-1))+pv[[2]]w3s/(w3-1)-pv[[2]]w34s/(2(w3-1)^2),
    0,-(pv[[1]]+pv[[2]]/(w2-1))w2s/2,
    -(pv[[1]]+pv[[2]]/(w3-1))w3s+pv[[2]]w34s/(2(w3-1)^2),
    -(pv[[1]]+pv[[2]]/(w3-1))w34s/2};
  ct={vc[[1,1]]-tw[[1]],vc[[1,2]]-tw[[2]],-tw[[4]],vc[[1,3]]-tw[[5]],vc[[1,4]]-tw[[6]]};
  cp={vc[[2,1]]-pw[[1]],vc[[2,2]]-pw[[2]],-pw[[4]],vc[[2,3]]-pw[[5]],vc[[2,4]]-pw[[6]]};
  d=<|"a"->a,"p"->r,"xg"->x,"Type"->type,"WorkingPrecision"->wp,
    "Eg"->e,"Lzg"->l,"Qg"->q,"Kg"->k,"pISSO"->ri,
    "w1g"->w1,"w2g"->w2,"w3g"->w3,"w4g"->w3,"m"->m,"n"->n,
    "OmegaW"->om,"UpsilonWg"->u,"UpsilonTg"->ugT,"UpsilonPhig"->ugP,
    "UpsilonRg"->If[type==="ISSO",0,Sqrt[-rd[[1]]/2]],
    "dE"->de,"dLz"->dl,"dK"->dk,
    "Lzrd"->l-a e,"LzrdSign"->Sign[l-a e],
    "dK2506"->dk-2a(1-Sign[l-a e]),
    "dKConvention"->"NotebookFixedPlusA",
    "w1s"->0,"w2s"->w2s,"w3s"->w3s,"w34s"->w34s,
    "RadialConstant"->cr,"CISSO"->cisso,"dpISSOdx"->der,
    "Vtg"->tv,"Vphig"->pv,"dVt"->vc[[1]],"dVphi"->vc[[2]],
    "TgDeltaWg"->tw,"PhigDeltaWg"->pw,"TimeIntegralCoefficients"->ct,"PhiIntegralCoefficients"->cp|>;
  quarter=localPrimitives[d,Pi/2,Pi/2,0];
  du=u(-e de/(1-e^2)-Dot[{w2s/2,w3s,w34s/2},quarter[[{4,5,6}]]]/quarter[[1]]);
  dtQuarter=ct.quarter[[{1,2,4,5,6}]];dpQuarter=cp.quarter[[{1,3,4,5,6}]];
  dtFreq=ugT/u du+2u dtQuarter/Pi;dpFreq=ugP/u du+2u dpQuarter/Pi;
  rootsMean=1/(1-e^2)-r;rootProd=a^2 q/((1-e^2)r^2);
  r3=rootsMean+Sqrt[rootsMean^2-rootProd];r4=rootProd/r3;
  rmean=cr-p/(r b)EllipticPi[n,m]/EllipticK[m];
  AssociateTo[d,{"r3g"->r3,"r4g"->r4,"QuarterPrimitives"->quarter,
    "dUpsilonW"->du,"dUpsilonT"->dtFreq,"dUpsilonPhi"->dpFreq,
    "QuarterDeltaT"->dtQuarter,"QuarterDeltaPhi"->dpQuarter,"MeanDr"->rmean,
    "OmegaZg"->u/ugT,"OmegaPhig"->ugP/ugT,
    "dOmegaZ"->du/ugT-u dtFreq/ugT^2,"dOmegaPhi"->dpFreq/ugT-ugP dtFreq/ugT^2}];
  diag=<|"DHConstantResidual"->Max[Abs[mat.dc+vec]],
    "PolarTurningPointResidual"->Abs[polarCorrection[w1,a,r,e,l,b,de,dl,dk]],
    "MeanDr"->rmean,"Version"->$packageVersion|>;
  If[!And@@(finiteRealQ /@ Join[{e,l,k,u,ugT,ugP,w2s,w3s,w34s,du,dtFreq,dpFreq},Flatten[vc]]),
    Message[SphericalOrbit::failure,diag];Return[Failure["NonFinite",diag]]];
  keys={"wg","zg","tg","phig","tgOsc","phigOsc","dr","dw","dz","dt","dphi","dtOsc","dphiOsc","dVt","dVphi"};
  functions=AssociationMap[Function[key,With[{fixed=d,field=key},
    Function[{omega},orbitComponent[fixed,omega,field]]]],keys];
  Join[<|"Data"->d,"Diagnostics"->diag|>,functions]
];

SphericalOrbit[a_?NumericQ,p_?NumericQ,x_?NumericQ,OptionsPattern[]] :=
  makeOrbit[a,p,x,"Spherical",OptionValue[WorkingPrecision]];
(* The ISSO-aligned gauge uses p_g' = p - q s_parallel delta_p_ISSO(x)
   and x_g' = x, with p the physical mean radius and delta_p_ISSO = mu.
   At the ISSO, p_g' = r0 through linear order. The DH reference is p=R.
   Since dCg/dp vanishes at r0 at fixed a and x, the explicit radial
   velocity shifts move between the background and the t/phi corrections. *)
issoReferenceData[co_,qsParallel_,gauge_] := Module[
  {r,mu,rr,aligned,ref,ut,up,dtFreq,dpFreq,shiftT,shiftP},
  r=co["r0"];mu=co["MeanISSOShift"];rr=r+qsParallel mu;
  aligned=gauge==="ISSOAligned";
  ref=If[aligned,r,rr];
  shiftT=mu co["dVtrdr"];shiftP=mu co["dVphirdr"];
  If[!TrueQ[finiteRealQ[qsParallel]],Message[SphericalISSO::spin];Return[Failure["Spin",<||>]]];
  If[!TrueQ[finiteRealQ[rr] && rr>1+Sqrt[1-co["a"]^2] && co["UpsilonTg"]+qsParallel shiftT>0],
    Message[SphericalISSO::reference,<|"R"->rr,"qsParallel"->qsParallel|>];
    Return[Failure["ISSOReference",<|"R"->rr,"qsParallel"->qsParallel|>]]];
  ut=co["UpsilonTg"]+If[aligned,0,qsParallel shiftT];
  up=co["UpsilonPhig"]+If[aligned,0,qsParallel shiftP];
  dtFreq=co[If[aligned,"dUpsilonTFromR0","dUpsilonT"]];
  dpFreq=co[If[aligned,"dUpsilonPhiFromR0","dUpsilonPhi"]];
  Join[co,<|"Type"->"ISSO","p"->ref,"R"->rr,"ReferenceRadius"->ref,
    "qsParallel"->qsParallel,"Spin"->qsParallel,"ReferenceGauge"->gauge,
    "CoefficientData"->co,"ReferenceOrder"->"LinearInSpin",
    "UpsilonTg"->ut,"UpsilonPhig"->up,
    "dUpsilonT"->dtFreq,"dUpsilonPhi"->dpFreq,
    "MeanDr"->If[aligned,mu,co["MeanDr"]],
    "QuarterDeltaT"->co[If[aligned,"QuarterDeltaTFromR0","QuarterDeltaT"]],
    "QuarterDeltaPhi"->co[If[aligned,"QuarterDeltaPhiFromR0","QuarterDeltaPhi"]],
    "Vtg"->co["Vtg"]+If[aligned,{0,0},{qsParallel shiftT,0}],
    "Vphig"->co["Vphig"]+If[aligned,{0,0},{qsParallel shiftP,0}],
    "dVt"->co["dVt"]+If[aligned,{shiftT,0,0,0},{0,0,0,0}],
    "dVphi"->co["dVphi"]+If[aligned,{shiftP,0,0,0},{0,0,0,0}],
    "UpsilonRg"->If[aligned,0,Missing["NotUsedForShiftedISSOReference"]],"UpsilonRg0"->0,
    "OmegaZg"->co["UpsilonWg"]/ut,"OmegaPhig"->up/ut,
    "dOmegaZ"->co["dUpsilonW"]/ut-co["UpsilonWg"]dtFreq/ut^2,
    "dOmegaPhi"->dpFreq/ut-up dtFreq/ut^2|>]
];

makeISSO[a0_,x0_,qsParallel0_,requested_,gauge_] := Module[
  {wp,qsParallel,base,co,d,r,a,e,l,k,p,del,mu,dtRadial,dpRadial,keys,functions,diag},
  If[!MemberQ[{"DH","ISSOAligned"},gauge],
    Message[SphericalISSO::gauge,gauge];Return[Failure["ReferenceGauge",<|"Value"->gauge|>]]];
  wp=inputPrecision[{a0,x0,qsParallel0},requested];
  If[wp===$Failed,Return[Failure["InputPrecision",<||>]]];
  qsParallel=N[qsParallel0,wp];
  If[!finiteRealQ[qsParallel],Message[SphericalISSO::spin];Return[Failure["Spin",<||>]]];
  base=makeOrbit[a0,Automatic,x0,"ISSO",wp];
  If[FailureQ[base],Return[base]];
  co=base["Data"];{r,a,e,l,k}=Lookup[co,{"p","a","Eg","Lzg","Kg"}];
  p=e(r^2+a^2)-a l;del=r^2-2r+a^2;
  dtRadial=((2r p+2r e(r^2+a^2))del-(r^2+a^2)p 2(r-1))/del^2;
  dpRadial=a(2r e del-p 2(r-1))/del^2;
  mu=co["CISSO"]-co["RadialConstant"];
  co=Join[co,<|"r0"->r,"CoefficientRadius"->r,"MeanISSOShift"->mu,
    "MeanDrFromR0"->mu,"dVtrdr"->dtRadial,"dVphirdr"->dpRadial,
    "dUpsilonTFromR0"->co["dUpsilonT"]+mu dtRadial,
    "dUpsilonPhiFromR0"->co["dUpsilonPhi"]+mu dpRadial,
    "QuarterDeltaTFromR0"->co["QuarterDeltaT"]+Pi mu dtRadial/(2co["UpsilonWg"]),
    "QuarterDeltaPhiFromR0"->co["QuarterDeltaPhi"]+Pi mu dpRadial/(2co["UpsilonWg"])|>];
  d=issoReferenceData[co,qsParallel,gauge];If[FailureQ[d],Return[d]];
  diag=Join[base["Diagnostics"],<|"MeanISSOShift"->mu,"r0"->r,"R"->d["R"],
    "ReferenceOrder"->"LinearInSpin","ReferenceGauge"->gauge|>];
  keys={"wg","zg","tg","phig","tgOsc","phigOsc","dr","dw","dz",
    "dt","dphi","dtOsc","dphiOsc","dVt","dVphi",
    "drFromR0","dtFromR0","dphiFromR0"};
  functions=AssociationMap[Function[key,With[{fixed=d,field=key},
    Function[{omega},orbitComponent[fixed,omega,field]]]],keys];
  Join[<|"Data"->d,"Diagnostics"->diag|>,functions]
];

SphericalISSO[a_?NumericQ,x_?NumericQ,opts:OptionsPattern[]] :=
  SphericalISSO[a,x,0,opts];
SphericalISSO[a_?NumericQ,x_?NumericQ,qsParallel_?NumericQ,OptionsPattern[]] :=
  makeISSO[a,x,qsParallel,OptionValue[WorkingPrecision],OptionValue[ReferenceGauge]];

issoState[d_,angle_] := Module[{co,v,mu,shiftT,shiftP,total},
  co=d["CoefficientData"];v=orbitState[co,angle];mu=co["MeanISSOShift"];
  shiftT=mu co["dVtrdr"];shiftP=mu co["dVphirdr"];
  total=<|"drFromR0"->v["dr"]+mu,
    "dtFromR0"->v["dt"]+shiftT angle/co["UpsilonWg"],
    "dphiFromR0"->v["dphi"]+shiftP angle/co["UpsilonWg"]|>;
  Join[v,total,If[Lookup[d,"ReferenceGauge","DH"]==="ISSOAligned",
    <|"dr"->total["drFromR0"],"dt"->total["dtFromR0"],"dphi"->total["dphiFromR0"],
      "dVt"->v["dVt"]+shiftT,"dVphi"->v["dVphi"]+shiftP|>,
    <|"tg"->v["tg"]+d["Spin"]shiftT angle/co["UpsilonWg"],
      "phig"->v["phig"]+d["Spin"]shiftP angle/co["UpsilonWg"]|>]]
];

orbitComponent[d_,angle_?NumericQ,key_] := Module[{phase},
  If[KeyExistsQ[d,"CoefficientData"],Return[issoState[d,angle][key]]];
  If[MemberQ[{"wg","zg","dr"},key],
    phase=phaseData[d,angle];
    Return[Switch[key,"wg",phase["w"],"zg",phase["z"],"dr",
      d["RadialConstant"]-d["p"](d["Eg"](d["p"]^2+d["a"]^2)-d["a"]d["Lzg"])/
        (Sqrt[d["Kg"]](d["p"]^2+d["a"]^2 phase["w"]))]]
  ];
  orbitState[d,angle][key]
];

orbitState[d_,angle_?NumericQ] := Module[
  {ph,q,local,quarter,osc,ints,h,dw,dz,dtosc,dposc,tosc,posc,vgT,vgP,
   w,dr,dt,dp,t,p,vct,vcp},
  If[KeyExistsQ[d,"CoefficientData"],Return[issoState[d,angle]]];
  ph=phaseData[d,angle];q=ph["LocalAngle"];w=ph["w"];
  local=localPrimitives[d,q,ph["Amplitude"],ph["sqrtW"]];quarter=d["QuarterPrimitives"];
  osc=local-(2q/Pi)quarter;
  (* The zero mean of H follows from dUpsilonW. Using centered primitives makes
     the endpoint value exactly zero and preserves precision over many cycles. *)
  h=Dot[{-d["w2s"]/2,-d["w3s"],-d["w34s"]/2},osc[[{4,5,6}]]];
  dw=ph["sqrtW"]h;dz=ph["zPrime"]h;
  vgT=d["Vtg"] . {1,w};vgP=d["Vphig"] . {1,1/(w-1)};
  dtosc=vgT h+d["TimeIntegralCoefficients"].osc[[{1,2,4,5,6}]];
  dposc=vgP h+d["PhiIntegralCoefficients"].osc[[{1,3,4,5,6}]];
  dt=dtosc+(2angle/Pi)d["QuarterDeltaT"];dp=dposc+(2angle/Pi)d["QuarterDeltaPhi"];
  tosc=d["Vtg"] . osc[[{1,2}]];posc=d["Vphig"] . osc[[{1,3}]];
  t=d["UpsilonTg"]/d["UpsilonWg"]angle+tosc;
  p=d["UpsilonPhig"]/d["UpsilonWg"]angle+posc;
  dr=d["RadialConstant"]-d["p"](d["Eg"](d["p"]^2+d["a"]^2)-d["a"]d["Lzg"])/
      (Sqrt[d["Kg"]](d["p"]^2+d["a"]^2 w));
  vct=d["dVt"] . {1,w,1/(w-d["w3g"]),1/(w-d["w3g"])^2}+d["Vtg"][[2]]dw;
  vcp=d["dVphi"] . {1,1/(w-1),1/(w-d["w3g"]),1/(w-d["w3g"])^2}-d["Vphig"][[2]]dw/(w-1)^2;
  <|"wg"->w,"zg"->ph["z"],"tg"->t,"phig"->p,"tgOsc"->tosc,"phigOsc"->posc,
    "dr"->dr,"dw"->dw,"dz"->dz,"dt"->dt,"dphi"->dp,"dtOsc"->dtosc,"dphiOsc"->dposc,
    "dVt"->vct,"dVphi"->vcp|>
];

OrbitValues[orbit_Association,angle_?NumericQ] := orbitState[orbit["Data"],angle];
OrbitTrajectory[orbit_Association,lambda_?NumericQ] :=
  OrbitTrajectory[orbit,lambda,Lookup[orbit["Data"],"qsParallel",Lookup[orbit["Data"],"Spin",0]]];
OrbitTrajectory[orbit_Association,lambda_?NumericQ,qsParallel_?NumericQ] := Module[{d,q,v},
  d=orbit["Data"];
  If[KeyExistsQ[d,"CoefficientData"],
    d=issoReferenceData[d["CoefficientData"],qsParallel,Lookup[d,"ReferenceGauge","DH"]];
    If[FailureQ[d],Return[d]]];
  q=(d["UpsilonWg"]+qsParallel d["dUpsilonW"])lambda;v=orbitState[d,q];
  <|"r"->d["p"]+qsParallel v["dr"],"z"->v["zg"]+qsParallel v["dz"],
    "t"->(d["UpsilonTg"]+qsParallel d["dUpsilonT"])lambda+v["tgOsc"]+qsParallel v["dtOsc"],
    "phi"->(d["UpsilonPhig"]+qsParallel d["dUpsilonPhi"])lambda+v["phigOsc"]+qsParallel v["dphiOsc"]|>
];

End[];
EndPackage[];

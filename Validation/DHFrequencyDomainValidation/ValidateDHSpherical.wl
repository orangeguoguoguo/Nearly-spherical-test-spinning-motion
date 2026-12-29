(* Independent comparison of the elliptic-integral solution with the
   Drummond-Hughes frequency-domain MPD solver implemented by Skoupy et al.
   Run in a fresh Wolfram kernel with KerrGeodesics available. *)

root = DirectoryName[$InputFileName];
output = FileNameJoin[{root, "Results"}];
If[!DirectoryQ[output], CreateDirectory[output]];
If[PacletFind["KerrGeodesics"] === {},
  pacletRoot = FileNameJoin[{$HomeDirectory, "Library", "Wolfram", "Paclets", "Repository"}];
  If[DirectoryQ[pacletRoot], PacletDirectoryLoad[pacletRoot]]
];
Needs["KerrGeodesics`"];
If[Length[DownValues[KerrGeodesics`ConstantsOfMotion`KerrGeoEnergy]] == 0,
  Print["KerrGeodesics dependency unavailable."]; Quit[1]];
analyticFile = FileNameJoin[{root, "..", "..", "Package", "SphericalOrbits.wl"}];
Get[analyticFile];
Get[FileNameJoin[{root, "Reference", "SpinningTrajectory.wl"}]];

(* The arbitrary-precision least-squares step loses many tracked digits
   as kmax increases. 180-digit inputs retain sufficient precision at kmax=64. *)
precision = 180;
parameters = {9/10, 10, 0, 7/10};
{a, p, e, x} = N[parameters, precision];
modeCounts = {16, 32, 64};
intervals = 720;
periods = 3;
tolerance = 10^-10;
angles = Sort[DeleteDuplicates[Join[
  Subdivide[0, 2 Pi periods, intervals], {1/5, 7/10, 19/10}]]];
curveKeys = {"dr", "dz", "dtOsc", "dphiOsc"};
numericalKeys = {"\[Delta]r", "\[Delta]z", "\[Delta]\[CapitalDelta]t", "\[Delta]\[CapitalDelta]\[Phi]"};
frequencyKeys = {"dUpsilonW", "dUpsilonT", "dUpsilonPhi"};
backgroundKeys = {"UpsilonWg", "UpsilonTg", "UpsilonPhig"};
(* Reference order in its source is {Gamma, UpsilonTheta, UpsilonPhi}. *)
frequencyOrder = {2, 1, 3};

finiteRealQ[value_] := NumberQ[value] && TrueQ[Im[value] == 0] &&
  FreeQ[value, Indeterminate | _DirectedInfinity];
maxColumns[matrix_] := Max /@ Transpose[Abs[matrix]];
rmsColumns[matrix_] := Sqrt[Mean[#^2]] & /@ Transpose[matrix];
phase[angle_] := N[angle - Pi/2, precision];

analytic = SphericalOrbits`SphericalOrbit[9/10, 10, 7/10, WorkingPrecision -> precision];
If[!AssociationQ[analytic], Print["Analytic initialization failed."]; Quit[1]];
analyticData = analytic["Data"];
analyticStates = SphericalOrbits`OrbitValues[analytic, N[#, precision]] & /@ angles;
analyticCurves = Lookup[#, curveKeys] & /@ analyticStates;
analyticFrequencies = Lookup[analyticData, frequencyKeys];
analyticBackground = Lookup[analyticData, backgroundKeys];
analyticPolar = Lookup[analyticStates, "zg"];
amplitudes = maxColumns[analyticCurves];
If[!And @@ (finiteRealQ /@ Flatten[{analyticCurves, analyticFrequencies}]),
  Print["Analytic coefficients are not finite and real."]; Quit[1]];

history = {};
previousCurves = None;
previousFrequencies = None;
Do[
  Print["Starting Fourier solve at kmax = ", kmax];
  {seconds, numerical} = AbsoluteTiming[
    SpinningOrbit`KerrSpinOrbitCorrectionSpherical[a, p, 0, x, kmax]];
  If[!AssociationQ[numerical], Print["Numerical initialization failed."]; Quit[1]];

  (* OrbitCorrection returns the four coordinate corrections plus two unused
     velocity corrections. At the polar turning point, the reference code's
     derivative evaluation may produce Indeterminate in the unused delta Uz.
     Check the four requested coordinate corrections individually. *)
  evaluations = Table[
    Quiet[numerical["OrbitCorrection"][phase[angle]], {Power::infy, Infinity::indet}],
    {angle, angles}];
  numericalCurves = Lookup[#, numericalKeys] & /@ evaluations;
  undefinedPolarVelocityCount = Count[Lookup[evaluations, "\[Delta]Uz"], Indeterminate];
  timeAzimuthOrigin = numericalCurves[[1, {3, 4}]];
  numericalCurves = (# - Join[{0, 0}, timeAzimuthOrigin]) & /@ numericalCurves;
  numericalFrequencies = numerical["MinoFrequenciesCorrection"][[frequencyOrder]];
  numericalBackground = numerical["MinoFrequenciesGeo"][[frequencyOrder]];
  numericalPolar = Cos[numerical["TrajectoryGeo"][[3]][phase[#]]] & /@ angles;
  If[!And @@ (finiteRealQ /@ Flatten[{numericalCurves, numericalFrequencies,
      numericalBackground, numericalPolar, numerical["error"]}]),
    Print["Requested numerical coefficients are not finite and real."]; Quit[1]];

  curveDifferences = numericalCurves - analyticCurves;
  frequencyDifferences = numericalFrequencies - analyticFrequencies;
  curveErrors = maxColumns[curveDifferences];
  frequencyErrors = Abs[frequencyDifferences];
  curveRelative = curveErrors/amplitudes;
  frequencyRelative = frequencyErrors/Abs[analyticFrequencies];
  phaseError = Max[Abs[numericalPolar - analyticPolar]];
  backgroundError = Abs[numericalBackground - analyticBackground];
  curveChange = If[previousCurves === None, Null, maxColumns[numericalCurves - previousCurves]];
  frequencyChange = If[previousFrequencies === None, Null, Abs[numericalFrequencies - previousFrequencies]];
  record = <|
    "kmax" -> kmax, "FourierSamples" -> 4 kmax, "SolveSeconds" -> seconds,
    "LeastSquaresResidual" -> numerical["error"],
    "MaxBackgroundZDifference" -> phaseError,
    "BackgroundMinoFrequencyDifferences" -> backgroundError,
    "MaxAbsoluteCurveErrors" -> curveErrors,
    "RMSCurveErrors" -> rmsColumns[curveDifferences],
    "AmplitudeNormalizedCurveErrors" -> curveRelative,
    "NumericalFrequencies" -> numericalFrequencies,
    "AbsoluteFrequencyErrors" -> frequencyErrors,
    "RelativeFrequencyErrors" -> frequencyRelative,
    "CurveChangeFromPreviousOrder" -> curveChange,
    "FrequencyChangeFromPreviousOrder" -> frequencyChange,
    "TimeAzimuthInitialOffsets" -> timeAzimuthOrigin,
    "UndefinedUnusedPolarVelocityCount" -> undefinedPolarVelocityCount
  |>;
  AppendTo[history, record];
  previousCurves = numericalCurves;
  previousFrequencies = numericalFrequencies;
  Print["Curve absolute errors (r,z,tosc,phiosc): ", N[curveErrors, 6]];
  Print["Frequency absolute errors (w,t,phi): ", N[frequencyErrors, 6]];
  Print["Background z error: ", N[phaseError, 6],
    "; least squares residual: ", N[numerical["error"], 6]];
  ,
  {kmax, modeCounts}
];

last = Last[history];
accepted = Max[last["AmplitudeNormalizedCurveErrors"]] < tolerance &&
  Max[last["RelativeFrequencyErrors"]] < tolerance &&
  last["MaxBackgroundZDifference"] < tolerance &&
  Max[last["BackgroundMinoFrequencyDifferences"]/Abs[analyticBackground]] < tolerance &&
  Max[last["CurveChangeFromPreviousOrder"]/amplitudes] < tolerance &&
  Max[last["FrequencyChangeFromPreviousOrder"]/Abs[analyticFrequencies]] < tolerance;

sampleRows = MapThread[
  Join[{#1, #1/Pi}, #2, #3, #3 - #2] &,
  {angles, analyticCurves, numericalCurves}];
frequencyRows = MapThread[Join[{#1, #2, #3, Abs[#3 - #2], Abs[(#3 - #2)/#2]}] &,
  {frequencyKeys, analyticFrequencies, numericalFrequencies}];
curveRows = MapThread[{#1, #2, #3, #4, #5} &,
  {curveKeys, amplitudes, last["MaxAbsoluteCurveErrors"],
    last["RMSCurveErrors"], last["AmplitudeNormalizedCurveErrors"]}];
report = <|
  "Parameters" -> <|"a" -> a, "p" -> p, "e" -> 0, "x" -> x|>,
  "Gauge" -> "Drummond-Hughes", "CorrectionsPerUnit" -> "q s_parallel",
  "PhaseMapping" -> "wz = omega - Pi/2", "WorkingPrecision" -> precision,
  "PolarPeriods" -> periods, "ComparisonSampleCount" -> Length[angles],
  "CurveOrder" -> curveKeys, "FrequencyOrder" -> frequencyKeys,
  "AnalyticBackgroundFrequencies" -> analyticBackground,
  "AnalyticFrequencies" -> analyticFrequencies,
  "FinalNumericalFrequencies" -> numericalFrequencies,
  "CurveAmplitudes" -> amplitudes, "Convergence" -> history,
  "Tolerance" -> tolerance, "Passed" -> accepted,
  "AnalyticPackageVersion" -> SphericalOrbits`Private`$packageVersion,
  "WolframVersion" -> $Version,
  "ReferenceSHA256" -> FileHash[FileNameJoin[{root,"Reference","SpinningTrajectory.wl"}],"SHA256","HexString"],
  "AnalyticSHA256" -> FileHash[analyticFile, "SHA256", "HexString"],
  "Samples" -> sampleRows
|>;
Put[report, FileNameJoin[{output, "Results.wl"}]];

(* Store errors computed at the working precision, before conversion for CSV. *)
csvValue[value_?NumberQ] := ToString[CForm[N[value, MachinePrecision]]];
csvValue[value_String] := value;
writeCSV[file_, header_, rows_] := Module[{stream},
  stream = OpenWrite[FileNameJoin[{output, file}], CharacterEncoding -> "UTF-8"];
  WriteString[stream, StringRiffle[header, ","] <> "\n"];
  Scan[WriteString[stream, StringRiffle[csvValue /@ #, ","] <> "\n"] &, rows];
  Close[stream]
];
writeCSV["PhaseComparison.csv",
  Join[{"omega","omega_over_pi"}, (# <> "_analytic") & /@ curveKeys,
    (# <> "_DH_numeric") & /@ curveKeys, (# <> "_difference") & /@ curveKeys],
  N[sampleRows, MachinePrecision]];
writeCSV["FrequencyComparison.csv",
  {"quantity","analytic","DH_numeric","absolute_error","relative_error"}, frequencyRows];
writeCSV["CurveErrors.csv",
  {"quantity","analytic_peak_amplitude","max_absolute_error","rms_error","amplitude_normalized_error"},
  curveRows];
writeCSV["Convergence.csv",
  Join[{"kmax","fourier_samples","solve_seconds","least_squares_residual"},
    (# <> "_max_absolute_error") & /@ curveKeys,
    (# <> "_amplitude_normalized_error") & /@ curveKeys,
    (# <> "_absolute_error") & /@ frequencyKeys,
    (# <> "_relative_error") & /@ frequencyKeys,
    {"max_background_z_difference"}],
  (Join[Lookup[#, {"kmax","FourierSamples","SolveSeconds","LeastSquaresResidual"}],
    #["MaxAbsoluteCurveErrors"], #["AmplitudeNormalizedCurveErrors"],
    #["AbsoluteFrequencyErrors"], #["RelativeFrequencyErrors"],
    {#["MaxBackgroundZDifference"]}] & /@ history)];
Print["PASS: ", accepted, "; sample count: ", Length[angles]];
Quit[If[accepted, 0, 1]];

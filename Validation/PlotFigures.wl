(* Evaluate Get[...] in a Mathematica desktop notebook to regenerate the figures. *)
Begin["NearlySphericalFigures`"];
root=DirectoryName[$InputFileName];
dataPath[name_]:=FileNameJoin[{root,"Data",name}];
out=FileNameJoin[{root,"Figures"}];
If[!DirectoryQ[out],CreateDirectory[out]];
orbitData=Get[dataPath["Trajectories.wl"]];
correctionData=Get[dataPath["ISSOCorrections.wl"]];
If[!AssociationQ[orbitData] || !AssociationQ[correctionData],Abort[]];
blue=RGBColor[.24,.25,.61];
red=RGBColor[.8,.17,.12];
geoStyle=Directive[blue,AbsoluteThickness[2],Dashing[{.016,.012}]];
spinStyle=Directive[red,AbsoluteThickness[2]];
font[expr_,size_]:=Style[expr,size,Black,FontFamily->"Times"];
spinSymbol=Row[{Style["q",Italic],Subscript[Style["s",Italic],FromCharacterCode[8741]]}];
spinLabel[value_]:=Row[{spinSymbol," = ",N[value]}];
decimal[value_]:=NumberForm[N[value],{8,6}];
makeScene[panel_]:=Module[{radius,lim,geo,spinning},
 radius=N[panel["GeodesicRadius"]];lim=1.13radius;
 geo=panel["Curves"]["Geodesic"]["Rows"][[All,7;;9]];
 spinning=panel["Curves"]["Spinning"]["Rows"][[All,7;;9]];
 Graphics3D[{
   {GrayLevel[.12],Specularity[GrayLevel[.55],20],Sphere[{0,0,0},N[panel["HorizonRadius"]]]},
   {GrayLevel[.45],Dashing[{.015,.015}],Line[{{0,0,-lim},{0,0,lim}}]},
   {GrayLevel[.28],Arrowheads[.025],Arrow[{{0,0,.85lim},{0,0,lim}}]},
   {geoStyle,Line[geo]},{spinStyle,Line[spinning]},
   {blue,Sphere[Last[geo],.015radius]},{red,Sphere[Last[spinning],.015radius]},
   {GrayLevel[.32],PointSize[.012],Point[{First[geo],First[spinning]}]}
  },Boxed->False,Axes->True,AxesOrigin->{0,0,0},AxesLabel->(font[#,14]& /@ {"X/M","Y/M","Z/M"}),
  Ticks->{None,None,{-Round[radius],Round[radius]}},AxesStyle->Directive[GrayLevel[.5],Thin],
  PlotRange->Table[{-lim,lim},3],PlotRangePadding->Scaled[.045],BoxRatios->{1,1,1},
  ViewPoint->{3,-1.3,1.7},ViewVertical->{0,0,1},ViewAngle->.26,
  SphericalRegion->True,Lighting->"Neutral",Background->White,
  ImageSize->{640,440},ImagePadding->{{24,24},{20,24}}]
];
figureFrame[body_]:=Framed[body,FrameStyle->None,FrameMargins->{{12,12},{13,15}},
 Background->White];
makeOrbitFigure[panel_]:=Module[{isso,scene,title,params,radii,legend,footer},
 isso=panel["Kind"]==="ISSO";scene=makeScene[panel];
 title=If[isso,"ISSO-aligned spin gauge","Stable spherical orbit in the DH gauge"];
 params=Row[{"a = ",N[panel["a"]],",   ",Subscript["x","g"],If[isso,"'",""]," = ",
   N[panel["xg"]],",   ",spinLabel[panel["qsParallel"]]}];
 radii=If[isso,Row[{Subscript["r","0"]," = ",decimal[panel["GeodesicRadius"]],
   " (reference),   R = ",decimal[panel["SpinningMeanRadius"]]," (spinning mean)"}],
   Row[{Subscript["r","g"]," = ",NumberForm[N[panel["GeodesicRadius"],MachinePrecision],{6,2}],
    " (reference and spinning mean)"}]];
 legend=LineLegend[{geoStyle,spinStyle},{"Nonspinning geodesic","Spinning orbit"},
   LegendLayout->"Row",LabelStyle->{Black,FontFamily->"Times",FontSize->13}];
 footer=Column[{legend,Row[{"Common time interval:  0 \[LessEqual] t/M \[LessEqual] ",
   NumberForm[N[panel["CoordinateTimeEnd"]],{7,2}],"   (",panel["GeodesicPolarPeriods"],
   " geodesic polar periods)"}],"Black sphere: outer horizon   |   Colored dots: final positions"},
   Alignment->Center,Spacings->.25];
 figureFrame[Labeled[scene,{Column[{font[title,18],font[params,14],font[radii,13]},
   Alignment->Center,Spacings->.25],font[footer,13]},{Top,Bottom}]]
];
orbitFigures=makeOrbitFigure /@ orbitData["Panels"];
rows=correctionData["Rows"];
labels={"\[Delta]z","\[Delta]t","\[Delta]\[Phi]"};
panels=Table[ListLinePlot[N[rows[[All,{1,j+1}]],MachinePrecision],Frame->True,Axes->False,
 FrameLabel->{font["\[Omega]/\[Pi]",14],font[labels[[j]],15]},PlotStyle->spinStyle,
 Background->White,FrameStyle->GrayLevel[.3],FrameTicksStyle->Black,
 PlotRange->All,PlotRangePadding->{Scaled[.01],Scaled[.08]},
 GridLines->{{0,1/2,1,3/2,2},{0}},GridLinesStyle->Directive[GrayLevel[.91],Thin],
 FrameTicks->{{Automatic,None},{{0,1/2,1,3/2,2},None}},
 ImageSize->340,AspectRatio->.78,ImagePadding->{{65,13},{49,14}},
 BaseStyle->{FontFamily->"Times",FontSize->13}],{j,3}];
corrections=figureFrame[Labeled[GraphicsGrid[{panels},ImageSize->1040,Spacings->{.13,0}],
 {Column[{font["Full orbital corrections in the ISSO-aligned spin gauge",18],
    font[Row[{"a = ",N[correctionData["a"]],",   ",Subscript["x","g"],"' = ",
     N[correctionData["xg"]],",   ",Subscript["r","0"]," = ",decimal[correctionData["r0"]]}],14]},
    Alignment->Center,Spacings->.3],
  font[Row[{"Coefficients of ",spinSymbol,
    " at fixed polar phase. Time and azimuth include secular terms."}],13]},{Top,Bottom}]];
figures=AssociationThread[{"StableOrbit3D","ISSOAlignedOrbit3D","ISSOAlignedCorrections"},
 Join[orbitFigures,{corrections}]];
KeyValueMap[Function[{name,figure},Do[
  file=FileNameJoin[{out,name<>"."<>ToLowerCase[format]}];
  result=TimeConstrained[If[format==="PNG",Export[file,figure,format,ImageResolution->180],
    Export[file,figure,format]],30,$Aborted];
  Print[name," ",format,"  ",If[StringQ[result],"exported",result]],
  {format,{"PNG","PDF"}}]],figures];
End[];
NearlySphericalFigures`orbitFigures

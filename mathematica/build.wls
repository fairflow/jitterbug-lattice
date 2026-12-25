#!/usr/bin/env wolframscript
(* Build FlowerLattice.nb from FlowerLattice.wl (the single source), then append evaluated examples.
   Run:  wolframscript -file mathematica/build.wls   (from any directory; it writes FlowerLattice.nb beside itself) *)

dir = DirectoryName[ExpandFileName[$InputFileName]];
src = FileNameJoin[{dir, "FlowerLattice.wl"}];
lines = StringSplit[ReadString[src], "\n", All];

namedChars[s_] := StringReplace[s, RegularExpression["\\\\\\[(\\w+)\\]"] :> ToExpression["\"\\[" <> "$1" <> "]\""]];
marker = RegularExpression["^\\(\\* ::([A-Za-z]+)(::Initialization)?:: \\*\\)\\s*$"];

(* split into blocks: {style, lines} *)
blocks = Module[{out = {}, cur = None, buf = {}},
  Do[If[StringMatchQ[l, marker],
     If[cur =!= None, AppendTo[out, {cur, buf}]];
     cur = First[StringCases[l, marker :> "$1"]]; buf = {},
     AppendTo[buf, l]], {l, lines}];
  If[cur =!= None, AppendTo[out, {cur, buf}]];
  out];

toCell[{"Package", _}] := Nothing;
(* Code stays in FlowerLattice.wl: the notebook loads it with Get and lists what each block defines. *)
defined[code_String] := DeleteDuplicates@StringCases[code, RegularExpression["(?m)^(fl\\w+)(\\[|\\s*=|\\s*:=)"] :> "$1"];
toCell[{"Input", ls_}] := With[{names = defined[StringRiffle[ls, "\n"]]},
  If[names === {}, Nothing, Cell[TextData[{"Defines: ", Riffle[StyleBox[#, "Input"] & /@ names, ", "], "."}], "Text", FontSlant -> "Italic", FontColor -> GrayLevel[0.35]]]];
toCell[{style_, ls_}] := With[{t = StringTrim[StringRiffle[ls, "\n"]]},
  Cell[namedChars[StringTrim[StringReplace[t, {StartOfString ~~ "(*" -> "", "*)" ~~ EndOfString -> ""}]]], style]];

loadCell = Cell["SetDirectory[NotebookDirectory[]];\nGet[\"FlowerLattice.wl\"]", "Input", InitializationCell -> True];
specCells = toCell /@ blocks;
specCells = Insert[specCells, loadCell, 3];  (* after the title and the first text cell *)

(* evaluated examples *)
Get[src];
in[s_String] := Cell[s, "Input"];
out[e_] := Cell[BoxData[ToBoxes[e, StandardForm]], "Output"];

(* evaluated examples; graphics are rasterised through the front end so the notebook opens fast *)
Get[src];
in[s_String] := Cell[s, "Input"];
out[e_] := Cell[BoxData[ToBoxes[e, StandardForm]], "Output"];
img[g_] := Cell[BoxData[ToBoxes[UsingFrontEnd@Rasterize[g, ImageResolution -> 110], StandardForm]], "Output"];
txtCell[s_String] := Cell[s, "Text"];

exampleCells = {
  Cell["5 Examples", "Section"],
  txtCell["Evaluate the load cell at the top first (it is an initialisation cell, so Mathematica offers to run it). The two explorers below mirror the web page: the first has its panels as controls, the second is its mode viewer. Everything after them is already evaluated."],
  in["flExplorer[]"],
  in["flModeExplorer[3, 0.25]"],
  Cell["Rods fixed, beads sliding: five named phases (unit cell)", "Subsection"],
  in["GraphicsRow[flLatticeGraphics[#, \"n\" -> 2, ImageSize -> 230] & /@ {0, N[1/(2 GoldenRatio^2)], 0.25, N[1/(2 GoldenRatio)], 0.5}]"],
  img[GraphicsRow[flLatticeGraphics[#, "n" -> 2, ImageSize -> 230] & /@ {0, N[1/(2 GoldenRatio^2)], 0.25, N[1/(2 GoldenRatio)], 0.5}, ImageSize -> 1150]],
  Cell["The same at true size (edge Sqrt[6]): the rods move apart and back", "Subsection"],
  in["GraphicsRow[flLatticeGraphics[#, \"n\" -> 2, \"trueSize\" -> True, ImageSize -> 230] & /@ {0, 0.125, 0.25, 0.375, 0.5}]"],
  img[GraphicsRow[flLatticeGraphics[#, "n" -> 2, "trueSize" -> True, ImageSize -> 230] & /@ {0, 0.125, 0.25, 0.375, 0.5}, ImageSize -> 1150]],
  Cell["A co-jitterbug closing while its neighbours open", "Subsection"],
  in["GraphicsRow[flLatticeGraphics[#, \"n\" -> 2, \"co\" -> True, \"ghost\" -> 0.15, ImageSize -> 300] & /@ {0.05, 0.25, 0.45}]"],
  img[GraphicsRow[flLatticeGraphics[#, "n" -> 2, "co" -> True, "ghost" -> 0.15, ImageSize -> 300] & /@ {0.05, 0.25, 0.45}, ImageSize -> 950]],
  Cell["Riding a triangle: the twist the cubic frame hides", "Subsection"],
  in["GraphicsRow[flLatticeGraphics[#, \"n\" -> 2, \"trueSize\" -> True, \"ride\" -> True, ImageSize -> 300] & /@ {0.05, 0.25, 0.45}]"],
  img[GraphicsRow[flLatticeGraphics[#, "n" -> 2, "trueSize" -> True, "ride" -> True, ImageSize -> 300] & /@ {0.05, 0.25, 0.45}, ImageSize -> 950]],
  Cell["Inside: a body-diagonal cut through a 3 x 3 x 3 block, focus cell (1, 1, 1)", "Subsection"],
  in["flLatticeGraphics[0.3, \"n\" -> 3, \"cutAxis\" -> \"d\", \"cut\" -> 0.45, \"ghost\" -> 0.9, \"focus\" -> {1, 1, 1}]"],
  img[flLatticeGraphics[0.3, "n" -> 3, "cutAxis" -> "d", "cut" -> 0.45, "ghost" -> 0.9, "focus" -> {1, 1, 1}]],
  Cell["Vertex paths: straight on the rods (unit view), elliptic arcs (true size)", "Subsection"],
  in["GraphicsRow[flLatticeGraphics[0.4, \"n\" -> 1, \"paths\" -> True, \"ghost\" -> 0.15, \"spokes\" -> False, \"trueSize\" -> #, ImageSize -> 320] & /@ {False, True}]"],
  img[GraphicsRow[flLatticeGraphics[0.4, "n" -> 1, "paths" -> True, "ghost" -> 0.15, "spokes" -> False, "trueSize" -> #, ImageSize -> 320] & /@ {False, True}, ImageSize -> 700]],
  Cell["A non-cubic member of the three-parameter family", "Subsection"],
  in["With[{g = flFreeGeometry[{0.15, 0.25, 0.35}]}, {g, Sqrt[flGeneralEdges[g[\"a\"], g[\"p\"]]], flFreeGeometry[{0.05, 0.45, 0.2}]}]"],
  out[With[{g = flFreeGeometry[{0.15, 0.25, 0.35}]}, {g, Sqrt[flGeneralEdges[g["a"], g["p"]]], flFreeGeometry[{0.05, 0.45, 0.2}]}]],
  img[flScene[flFreeGeometry[{0.15, 0.25, 0.35}], "n" -> 2, "label" -> flSceneLabel[flFreeGeometry[{0.15, 0.25, 0.35}]]]],
  Cell["Degrees of freedom", "Subsection"],
  in["Dataset[flDOF[1.0, #] & /@ Range[4]]"],
  out[Dataset[flDOF[1.0, #] & /@ Range[4]]],
  in["flUniformMechanisms /@ {0.8, 1.0, N[Pi/3], 1.3}"],
  out[flUniformMechanisms /@ {0.8, 1.0, N[Pi/3], 1.3}],
  in["{flZeroModes[1.0, {0.4, 0.4, 0}], flZeroModes[1.0, {0.4, 0.2, 0}], flZeroModes[1.0, {0.4, 0.4, 0.4}]}"],
  out[{flZeroModes[1.0, {0.4, 0.4, 0}], flZeroModes[1.0, {0.4, 0.2, 0}], flZeroModes[1.0, {0.4, 0.4, 0.4}]}],
  Cell["The mode viewer's analysis", "Subsection"],
  in["Table[With[{an = flAnalyseBlock[flCubicGeometry[flU[1.]], n]}, {n, an[\"mechanisms\"], an[\"selfStresses\"], Count[an[\"modes\"], m_ /; m[\"second\"] < 10^-7]}], {n, 3}]"],
  out[Table[With[{an = flAnalyseBlock[flCubicGeometry[flU[1.]], n]}, {n, an["mechanisms"], an["selfStresses"], Count[an["modes"], m_ /; m["second"] < 10^-7]}], {n, 3}]],
  txtCell["Columns: n, mechanisms, self-stresses, mechanisms passing the second-order test in the viewer's basis (uniform modes first). The web page reports the same numbers."],
  in["With[{an = flAnalyseBlock[flCubicGeometry[flU[1.]], 3]}, KeyTake[flFollowMode[an, #, 0.02, 20], {\"distance\", \"barError\", \"cos\"}] & /@ {1, 4}]"],
  out[With[{an = flAnalyseBlock[flCubicGeometry[flU[1.]], 3]}, KeyTake[flFollowMode[an, #, 0.02, 20], {"distance", "barError", "cos"}] & /@ {1, 4}]],
  Cell["Rod ends held in tracks", "Subsection"],
  txtCell["Section 3.4 counts the freedoms and section 4.5 draws the frame. Left, the lattice in its rod frame; right, the lattice taken out, showing the swing that the tracks alone leave free."],
  in["GraphicsRow[{flScene[flCubicGeometry[0.25], \"n\" -> 2, \"tracks\" -> True, ImageSize -> 460], flScene[flCubicGeometry[0.25], \"n\" -> 2, \"loose\" -> True, \"phase\" -> 2, ImageSize -> 460]}]"],
  img[GraphicsRow[{flScene[flCubicGeometry[0.25], "n" -> 2, "tracks" -> True, ImageSize -> 460], flScene[flCubicGeometry[0.25], "n" -> 2, "loose" -> True, "phase" -> 2, ImageSize -> 460]}, ImageSize -> 950]],
  txtCell["Close-ups, with the cylinders cut open at the ball. Left, the + end of the first rod in its track; middle, the first rod swung as far as the play of its balls allows; right, the end of a track in a cage edge that carries two sets of tracks and so has two slots."],
  in["GraphicsRow[{flRodEndDetail[flCubicGeometry[0.25], 2], flRodEndDetail[flCubicGeometry[0.25], 2, \"tilt\" -> 1, \"phase\" -> 2], flTrackEndDetail[flCubicGeometry[0.25], 2, 2, -1]}]"],
  img[GraphicsRow[{flRodEndDetail[flCubicGeometry[0.25], 2], flRodEndDetail[flCubicGeometry[0.25], 2, "tilt" -> 1, "phase" -> 2], flTrackEndDetail[flCubicGeometry[0.25], 2, 2, -1]}, ImageSize -> 950]],
  txtCell["The same frame around a non-cubic member of the three-parameter family."],
  in["flScene[flFreeGeometry[{0.15, 0.25, 0.35}], \"n\" -> 2, \"tracks\" -> True]"],
  img[flScene[flFreeGeometry[{0.15, 0.25, 0.35}], "n" -> 2, "tracks" -> True]],
  txtCell["Freedoms left by each arrangement, as {internal, rigid motions}, for blocks of 1 and 2 cells per side at u = 0.199."],
  in["Dataset[Association@Table[set -> Association@Table[n -> Values[flTrackFreedoms[flTrackSystem[flCubicGeometry[0.199], n, flTrackSets[set]]]], {n, 2}], {set, Keys[flTrackSets]}]]"],
  out[Dataset[Association@Table[set -> Association@Table[n -> Values[flTrackFreedoms[flTrackSystem[flCubicGeometry[0.199], n, flTrackSets[set]]]], {n, 2}], {set, Keys[flTrackSets]}]]],
  txtCell["A 45 degree track on one rod family leaves 2 internal freedoms, on two families 1: the cubic jitterbug."],
  in["flTrackFreedoms[flTrackSystem[flCubicGeometry[0.199], 2, flTrackSets[\"perpendicular\"], #]] & /@ {{}, {1}, {1, 2}}"],
  out[flTrackFreedoms[flTrackSystem[flCubicGeometry[0.199], 2, flTrackSets["perpendicular"], #]] & /@ {{}, {1}, {1, 2}}],
  txtCell["Rod tilt caused by bead play (section 3.4); smaller is stiffer."],
  in["AssociationMap[flRodTilt[flTrackSystem[flCubicGeometry[0.199], 2, flTrackSets[#]]] &, {\"none\", \"one end\", \"perpendicular\", \"parallel\", \"crossed, both ends\"}]"],
  out[AssociationMap[flRodTilt[flTrackSystem[flCubicGeometry[0.199], 2, flTrackSets[#]]] &, {"none", "one end", "perpendicular", "parallel", "crossed, both ends"}]],
  Cell["Driving the lattice by its rods", "Subsection"],
  txtCell["The explorer drives the lattice by the rod spacings alone: one spacing per axis, or the three together. For most settings there are two bead configurations, on either side of the dead point."],
  in["flRodExplorer[]"],
  in["{#[\"side\"], #[\"p\"]/#[\"a\"], #[\"det\"]} & /@ flRodSolutions[{3.7, 3.7, 3.7}]"],
  out[{#["side"], #["p"]/#["a"], #["det"]} & /@ flRodSolutions[{3.7, 3.7, 3.7}]],
  txtCell["The same rods hold the lattice or its co-lattice: left, the octahedral side; right, the cuboctahedral side."],
  img[GraphicsRow[flScene[KeyTake[#, {"a", "p"}], "n" -> 2, "trueSize" -> True, ImageSize -> 320] & /@ flRodSolutions[{3.7, 3.7, 3.7}], ImageSize -> 700]],
  in["flRodTransmissionPlot[]"],
  img[flRodTransmissionPlot[]],
  in["Table[{t, flRodTransmission[KeyTake[flCubicGeometry[flU[t Degree]], {\"a\", \"p\"}]]}, {t, {30.01, 45, 55, 59, 59.9}}]"],
  out[Table[{t, flRodTransmission[KeyTake[flCubicGeometry[flU[t Degree]], {"a", "p"}]]}, {t, {30.01, 45, 55, 59, 59.9}}]],
  Cell["The vertex ellipse", "Subsection"],
  img[Show[Graphics3D[{Opacity[0.3], Polygon[flPts[1.0][[#]]] & /@ flFaces}], ParametricPlot3D[Evaluate[flPts[t][[#]] & /@ Range[12]], {t, Pi/6, Pi/2}, PlotStyle -> Thick], Boxed -> False, ImageSize -> 360]]
};

nb = Notebook[Join[specCells, exampleCells], StyleDefinitions -> "Default.nb"];
Export[FileNameJoin[{dir, "FlowerLattice.nb"}], nb, "NB"]

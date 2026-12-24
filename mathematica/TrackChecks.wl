(* ::Package:: *)

(* Recomputes the results quoted in section 3.4 of FlowerLattice.wl (rod ends held in tracks) and compares them.
   Run:  wolframscript -file mathematica/TrackChecks.wl
   Exit code 0 if every check passes, 1 otherwise. The 4^3 count is the slowest step. *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "FlowerLattice.wl"}]];
failed = 0;
check[label_, value_, expected_, tol_: 0] := Module[{ok = TrueQ[If[tol === 0, value === expected, Max[Abs[Flatten[{value - expected}]]] <= tol]]},
  If[! ok, failed++]; Print[If[ok, "pass  ", "FAIL  "], label, ": ", value, If[ok, "", Row[{"   expected ", expected}]]]];
system[n_, u_, set_, diagonal_: {}] := flTrackSystem[flCubicGeometry[u], n, flTrackSets[set], diagonal];
counts[sys_] := Lookup[flTrackFreedoms[sys], {"internal", "rigid"}];

(* the Jacobian against central differences, away from the symmetric state *)
SeedRandom[1];
Module[{sys = system[2, 0.13, "perpendicular", {1}], x, h = 10.^-5, num},
  x = sys["x"] + RandomReal[{-0.1, 0.1}, sys["size"]];
  num = Transpose[Table[(First@flTrackEquations[sys, x + h UnitVector[sys["size"], k]] - First@flTrackEquations[sys, x - h UnitVector[sys["size"], k]])/(2 h), {k, 1, sys["size"], 7}]];
  check["Jacobian error", Max[Abs[num - Last[flTrackEquations[sys, x]][[All, 1 ;; ;; 7]]]], 0., 10^-6];
  check["residual at the symmetric state", Max[Abs[First@flTrackEquations[sys, sys["x"]]]], 0., 10^-9]];

(* freedoms {internal, rigid} *)
check["one cell, no tracks", counts[system[1, 0.199, "none"]], {6, 6}];
check["one cell, perpendicular", counts[system[1, 0.199, "perpendicular"]], {6, 3}];
check["one cell, parallel linked", First@counts[system[1, 0.199, "parallel, linked"]], 3];
check["2^3, triangles only", flDOF[flTofU[0.199], 2]["mechanisms"], 18];
check["2^3, no tracks", counts[system[2, 0.199, "none"]], {3, 6}];
Do[check[Row[{n, "^3, perpendicular, u = ", u}], counts[system[n, u, "perpendicular"]], {3, 3}], {n, {2, 3}}, {u, {0.05, 0.13, 0.199, 0.25, 0.309, 0.4, 0.45}}];
Do[check[Row[{"2^3, 45 degree tracks on families ", d[[1]], ", u = ", u}], counts[system[2, u, "perpendicular", d[[1]]]], {d[[2]], 3}],
  {d, {{{1}, 2}, {{1, 2}, 1}, {{1, 2, 3}, 1}}}, {u, {0.1, 0.199, 0.25, 0.4}}];

(* finite walks *)
walk[sys_, h_, steps_] := flTrackWalk[sys, RandomReal[NormalDistribution[], sys["size"]], h, steps];
Do[Module[{sys = system[2, 0.199, set], w}, w = walk[sys, 0.04, 25];
   check["2^3, " <> set <> ": rods stay square over 25 steps (steps, largest error in degrees)", {w["steps"], Max[Values[flRodErrors[sys, w["x"]]]]}, {25, 0}, 10^-4]],
  {set, {"none", "one end", "perpendicular"}}];
Module[{sys = system[1, 0.199, "perpendicular"], e},
  e = Max@Table[Max[Values[flRodErrors[sys, walk[sys, 0.04, 25]["x"]]]], {3}];
  check[Row[{"one cell, perpendicular: rods drift by more than 10 degrees (", e, ")"}], e > 10, True]];
Module[{sys = system[1, 0.199, "parallel, linked"], w}, w = walk[sys, 0.04, 25];
  check["one cell, parallel linked: rods stay square", Max[Values[flRodErrors[sys, w["x"]]]], 0., 10^-4]];
Module[{sys = system[2, 0.13, "perpendicular", {1}], s}, s = flCellSides[sys, walk[sys, 0.05, 20]["x"]];
  check[Row[{"45 degree track on x-rods: sides along y and z equal after a walk, x free ", s}], {Abs[s[[2]] - s[[3]]] < 10^-8, Abs[s[[1]] - s[[2]]] > 10^-2}, {True, True}]];
Module[{sys = system[2, 0.13, "perpendicular", {1, 2}], s}, s = flCellSides[sys, walk[sys, 0.05, 20]["x"]];
  check[Row[{"45 degree tracks on two families: all sides equal after a walk ", s}], {Max[s] - Min[s] < 10^-8, Abs[s[[1]] - flCubicGeometry[0.13]["a"][[1]]] > 10^-3}, {True, True}]];

(* the drawn rod ends (section 4.5): the rod fits the gap and the ball does not; at the largest swing no ball is pulled past the edges it rides on *)
check["rod < gap < ball", OrderedQ[flRodEndSizes /@ {"rod", "halfGap", "ball"}], True];
Do[Module[{g = flCubicGeometry[0.25], size, s = flRodEndSizes, worst}, size = flFrameSize[g, n];
   worst = Min@Table[Min[rod[[2, rod[[1]]]], -rod[[3, rod[[1]]]]], {ph, 0., 60., 0.5}, {rod, flFrameRods[g, n, 0.5, ph]}];
   check[Row[{n, "^3 frame: least clearance of a ball from its seat (", worst - (size["ball"] - size["slack"]), ") is not negative"}], worst - (size["ball"] - size["slack"]) >= 0, True]], {n, 1, 4}];

(* colours: flTone leaves a colour alone at {1, 1}, and agrees with the page's values elsewhere; every track has the colour of its axis *)
check["flTone {1, 1}", Max[Abs[(List @@ flTone[#, {1, 1}]) - N[List @@ #]] & /@ Join[flRodColors, flTrackColors, {flCageColor, flWarm}]], 0., 10^-9];
check["flTone against the page: greys", Round[255 (List @@@ {flTone[flTrackColors[[1]], {1.5, 0}], flTone[flWarm, {1, 0}], flTone[flCageColor, {1.5, 0}]})], {{219, 219, 219}, {130, 130, 130}, {212, 212, 212}}, 1];
Module[{groups, axisOf, longest}, 
  axisOf[c_] := FirstPosition[flTrackColors, t_ /; Max[Abs[N[List @@ t - List @@ c]]] < 10^-6, {0}, {1}, Heads -> False][[1]];  (* 0 for the cage *)
  longest[Cuboid[p_, q_]] := First@Ordering[Abs[q - p], -1];
  groups = Cases[flRodFrame[flCubicGeometry[0.25], 2], {c_RGBColor, b_List} /; ! FreeQ[b, Cuboid] :> {axisOf[c], longest[First@Cases[b, _Cuboid, Infinity]]}, Infinity];
  check["the six sets of tracks have the colour of the axis they lie along", Sort[Select[groups, First[#] > 0 &]], {{1, 1}, {1, 1}, {2, 2}, {2, 2}, {3, 3}, {3, 3}}]];

(* rod tilt from bead play, for no tracks, one end, perpendicular, parallel, crossed *)
tilts = <|{2, 0.1} -> {1.4622, 1.1394, 0.6519, 1.0206, 0.4527}, {2, 0.199} -> {0.8075, 0.6933, 0.4799, 0.5636, 0.3039}, {2, 0.4} -> {0.9440, 0.5281, 0.4035, 0.3928, 0.2577},
   {3, 0.1} -> {0.5755, 0.3039, 0.2236, 0.2250, 0.1353}, {3, 0.199} -> {0.3357, 0.2496, 0.1886, 0.1892, 0.1188}, {3, 0.4} -> {0.2400, 0.2245, 0.1728, 0.1742, 0.1118}|>;
KeyValueMap[Function[{k, v}, check[Row[{k[[1]], "^3, u = ", k[[2]], ": tilt per unit bead play"}],
    flRodTilt[system[k[[1]], k[[2]], #]] & /@ {"none", "one end", "perpendicular", "parallel", "crossed, both ends"}, v, 6 10^-5]], tilts];

check["4^3, perpendicular, u = 0.199", counts[system[4, 0.199, "perpendicular"]], {3, 3}];
Print[If[failed == 0, "all checks passed", Row[{failed, " checks failed"}]]];
Exit[If[failed == 0, 0, 1]];

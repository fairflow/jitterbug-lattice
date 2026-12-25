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

(* the drawn rod ends (section 4.5): at rest and at the largest swing every ball stays inside its cylinder, and every rod inside its slot *)
Module[{s = flRodEndSizes}, check["rod < slot < ball < bore, and end ball wider than the track", {OrderedQ[{s["rod"], s["bore"] Sin[s["slot"]/2], s["ball"], s["bore"]}], s["big"] s["ball"] > s["bore"] + s["wall"]}, {True, True}]];
Do[Module[{g = flCubicGeometry[u], size, s = flRodEndSizes, cyl, out = {}, hold, x, z, half, p, q, t, lat, stretch},
   size = flFrameSize[g, n]; cyl = flFrameCylinders[g, n]["tracks"];
   Do[Do[{p, q} = If[end > 0, rod[[{2, 3}]], rod[[{3, 2}]]];
      hold = First@MinimalBy[Select[cyl, #["family"] == rod[[1]] && #["end"] == end &], Norm[Delete[p - #["centre"], {{#["axis"]}}]] &];
      x = First[hold["slots"]]; z = 6 - hold["axis"] - rod[[1]];
      AppendTo[out, {flRodEndPlay - Norm[Delete[p - hold["centre"], {{hold["axis"]}}]],            (* play left *)
        hold["half"] - s["ball"] - Abs[(p - hold["centre"])[[hold["axis"]]]],                       (* room to the end of the track *)
        Min@Table[t = (r Cos[s["slot"]/2] - (p - hold["centre"]).x)/((q - p).x); lat = Abs[(p - hold["centre"] + t (q - p))[[z]]];
          stretch = Norm[(q - p)[[{rod[[1]], z}]]]/Abs[(q - p)[[rod[[1]]]]]; r Sin[s["slot"]/2] - lat - stretch s["rod"], {r, {s["bore"], s["bore"] + s["wall"]}}]}],  (* rod to slot edge *)
     {end, {1, -1}}], {w, {0, size["swing"]}}, {ph, 0., 30., 1.5}, {rod, flFrameRods[g, n, w, ph]}];
   check[Row[{n, "^3 frame, u = ", u, ": least play, room and slot clearance ", Min /@ Transpose[out], " are not negative"}], Min[out] > -10^-9, True]], {n, 1, 4}, {u, {0., 0.25}}];
(* the cage: slots an edge needs, and room for the balls that share it *)
Do[Module[{g = flCubicGeometry[u], H, cyl, edges, users}, H = flFrameSize[g, n]["ball"]; cyl = flFrameCylinders[g, n];
   users = Function[edge, Flatten[Table[With[{p = tr["centre"] + side H UnitVector[3, tr["axis"]]}, If[Norm[Delete[p - edge["centre"], {{edge["axis"]}}]] < 10^-9, {{(p - edge["centre"])[[edge["axis"]]], -side UnitVector[3, tr["axis"]]}}, {}]], {tr, cyl["tracks"]}, {side, {1, -1}}], 2]];
   edges = {Sort[#["slots"]], Sort[Union[users[#][[All, 2]]]], Sort[users[#][[All, 1]]]} & /@ cyl["cage"];
   check[Row[{n, "^3 cage, u = ", u, ": slots match the tracks, slots per edge, balls apart"}],
    {AllTrue[edges, #[[1]] === #[[2]] &], Sort[Length /@ edges[[All, 1]]], Min[Differences /@ Select[edges[[All, 3]], Length[#] > 1 &]] > 2 flRodEndSizes["big"] flRodEndSizes["ball"]},
    {True, {0, 0, 0, 1, 1, 1, 1, 1, 1, 2, 2, 2}, True}]], {n, 1, 4}, {u, {0., 0.25}}];

(* colours: flTone leaves a colour alone at {1, 1}, and agrees with the page's values elsewhere; every track has the colour of its axis *)
check["flTone {1, 1}", Max[Abs[(List @@ flTone[#, {1, 1}]) - N[List @@ #]] & /@ Join[flRodColors, flTrackColors, {flCageColor, flWarm}]], 0., 10^-9];
check["flTone against the page: greys", Round[255 (List @@@ {flTone[flTrackColors[[1]], {1.5, 0}], flTone[flWarm, {1, 0}], flTone[flCageColor, {1.5, 0}]})], {{219, 219, 219}, {130, 130, 130}, {212, 212, 212}}, 1];
Module[{groups, axisOf, along, stems, walls},
  axisOf[c_] := FirstPosition[flTrackColors, t_ /; Max[Abs[N[List @@ t - List @@ c]]] < 10^-6, {0}, {1}, Heads -> False][[1]];  (* 0 for the cage *)
  along[{p_, q_}] := First@Ordering[Abs[q - p], -1];
  (* a set of tracks is drawn as one mesh with its discs and stems; the stems are the thinnest cylinders, two to a track, and the long edges of the walls run the same way *)
  stems[b_] := First[First@MinimalBy[Cases[b, _Cylinder, Infinity], Last]];
  walls[b_] := Union@Flatten[Cases[b, GraphicsComplex[p_, Polygon[q_], ___] :> (along[p[[#]]] & /@ q[[All, {2, 3}]])[[;; 10]], Infinity]];
  groups = Cases[flRodFrame[flCubicGeometry[0.25], 2], {c_RGBColor, b__} /; ! FreeQ[{b}, Polygon] && ! FreeQ[{b}, Cylinder] :> {axisOf[c], along /@ stems[{b}], walls[{b}]}, Infinity];
  check["the 15 tracks have the colour of the axis they lie along", Sort@Flatten[Table[{g[[1]], d}, {g, groups}, {d, Sort[g[[2]]][[;; ;; 2]]}], 1], Sort@Flatten[ConstantArray[{#, #}, 5] & /@ {1, 2, 3}, 1]];
  check["and so have their walls", Sort[groups[[All, {1, 3}]]], {{1, {1}}, {2, {2}}, {3, {3}}}]];

(* the mesh of a slotted cylinder against a facet-by-facet construction: the same facets, each vertex with its normal, for a cage edge with no slot, one and two;
   and the end faces and slot sides are ordered the way their normals point *)
reference[cyl_] := Module[{s = flRodEndSizes, k = cyl["scale"], i = cyl["axis"], h = cyl["half"], e = N@IdentityMatrix[3], at, d, q, r0, r1, half, free, w},
  r0 = k s["bore"]; r1 = k (s["bore"] + s["wall"]); half = s["slot"]/2;
  d[v_] := Cos[v] e[[Mod[i + 1, 3, 1]]] + Sin[v] e[[Mod[i + 2, 3, 1]]]; q[v_] := d[v + Pi/2]; at[r_, v_, l_] := cyl["centre"] + r d[v] + l e[[i]];
  free = Sort[Mod[ArcTan @@ (#[[{Mod[i + 1, 3, 1], Mod[i + 2, 3, 1]}]]), 2. Pi] & /@ cyl["slots"]];
  free = Switch[Length[free], 0, {{0, 2. Pi}}, 1, {{free[[1]] + half, free[[1]] + 2 Pi - half}}, 2, {{free[[1]] + half, free[[2]] - half}, {free[[2]] + half, free[[1]] + 2 Pi - half}}];
  Flatten[Table[w = Subdivide[f[[1]], f[[2]], Ceiling[(f[[2]] - f[[1]])/(Pi/20)]];
    Join[Flatten[Table[{Table[{at[r1, v, l], d[v]}, {v, p}, {l, {-h, h}}], Table[{at[r0, v, l], -d[v]}, {v, p}, {l, {-h, h}}],
         Table[{at[r, v, -h], -e[[i]]}, {v, p}, {r, {r0, r1}}], Table[{at[r, v, h], e[[i]]}, {v, p}, {r, {r0, r1}}]}, {p, Partition[w, 2, 1]}], 1],
      If[cyl["slots"] === {}, {}, {Table[{at[r, f[[1]], l], -q[f[[1]]]}, {r, {r0, r1}}, {l, {-h, h}}], Table[{at[r, f[[2]], l], q[f[[2]]]}, {r, {r0, r1}}, {l, {-h, h}}]}]], {f, free}], 1]];
Do[Module[{cyl = SelectFirst[flFrameCylinders[flCubicGeometry[0.2], 2]["cage"], Length[#["slots"]] == slots &], mesh, facets, sorted, flat},
   sorted[l_] := Sort[Sort /@ (Round[l, 10.^-7] + 0.)];
   mesh = First@Cases[{flSlottedCylinder[cyl]}, GraphicsComplex[p_, Polygon[q_], VertexNormals -> m_] :> {p, m, q}, Infinity];
   facets = Table[{mesh[[1, v]], mesh[[2, v]]}, {f, mesh[[3]]}, {v, f}];
   flat = Select[facets, Norm[#[[1, 2]] - #[[2, 2]]] + Norm[#[[2, 2]] - #[[3, 2]]] < 10^-9 &];
   check[Row[{"cylinder with ", slots, " slots: facets agree with the reference; flat facets, all facing along their normals"}],
    {With[{r = sorted[Flatten[#, 1] & /@ reference[cyl]], m = sorted[facets]}, Dimensions[r] === Dimensions[m] && Max[Abs[r - m]] < 10^-6],
     Length[flat], AllTrue[flat, Cross[#[[2, 1]] - #[[1, 1]], #[[3, 1]] - #[[2, 1]]] . #[[1, 2]] > 0 &]},
    {True, 2 {40, 35, 30}[[slots + 1]] + 2 slots, True}]], {slots, 0, 2}];

(* rod tilt from bead play, for no tracks, one end, perpendicular, parallel, crossed *)
tilts = <|{2, 0.1} -> {1.4622, 1.1394, 0.6519, 1.0206, 0.4527}, {2, 0.199} -> {0.8075, 0.6933, 0.4799, 0.5636, 0.3039}, {2, 0.4} -> {0.9440, 0.5281, 0.4035, 0.3928, 0.2577},
   {3, 0.1} -> {0.5755, 0.3039, 0.2236, 0.2250, 0.1353}, {3, 0.199} -> {0.3357, 0.2496, 0.1886, 0.1892, 0.1188}, {3, 0.4} -> {0.2400, 0.2245, 0.1728, 0.1742, 0.1118}|>;
KeyValueMap[Function[{k, v}, check[Row[{k[[1]], "^3, u = ", k[[2]], ": tilt per unit bead play"}],
    flRodTilt[system[k[[1]], k[[2]], #]] & /@ {"none", "one end", "perpendicular", "parallel", "crossed, both ends"}, v, 6 10^-5]], tilts];

check["4^3, perpendicular, u = 0.199", counts[system[4, 0.199, "perpendicular"]], {3, 3}];
Print[If[failed == 0, "all checks passed", Row[{failed, " checks failed"}]]];
Exit[If[failed == 0, 0, 1]];

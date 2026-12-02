(* ::Package:: *)

(* ::Title:: *)
(*FlowerLattice: the dynamic jitterbug lattice as rods, beads and two interpenetrating jitterbugs*)


(* ::Text:: *)
(*Single source for the package and for FlowerLattice.nb, which is generated from it with evaluated examples. Load with Get["FlowerLattice.wl"] from the folder holding it. The companion web page (index.html) draws the same lattice with three.js and ports the mode analysis of section 3.3. Everything here was evaluated in Wolfram Mathematica 15 in December 2026.*)


(* ::Section:: *)
(*1 Geometry of one jitterbug*)


(* ::Text:: *)
(*Twelve vertices in six collapse pairs, eight rigid triangles of edge Sqrt[6]. With c = Cos[t], s = Sqrt[3] Sin[t] the phase t runs from Pi/6 (octahedron) to Pi/2 (cuboctahedron). Bounding cube side flDiameter[t] = 2(c + s).*)


(* ::Input::Initialization:: *)
flPts[t_] := With[{c = Cos[t], s = Sqrt[3] Sin[t]},
  {{0, c+s, c-s}, {0, c+s, s-c}, {0, -c-s, s-c}, {0, -c-s, c-s},
   {s-c, 0, c+s}, {c-s, 0, c+s}, {c-s, 0, -c-s}, {s-c, 0, -c-s},
   {c+s, s-c, 0}, {c+s, c-s, 0}, {-c-s, c-s, 0}, {-c-s, s-c, 0}}];
flFaces = {{1,8,9},{1,12,7},{2,9,5},{2,6,12},{3,5,10},{3,11,6},{4,10,8},{4,7,11}};
flDiameter[t_] := 2 (Cos[t] + Sqrt[3] Sin[t]);
flAngles = <|"octahedron" -> Pi/6, "dodecahedron" -> ArcSec[2 Sqrt[2/3]], "truncatedOctahedron" -> Pi/3,
   "icosahedron" -> ArcSec[Sqrt[4 + 4 Sqrt[5]/3]], "cuboctahedron" -> Pi/2|>;


(* ::Subsection:: *)
(*1.1 Each triangle screws along its normal*)


(* ::Text:: *)
(*Face f has outward unit normal n_f = (sx, sy, sz)/Sqrt[3] (a body diagonal), centroid 2 Sin[t] n_f, and its vertices sit at Sqrt[2](Cos[t] e1 + Sin[t] e2) about the centroid in a fixed orthonormal frame (e1, e2) of the face plane. So t is the rotation angle of every triangle about its own normal, and the sense is sx sy sz: triangles in octants that differ in one sign turn in opposite senses. flTriangleState returns {centroid, outward normal, spin sense}.*)


(* ::Input::Initialization:: *)
flTriangleState[t_, f_Integer] := Module[{v = flPts[t][[flFaces[[f]]]], cen, n},
  cen = Mean[v]; n = Sign[Mean[flPts[1.][[flFaces[[f]]]]]];
  {cen, n/Sqrt[3], Times @@ n}];


(* ::Subsection:: *)
(*1.2 The conic: every vertex runs on an ellipse*)


(* ::Text:: *)
(*Vertex 1 is Cos[t] (0,1,1) + Sqrt[3] Sin[t] (0,1,-1): an ellipse in the plane x = 0 with semi-axes Sqrt[2] and Sqrt[6], centre at the jitterbug's centre. This is the closed form of the ellipse 3x^2 + y^2 = 6 - 2 Sqrt[5] found in earlier work by fitting known polyhedral close packings to the unfolding stages of the lattice; that work used a dodecahedral frame, which differs from this one by the rotation flDodecaFrame and the scale Sqrt[6]/(Sqrt[5]-1). flVertexEllipse gives {centre, u, w} with vertex = centre + Cos[t] u + Sin[t] w.*)


(* ::Input::Initialization:: *)
flVertexEllipse[i_Integer] := Module[{c0 = flPts[0][[i]], s0 = flPts[Pi/2][[i]]}, {{0,0,0}, c0, s0}];
flEllipseCurve[i_Integer, {t0_, t1_}] := ParametricPlot3D[flPts[t][[i]], {t, t0, t1}];


(* ::Subsection:: *)
(*1.3 The quaternion stage, closed*)


(* ::Text:: *)
(*The earlier work placed the jitterbug in the frame of a cube inscribed in a dodecahedron (Mathematica's standard orientation) and used quaternions to bring that cube to the coordinate axes. In matrix form the earlier jitterbug is a fixed rotation of this one: flPts[t] == flDodecaFrame . (k p[t]) up to the labelling of vertices, where p[t] are its vertices and k = Sqrt[6]/(Sqrt[5]-1), for every t (checked numerically to 1e-15 at four phases). The entries are 0, +-1 and the roots of 1 - 5x^2 + 5x^4, i.e. +-1/Sqrt[1+phi^2] and +-phi/Sqrt[1+phi^2]: a rotation by ArcTan[1/phi] composed with a permutation of axes.*)


(* ::Input::Initialization:: *)
flDodecaFrame = With[{a = GoldenRatio/Sqrt[1 + GoldenRatio^2], b = 1/Sqrt[1 + GoldenRatio^2]},
  {{0, -1, 0}, {a, 0, -b}, {b, 0, a}}];


(* ::Section:: *)
(*2 The lattice as rods and beads*)


(* ::Text:: *)
(*Scale the lattice so the cubic cell has side 1. Then the rods are fixed lines (they do not depend on t): y-rods at (x, z) = (1/2 + i, k), z-rods at (x, y) = (i, 1/2 + j), x-rods at (y, z) = (j, 1/2 + k), for integers i, j, k. This is the arrangement of the Cr chains in the A15 (Cr3Si) structure. All the motion is in the beads: on every rod the vertices sit at +-u about each face centre, with u = (s - c)/(2(c + s)). u = 0 is the octahedron, 1/4 the truncated-octahedral phase, 1/2 the cuboctahedron.*)


(* ::Input::Initialization:: *)
flU[t_] := (Sqrt[3] Sin[t] - Cos[t])/(2 (Cos[t] + Sqrt[3] Sin[t]));
flTofU[u_] := ArcTan[(1 + 2 u)/(Sqrt[3] (1 - 2 u))];  (* inverse of flU on [0, 1/2) *)
flUnitPts[u_] := {{0, 1/2, -u}, {0, 1/2, u}, {0, -1/2, u}, {0, -1/2, -u},
   {u, 0, 1/2}, {-u, 0, 1/2}, {-u, 0, -1/2}, {u, 0, -1/2},
   {1/2, u, 0}, {1/2, -u, 0}, {-1/2, -u, 0}, {-1/2, u, 0}};
flUnitEdge[u_] := Sqrt[1/4 + u^2 + (1/2 - u)^2];


(* ::Subsection:: *)
(*2.1 The cells exchange: jitterbug and co-jitterbug*)


(* ::Text:: *)
(*Every triangle of a jitterbug faces one corner of its cell, and the eight triangles facing a corner close up into a second jitterbug centred there: the co-jitterbug (also called the complement). Its vertices are the beads nearest the corner, and in the corner's own frame it is flUnitPts[1/2 - u] with the axes relabelled. flUnitEdge is symmetric under u -> 1/2 - u, so the co-jitterbug is made of the same rigid triangles. As u goes 0 -> 1/2 the centre jitterbug opens (octahedron -> cuboctahedron) and the corner one closes: the two BCC sublattices of cells exchange shapes while the rods stay put.*)


(* ::Input::Initialization:: *)
flCoJitterbug[u_] := Table[With[{sg = Sign[Mean[N@flUnitPts[0.3][[flFaces[[f]]]]]]},
    ({1, 1, 1}/2 - sg/2 + #) & /@ flUnitPts[u][[flFaces[[f]]]]], {f, 8}];
(* the corner-centred co-jitterbug as 8 triangles, each borrowed from one of the 8 cells around the corner {1,1,1}/2 *)


(* ::Text:: *)
(*True size: the triangles have edge Sqrt[6], so the unit picture is scaled by flDiameter[t] = Sqrt[6]/flUnitEdge[u]. The cell side is largest at u = 1/4 (t = Pi/3). An automatically ranged Graphics3D rescales every frame, which is why an animation of the lattice shows the rods standing still.*)


(* ::Section:: *)
(*3 Degrees of freedom*)


(* ::Text:: *)
(*Model: triangles as rigid bodies joined by spherical joints at shared vertices, equivalently a bar-and-joint framework with the 3 edges of every triangle as bars. One jitterbug: 12 joints, 24 bars, 6 internal mechanisms (Maxwell count 36 - 24 - 6, no self-stress), the known floppiness of Fuller's hinged model. A cubic block of n^3 jitterbugs sharing beads: rigidity-matrix rank gives 12 n - 6 internal infinitesimal mechanisms (n = 1..5). Periodic lattice: Bloch analysis gives zero modes only on the six lines k || <110> through the origin of the Brillouin zone; with the cell allowed to strain there are exactly 3 uniform mechanisms, and they integrate to the finite 3-parameter family flGeneralPts below.*)


(* ::Input::Initialization:: *)
flLatticeFramework[t_?NumericQ, n_Integer] := Module[{d = N@flDiameter[t], P = N@flPts[t], cells, verts, tris, idx, bars},
  cells = Flatten[Table[d {i, j, k}, {i, 0, n - 1}, {j, 0, n - 1}, {k, 0, n - 1}], 2];
  tris = Flatten[Table[(c + #) & /@ P[[f]], {c, cells}, {f, flFaces}], 1];
  verts = DeleteDuplicates[Flatten[tris, 1], Norm[#1 - #2] < 10^-8 &];
  idx = Nearest[verts -> "Index"];
  tris = Map[First@idx[#] &, tris, {2}];
  bars = DeleteDuplicates[Sort /@ Flatten[{{#1, #2}, {#2, #3}, {#1, #3}} & @@@ tris, 1]];
  <|"joints" -> verts, "bars" -> bars, "triangles" -> tris|>];
flRigidityMatrix[verts_, bars_] := SparseArray[Flatten[Table[
   With[{i = bars[[b, 1]], j = bars[[b, 2]], e = verts[[bars[[b, 1]]]] - verts[[bars[[b, 2]]]]},
    Join[Table[{b, 3 (i - 1) + a} -> e[[a]], {a, 3}], Table[{b, 3 (j - 1) + a} -> -e[[a]], {a, 3}]]], {b, Length[bars]}]],
  {Length[bars], 3 Length[verts]}];
flDOF[t_?NumericQ, n_Integer] := Module[{fw = flLatticeFramework[t, n], R, r, J, B},
  R = flRigidityMatrix[fw["joints"], fw["bars"]]; J = Length[fw["joints"]]; B = Length[fw["bars"]];
  r = Count[SingularValueList[N@Normal@R, Tolerance -> 0], x_ /; x > 10^-7];
  <|"n" -> n, "joints" -> J, "bars" -> B, "rank" -> r, "mechanisms" -> 3 J - 6 - r, "selfStresses" -> B - r, "maxwell" -> 3 J - 6 - B|>];


(* ::Subsection:: *)
(*3.1 Bloch analysis of the periodic lattice*)


(* ::Input::Initialization:: *)
flBlochSetup[t_?NumericQ] := Module[{d = N@flDiameter[t], P = N@flPts[t], red, reps, cls, bars},
  red[x_] := Module[{sh = Floor[x/d + 10^-9]}, {x - d sh, sh}];
  reps = DeleteDuplicates[First@red[#] & /@ P, Norm[#1 - #2] < 10^-8 &];
  cls[x_] := With[{r = red[x]}, {First@FirstPosition[reps, _?(Norm[# - r[[1]]] < 10^-8 &), {1}, Heads -> False], r[[2]]}];
  bars = Flatten[Table[{P[[f[[ab[[1]]]]]], P[[f[[ab[[2]]]]]]}, {f, flFaces}, {ab, {{1, 2}, {2, 3}, {1, 3}}}], 1];
  <|"reps" -> reps, "d" -> d, "bars" -> ({cls[#1], cls[#2], #1 - #2} & @@@ bars)|>];
flBlochMatrix[setup_, k_] := Module[{reps = setup["reps"], d = setup["d"], bars = setup["bars"], M},
  M = ConstantArray[0. I, {Length[bars], 3 Length[reps]}];
  Do[With[{i = bars[[b, 1, 1]], si = bars[[b, 1, 2]], j = bars[[b, 2, 1]], sj = bars[[b, 2, 2]], e = bars[[b, 3]]},
     M[[b, 3 i - 2 ;; 3 i]] += e Exp[I k . (d si)]; M[[b, 3 j - 2 ;; 3 j]] -= e Exp[I k . (d sj)]], {b, Length[bars]}]; M];
(* q is the wavevector in units of 1/cell side, so q = {Pi, Pi, 0} is a zone-edge point *)
flZeroModes[t_?NumericQ, q_List] := With[{s = flBlochSetup[t]},
  Count[SingularValueList[flBlochMatrix[s, q/s["d"]], Tolerance -> 0], x_ /; x < 10^-7]];
flUniformMechanisms[t_?NumericQ] := Module[{s = flBlochSetup[t], R0, E, M},
  R0 = Re@flBlochMatrix[s, {0, 0, 0}];
  E = With[{e = #[[3]]}, {e[[1]]^2, e[[2]]^2, e[[3]]^2, 2 e[[1]] e[[2]], 2 e[[2]] e[[3]], 2 e[[1]] e[[3]]}] & /@ s["bars"];
  M = Join[R0, E, 2];
  Length[M[[1]]] - MatrixRank[M, Tolerance -> 10^-8] - 3];


(* ::Subsection:: *)
(*3.2 The finite three-parameter family*)


(* ::Text:: *)
(*Give each rod direction its own bead offset: px on x-rods, py on y-rods, pz on z-rods, in an orthorhombic cell a1 x a2 x a3. All eight triangles are reflections of one another, so rigidity is three equations (flGeneralEdges == 6) in six unknowns. Fixing the offsets and solving for the cell gives a finite 3-parameter motion of the whole periodic lattice; the cubic jitterbug path is its diagonal px = py = pz = s - c.*)


(* ::Input::Initialization:: *)
flGeneralPts[{a1_, a2_, a3_}, {px_, py_, pz_}] := {{0, a2/2, -pz}, {0, a2/2, pz}, {0, -a2/2, pz}, {0, -a2/2, -pz},
   {px, 0, a3/2}, {-px, 0, a3/2}, {-px, 0, -a3/2}, {px, 0, -a3/2},
   {a1/2, py, 0}, {a1/2, -py, 0}, {-a1/2, -py, 0}, {-a1/2, py, 0}};
flGeneralEdges[{a1_, a2_, a3_}, {px_, py_, pz_}] := {(a1/2)^2 + (a2/2 - py)^2 + pz^2,
   (a1/2 - px)^2 + py^2 + (a3/2)^2, px^2 + (a2/2)^2 + (a3/2 - pz)^2};
flSolveCell[p : {_?NumericQ, _?NumericQ, _?NumericQ}, guess_: {3.5, 3.5, 3.5}] := Module[{a1, a2, a3, sol},
  sol = FindRoot[flGeneralEdges[{a1, a2, a3}, p] == {6, 6, 6}, Transpose[{{a1, a2, a3}, guess}]];
  {a1, a2, a3} /. sol];


(* ::Subsection:: *)
(*3.3 Mode analysis (P7): which mechanisms of a block are finite*)


(* ::Text:: *)
(*flModes[t, n] gives the internal mechanisms of the n^3 block (rigid motions removed), the self-stresses, and for each mechanism d the second-order score |P rho(d)|/|rho(d)|, where rho_b(d) = |d_i - d_j|^2 and P projects onto the self-stresses. A mechanism extends to second order exactly when its score is 0 (Connelly and Whiteley). With no self-stress, as for n = 1 and n = 2, the configuration is a regular point and all mechanisms are finite: the 2^3 block is an 18-dimensional manifold near the jitterbug configuration. For n = 3 there are 36 self-stresses and the configuration is singular. flFollow walks a mechanism with a predictor-corrector that keeps every bar length fixed; flMechanismsAt counts mechanisms at the point reached. Along such walks from the 3^3 block the count drops from 30 (along one random direction, step 0.01: 25 after distance 0.1, 22 after 0.2 and 0.3, 20 after 0.4), so several branches meet at the jitterbug configuration. The mode viewer of the companion web page is a port of these functions and reproduces these counts.*)


(* ::Input::Initialization:: *)
flBarLengths2[x_, bars_] := (#.#) & /@ (x[[#[[1]]]] - x[[#[[2]]]] & /@ bars);
flRigidMotions[x_] := Orthogonalize@Join[Table[Flatten[ConstantArray[UnitVector[3, a], Length[x]]], {a, 3}],
   Table[Flatten[Cross[UnitVector[3, a], #] & /@ x], {a, 3}]];
flMechanismsAt[x_, bars_] := 3 Length[x] - 6 - MatrixRank[N@Normal@flRigidityMatrix[x, bars], Tolerance -> 10^-8];
flModes[t_?NumericQ, n_Integer] := Module[{fw = flLatticeFramework[t, n], x, bars, R, ns, st, rig, mech, rho, score},
  x = N@fw["joints"]; bars = fw["bars"]; R = N@Normal@flRigidityMatrix[x, bars];
  ns = NullSpace[R, Tolerance -> 10^-8]; st = Orthogonalize@NullSpace[Transpose[R], Tolerance -> 10^-8];
  rig = flRigidMotions[x];
  mech = With[{proj = ns - (ns . Transpose[rig]) . rig},
    With[{sv = SingularValueDecomposition[proj]}, Transpose[sv[[3]]][[;; Count[Diagonal[sv[[2]]], x_ /; x > 10^-6]]]]];
  rho[d_] := With[{dd = Partition[d, 3]}, (#.#) & /@ (dd[[#[[1]]]] - dd[[#[[2]]]] & /@ bars)];
  score[d_] := With[{r = rho[d]}, If[st === {}, 0., Norm[st . r]/Norm[r]]];
  <|"joints" -> x, "bars" -> bars, "mechanisms" -> mech, "selfStresses" -> st, "scores" -> score /@ mech|>];
flFollow[x0_, bars_, dir_, h_, steps_] := Module[{x = x0, tau = Normalize[dir], L2 = flBarLengths2[x0, bars], R, M, r},
  Do[x = x + h Partition[tau, 3];
   Do[r = flBarLengths2[x, bars] - L2; If[Max[Abs[r]] < 10^-12, Break[]];
     R = N@Normal@flRigidityMatrix[x, bars]; x = x - Partition[LeastSquares[2 R, r], 3], {12}];
   R = N@Normal@flRigidityMatrix[x, bars];
   M = tau - Transpose[R] . LeastSquares[Transpose[R], tau]; tau = Normalize[M], {steps}];
  <|"x" -> x, "barError" -> Max[Abs[flBarLengths2[x, bars] - L2]], "distance" -> Norm[Flatten[x - x0]]|>];


(* ::Section:: *)
(*4 Pictures*)


(* ::Text:: *)
(*flLatticeGraphics draws an n x n x n block in unit-cell coordinates (rods fixed) or at true size. Triangles are coloured by spin sense (warm = +, cool = -); "spokes" marks each triangle with a centroid-to-vertex segment so the rotation is visible from frame to frame; "cut" removes cells beyond a plane x + y + z = cut to look inside; "co" highlights one co-jitterbug.*)


(* ::Input::Initialization:: *)
Options[flLatticeGraphics] = {"n" -> 2, "trueSize" -> False, "spokes" -> True, "rods" -> True, "cut" -> None,
   "co" -> False, "beads" -> True, "faceOpacity" -> 0.85};
flLatticeGraphics[u_?NumericQ, OptionsPattern[]] := Module[{n = OptionValue["n"], sc, P, cells, tris, warm, cool, rods, keep, spk, co},
  sc = If[OptionValue["trueSize"], Sqrt[6.]/flUnitEdge[u], 1.];
  P = N@flUnitPts[u]; warm = RGBColor[0.86, 0.45, 0.16]; cool = RGBColor[0.18, 0.42, 0.78];
  cells = Flatten[Table[{i, j, k}, {i, 0, n - 1}, {j, 0, n - 1}, {k, 0, n - 1}], 2];
  keep = If[OptionValue["cut"] === None, cells, Select[cells, Total[#] <= OptionValue["cut"] &]];
  tris = Flatten[Table[With[{sg = Times @@ Sign[Mean[N@flUnitPts[0.3][[f]]]]}, {sg, (c + #) & /@ P[[f]]}], {c, keep}, {f, flFaces}], 1];
  rods = If[OptionValue["rods"], Flatten@Table[{
       {RGBColor[0.85, 0.2, 0.2], Tube[{{m, 1/2 + h, -1/2}, {m, 1/2 + h, n - 1/2}}, 0.012]},
       {RGBColor[0.2, 0.3, 0.85], Tube[{{-1/2, m, 1/2 + h}, {n - 1/2, m, 1/2 + h}}, 0.012]},
       {RGBColor[0.85, 0.7, 0.1], Tube[{{1/2 + h, -1/2, m}, {1/2 + h, n - 1/2, m}}, 0.012]}},
      {h, -1, n - 1}, {m, 0, n - 1}], {}];
  (* rods: one coordinate an integer m (through cell centres), the other a half-integer h + 1/2 (on cell faces) *)
  spk = If[OptionValue["spokes"], {Black, AbsoluteThickness[2], Line[{Mean[#[[2]]], #[[2, 1]]}] & /@ tris}, {}];
  co = If[TrueQ[OptionValue["co"]], {EdgeForm[{Black, AbsoluteThickness[2]}], FaceForm[RGBColor[0.2, 0.65, 0.4, 0.9]],
      Polygon[{1, 1, 1} Floor[(n - 1)/2] + # & /@ #] & /@ flCoJitterbug[u]}, {}];
  Graphics3D[GeometricTransformation[{
     {EdgeForm[{GrayLevel[0.2], AbsoluteThickness[0.6]}], Opacity[OptionValue["faceOpacity"]],
      {If[#[[1]] > 0, warm, cool], Polygon[#[[2]]]} & /@ tris},
     spk, rods,
     If[OptionValue["beads"], {GrayLevel[0.15], Sphere[DeleteDuplicates[Flatten[tris[[All, 2]], 1], Norm[#1 - #2] < 10^-6 &], 0.03]}, {}],
     co}, ScalingTransform[{sc, sc, sc}]],
   Boxed -> False, Lighting -> "Neutral", SphericalRegion -> True,
   PlotRange -> If[OptionValue["trueSize"], sc {{-0.7, n - 0.3}, {-0.7, n - 0.3}, {-0.7, n - 0.3}}, All],
   ViewPoint -> {2.6, 1.7, 1.3}, ImageSize -> 420]];


(* ::Input::Initialization:: *)
flExplorer[] := Manipulate[
  flLatticeGraphics[u, "n" -> n, "trueSize" -> trueSize, "spokes" -> spokes, "cut" -> If[cutOn, cut, None], "co" -> coOn],
  {{u, 0.25, "bead offset u"}, 0, 0.5, Appearance -> "Labeled"},
  {{n, 2, "cells per side"}, {1, 2, 3}},
  {{trueSize, False, "true size (rods move)"}, {False, True}},
  {{spokes, True, "spin markers"}, {False, True}},
  {{coOn, False, "highlight a co-jitterbug"}, {False, True}},
  {{cutOn, False, "cut away"}, {False, True}},
  {{cut, 3, "keep i+j+k \[LessEqual]"}, 0, 6, 1},
  Bookmarks -> {"octahedron" :> (u = 0), "dodecahedral (co-icosahedron)" :> (u = N[1/(2 GoldenRatio^2)]),
    "truncated octahedral / A15" :> (u = 1/4), "icosahedron" :> (u = N[1/(2 GoldenRatio)]), "cuboctahedron" :> (u = 1/2)},
  SaveDefinitions -> True];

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
(*3.3 Mode analysis: which mechanisms of a block are finite*)


(* ::Text:: *)
(*flModes[t, n] gives the internal mechanisms of the n^3 block (rigid motions removed), the self-stresses, and for each mechanism d the second-order score |P rho(d)|/|rho(d)|, where rho_b(d) = |d_i - d_j|^2 and P projects onto the self-stresses. A mechanism extends to second order exactly when its score is 0 (Connelly and Whiteley). With no self-stress, as for n = 1 and n = 2, the configuration is a regular point and all mechanisms are finite: the 2^3 block is an 18-dimensional manifold near the jitterbug configuration. For n = 3 there are 36 self-stresses and the configuration is singular. flFollow walks a mechanism with a predictor-corrector that keeps every bar length fixed; flMechanismsAt counts mechanisms at the point reached. Along such walks from the 3^3 block the count drops well below 30 (one random direction, step 0.01: 16 after distance 0.1, 14 after 0.2 and 0.3, 13 after 0.4; other directions and correctors give between 3 and 25), so several branches meet at the jitterbug configuration. flFollow uses the same CGLS corrector as the page, so a walk takes the same path in both. The mode viewer of the companion web page is a port of these functions and reproduces these counts.*)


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
(* CGLS: minimum-norm least-squares solution of R x = b from x = 0, using only products with R and its transpose.
   The page uses the same iteration with the same limits, so a walk takes the same path in both. *)
flCGLS[R_, b_, maxIt_: 2000, tol_: 10^-15] := Module[{x = ConstantArray[0., Length[First[R]]], r = b, s, p, q, gamma, g0, alpha, g1, it = 0},
  s = r . R; p = s; gamma = s . s; g0 = gamma;
  While[it < maxIt && gamma > tol^2 Max[g0, 10^-300],
   q = R . p; If[q . q == 0, Break[]];
   alpha = gamma/(q . q); x += alpha p; r -= alpha q;
   s = r . R; g1 = s . s; p = s + (g1/gamma) p; gamma = g1; it++];
  x];
flFollow[x0_, bars_, dir_, h_, steps_] := Module[{x = x0, tau = Normalize[dir], L2 = flBarLengths2[x0, bars], R, r, s = 0., keep = 1., minKeep = 1.},
  Do[x = x + h Partition[tau, 3]; s += Abs[h];
   Do[r = (flBarLengths2[x, bars] - L2)/2; If[2 Max[Abs[r]] < 10^-11, Break[]];
     x = x - Partition[flCGLS[N@flRigidityMatrix[x, bars], r], 3], {10}];
   R = N@flRigidityMatrix[x, bars];
   tau = tau - flCGLS[R, R . tau]; keep = Norm[tau]; minKeep = Min[minKeep, keep]; tau = tau/keep, {steps}];
  <|"x" -> x, "barError" -> Max[Abs[flBarLengths2[x, bars] - L2]], "distance" -> s, "displacement" -> Norm[Flatten[x - x0]],
    "keep" -> keep, "minKeep" -> minKeep|>];


(* ::Subsection:: *)
(*3.4 Rod ends held in tracks*)


(* ::Text:: *)
(*A physical way to hold the rods: each rod ends in a small ball that runs in a track, so a row of ends stays in line, and each track is free to slide sideways. The model has rigid triangles, straight rods with beads that slide on them, and end planes at distance flTrackReach[n] from the centre of the block. For rods along axis f write b and c for the next two axes in cyclic order. A track is {end, q}: end is 1 or -1, and q = 1 or 2 says that the rods of a row share their b or their c coordinate at that end, so the track lies along the other one. A third entry is a label: tracks with the same label at the two ends are linked and move together. flTrackSets names the arrangements; "perpendicular" is the one drawn by the page (section 4.5), with tracks along b at the + end and along c at the - end.*)


(* ::Text:: *)
(*flTrackSystem[g, n, tracks, diagonal] sets up the unknowns (joints, then position and slope of every rod in the b and c directions, then track positions). diagonal lists rod families (1, 2, 3) given one more track at 45 degrees, holding two diagonal neighbours at the + end. flTrackEquations returns {residuals, Jacobian}. flTrackFreedoms counts internal freedoms and the rigid motions that remain.*)


(* ::Input::Initialization:: *)
flTrackSets = <|"none" -> {}, "one end" -> {{1, 2}}, "perpendicular" -> {{1, 2}, {-1, 1}}, "parallel" -> {{1, 2}, {-1, 2}},
   "parallel, linked" -> {{1, 2, 0}, {-1, 2, 0}}, "crossed, both ends" -> {{1, 2}, {1, 1}, {-1, 2}, {-1, 1}}|>;
flTrackReach[n_Integer] := 2. n;  (* half the largest width of the block: the cell side is at most 4 *)
flJointAxis = {3, 3, 3, 3, 1, 1, 1, 1, 2, 2, 2, 2};  (* the axis of the rod on which each vertex of flPts slides *)
flTrackSystem[g_Association, n_Integer, tracks_List: {}, diagonal_List: {}] := Module[
  {block = flBlock[g, n], a = g["a"], X, keyOf, keys, rodKeys, rodIndex, beads, o, nr, rows, rowKeys, rowIndex, pairs},
  X = (# - (n - 1)/2 a) & /@ flBlockJoints[block, g];
  (* a rod is {axis, kb, kc}: its b and c coordinates in half cell sides *)
  keyOf[x_, f_] := Join[{f}, Round[2 x[[#]]/a[[#]]] & /@ {Mod[f + 1, 3, 1], Mod[f + 2, 3, 1]}];
  keys = Table[keyOf[X[[v]], flJointAxis[[block["origin"][[v, 2]]]]], {v, Length[X]}];
  rodKeys = Union[keys]; nr = Length[rodKeys]; rodIndex = AssociationThread[rodKeys -> Range[nr]];
  beads = Table[{v, rodIndex[keys[[v]]], keys[[v, 1]]}, {v, Length[X]}];
  o = 3 Length[X];
  rows = Flatten[Table[{r, tr[[1]], tr[[2]], {rodKeys[[r, 1]], Last[tr] + If[Length[tr] == 3, 10, 0], tr[[2]], rodKeys[[r, 1 + tr[[2]]]], If[Length[tr] == 3, 0, tr[[1]]]}},
     {r, nr}, {tr, tracks}], 1];
  rowKeys = Union[rows[[All, 4]]]; rowIndex = AssociationThread[rowKeys -> Range[Length[rowKeys]]];
  rows = {#[[1]], #[[2]], #[[3]], rowIndex[#[[4]]]} & /@ rows;
  pairs = Table[First@Select[Flatten[Table[{i, j}, {i, nr}, {j, nr}], 1],
      rodKeys[[#[[1]], 1]] == f && rodKeys[[#[[2]]]] == rodKeys[[#[[1]]]] + {0, 2, 2} &], {f, diagonal}];
  <|"n" -> n, "reach" -> flTrackReach[n], "joints" -> Length[X], "bars" -> block["bars"], "beads" -> beads, "rodKeys" -> rodKeys, "rows" -> rows, "pairs" -> pairs,
    "rodOffset" -> o, "trackOffset" -> o + 4 nr, "size" -> o + 4 nr + Length[rowKeys],
    "x" -> N@Join[Flatten[X], Flatten[{#[[2]]/2 a[[Mod[#[[1]] + 1, 3, 1]]], #[[3]]/2 a[[Mod[#[[1]] + 2, 3, 1]]], 0, 0} & /@ rodKeys],
       Table[With[{f = k[[1]], q = k[[3]]}, k[[4]]/2 a[[Mod[f + q, 3, 1]]]], {k, rowKeys}]]|>];
flTrackEquations[sys_Association, x_List] := Module[{o = sys["rodOffset"], to = sys["trackOffset"], A = sys["reach"], rows, row, res = {}, jac = {}, add},
  row[terms_] := Module[{v = ConstantArray[0., sys["size"]]}, Do[v[[t[[1]]]] += t[[2]], {t, terms}]; v];
  add[f_, terms_] := (AppendTo[res, f]; AppendTo[jac, row[terms]]);
  Do[With[{b = 3 (bd[[1]] - 1) + Mod[bd[[3]] + q, 3, 1], s = 3 (bd[[1]] - 1) + bd[[3]], c = o + 4 (bd[[2]] - 1) + q},      (* bead on rod *)
     add[x[[b]] - x[[c]] - x[[c + 2]] x[[s]], {{b, 1}, {c, -1}, {c + 2, -x[[s]]}, {s, -x[[c + 2]]}}]], {bd, sys["beads"]}, {q, 2}];
  Do[With[{i = 3 (e[[1]] - 1), j = 3 (e[[2]] - 1)}, With[{d = x[[i + 1 ;; i + 3]] - x[[j + 1 ;; j + 3]]},                    (* edge of length Sqrt[6] *)
      add[d . d - 6, Join[Table[{i + k, 2 d[[k]]}, {k, 3}], Table[{j + k, -2 d[[k]]}, {k, 3}]]]]], {e, sys["bars"]}];
  Do[With[{c = o + 4 (w[[1]] - 1) + w[[3]], t = to + w[[4]]},                                                                (* rod end in track *)
     add[x[[c]] + w[[2]] A x[[c + 2]] - x[[t]], {{c, 1}, {c + 2, w[[2]] A}, {t, -1}}]], {w, sys["rows"]}];
  Do[With[{terms = Flatten[Table[With[{c = o + 4 (rs[[1]] - 1) + q, s = rs[[2]] (-1)^(q + 1)}, {{c, s}, {c + 2, s A}}], {rs, {{p[[2]], 1}, {p[[1]], -1}}}, {q, 2}], 2]},
     add[Total[#[[2]] x[[#[[1]]]] & /@ terms], terms]], {p, sys["pairs"]}];                                                  (* 45 degree track *)
  {res, jac}];
(* orthonormal rows spanning the null space, from the singular values; the cut is relative to the largest *)
flSVDNullSpace[M_?MatrixQ] := Module[{s = SingularValueDecomposition[N@M], d},
  d = Diagonal[s[[2]]]; Drop[Transpose[s[[3]]], Count[d, y_ /; y > 10^-8 First[d]]]];
flRankAbove[M_, tol_: 10^-7] := If[M === {}, 0, Count[SingularValueList[N@M, Tolerance -> 0], y_ /; y > tol]];
flTrackFreedoms[sys_Association, x_: Automatic] := Module[{y = Replace[x, Automatic -> sys["x"]], ns, onJoints, rigid},
  ns = flSVDNullSpace[Last@flTrackEquations[sys, y]];
  onJoints = ns[[All, ;; sys["rodOffset"]]];
  rigid = flRankAbove[onJoints] + 6 - flRankAbove[Join[onJoints, flRigidMotions[Partition[y[[;; sys["rodOffset"]]], 3]]]];
  <|"internal" -> Length[ns] - rigid, "rigid" -> rigid|>];


(* ::Text:: *)
(*Counts, by numerical rank (not proofs). Straight rods cut the 18 internal freedoms of the 2^3 block to 3, one cell side per direction, and end tracks do not change that: 3 for perpendicular tracks in the 2^3 and 3^3 blocks at u = 0.05, 0.13, 0.199, 0.25, 0.309, 0.4, 0.45, and in the 4^3 block at u = 0.199. What the tracks remove is turning: 3 rigid motions (translations) remain of 6. A single cell keeps 6 internal freedoms. A 45 degree track on one rod family makes two cell sides equal: in the 2^3 block one leaves 2 freedoms, and tracks on two families leave 1, the cubic jitterbug.*)


(* ::Text:: *)
(*flTrackWalk[sys, dir, h, steps] walks along the constraints from the symmetric state, projecting the direction at every step and correcting back to them. flRodErrors gives the largest angle, in degrees, by which rods of one family fail to be parallel and rods of different families fail to be perpendicular; flCellSides the mean rod spacing along x, y and z (for n of 2 or more). In walks of 25 steps of 0.04 from u = 0.199 the rods of a 2^3 block stay square to every digit shown, with or without tracks; in a single cell with perpendicular tracks they drift by more than 20 degrees, and linked parallel tracks prevent it.*)


(* ::Input::Initialization:: *)
flTrackWalk[sys_Association, dir_List, h_?NumericQ, steps_Integer] := Module[{x = sys["x"], v = dir, y, f, j, ns, ok = True, done = 0},
  Do[ns = flSVDNullSpace[Last@flTrackEquations[sys, x]]; v = (ns . v) . ns; v = v/Max[Abs[v]]; y = x + h v;
   Do[{f, j} = flTrackEquations[sys, y]; If[Max[Abs[f]] < 10^-11, Break[]]; y = y - PseudoInverse[j, Tolerance -> 10^-9] . f, {30}];
   ok = Max[Abs[First@flTrackEquations[sys, y]]] < 10^-9; If[! ok, Break[]];
   x = y; done++, {steps}];
  <|"x" -> x, "steps" -> done|>];
flRodErrors[sys_Association, x_List] := Module[{keys = sys["rodKeys"], o = sys["rodOffset"], d, dots, same},
  d = Table[Normalize@Normal@SparseArray[{keys[[r, 1]] -> 1., Mod[keys[[r, 1]] + 1, 3, 1] -> x[[o + 4 r - 1]], Mod[keys[[r, 1]] + 2, 3, 1] -> x[[o + 4 r]]}, 3], {r, Length[keys]}];
  dots = Flatten[Table[{keys[[r, 1]] == keys[[s, 1]], Abs[d[[r]] . d[[s]]]}, {r, Length[keys]}, {s, r - 1}], 1];
  same = Select[dots, First][[All, 2]];
  <|"parallel" -> N[ArcCos[Min[1., same]]/Degree], "square" -> N[ArcSin[Max[Select[dots, ! First[#] &][[All, 2]]]]/Degree]|>];
flCellSides[sys_Association, x_List] := Table[Mean@Flatten@Table[
    With[{pts = Table[{sys["rodKeys"][[r, 1 + q]]/2., x[[sys["rodOffset"] + 4 (r - 1) + q]]}, {r, Select[Range[Length[sys["rodKeys"]]], sys["rodKeys"][[#, 1]] == Mod[axis - q, 3, 1] &]}]},
     With[{k = pts[[All, 1]] - Mean[pts[[All, 1]]]}, k . pts[[All, 2]]/(k . k)]], {q, 2}], {axis, 3}];


(* ::Text:: *)
(*flRodTilt[sys] is the tilt caused by play between beads and rods: the RMS rod tilt, in radians, for unit RMS sideways displacement of every bead from its rod, with rigid triangles and play-free tracks. Smaller is stiffer. Without tracks, turning of the whole block is removed. For the 2^3 block at u = 0.199 it gives 0.81 without tracks, 0.69 for one end, 0.48 for perpendicular, 0.56 for parallel and 0.30 for crossed tracks at both ends; for the 3^3 block 0.34, 0.25, 0.19, 0.19 and 0.12.*)


(* ::Input::Initialization:: *)
flRodTilt[sys_Association] := Module[{j = Last@flTrackEquations[sys, sys["x"]], nb = 2 sys["joints"], z, s, k, resp, t, turn, nr = Length[sys["rodKeys"]]},
  z = flSVDNullSpace[j[[nb + 1 ;;]]];                                     (* motions with exact edges and tracks *)
  s = SingularValueDecomposition[j[[;; nb]] . Transpose[z]];
  k = Count[Diagonal[s[[2]]], y_ /; y > 10^-8 s[[2, 1, 1]]];
  resp = Transpose[z] . s[[3, All, ;; k]] . DiagonalMatrix[1/Diagonal[s[[2]]][[;; k]]] . Transpose[s[[1, All, ;; k]]];
  t = resp[[Flatten[Table[sys["rodOffset"] + 4 (r - 1) + {3, 4}, {r, nr}]]]];
  If[sys["rows"] === {},
   turn = Orthogonalize[Table[N@Flatten[With[{w = Cross[UnitVector[3, a], UnitVector[3, #[[1]]]]}, w[[{Mod[#[[1]] + 1, 3, 1], Mod[#[[1]] + 2, 3, 1]}]]] & /@ sys["rodKeys"]], {a, 3}]];
   t = t - Transpose[turn] . (turn . t)];
  Sqrt[Total[Flatten[t]^2]/nr]];


(* ::Section:: *)
(*4 The views of the web page*)


(* ::Text:: *)
(*This section is the specification of the companion web page (index.html): each function below has a counterpart there with the same meaning, and the defaults match the page's. A configuration is an association g = <|"a" -> {a1, a2, a3}, "p" -> {px, py, pz}|>: the cell is a box a1 x a2 x a3 and the beads on rods parallel to the x-, y- and z-axis sit at offsets +-px, +-py, +-pz from the face centres (section 3.2). The cubic jitterbug at bead offset u is flCubicGeometry[u]; flFreeGeometry[{u1, u2, u3}] gives the identical-cell configuration with unit offsets u_i = p_i/a_i on the three rod families, or Missing["NoRigidCell"] where none exists.*)


(* ::Input::Initialization:: *)
flCubicGeometry[u_?NumericQ] := With[{t = N@flTofU[Min[u, 0.4999]]},
  With[{c = Cos[t], s = Sqrt[3.] Sin[t]}, <|"a" -> 2 (c + s) {1., 1., 1.}, "p" -> (s - c) {1., 1., 1.}, "t" -> t|>]];
flFreeGeometry[uu : {_?NumericQ, _?NumericQ, _?NumericQ}] := Module[{a1, a2, a3, guess, sol, a, p},
  guess = flCubicGeometry[Mean[uu]]["a"];
  sol = Quiet@Check[FindRoot[flGeneralEdges[{a1, a2, a3}, uu {a1, a2, a3}] == {6, 6, 6}, Transpose[{{a1, a2, a3}, guess}]], $Failed];
  If[sol === $Failed, Return[Missing["NoRigidCell"]]];
  a = {a1, a2, a3} /. sol; p = uu a;
  If[AllTrue[a, # > 0 &] && Max[Abs[flGeneralEdges[a, p] - 6]] < 10^-8, <|"a" -> a, "p" -> p|>, Missing["NoRigidCell"]]];
flCellPts[g_Association] := flGeneralPts[g["a"], g["p"]];
flPhaseName[u_?NumericQ] := SelectFirst[{{0, "octahedron"}, {1/(2 GoldenRatio^2), "\"dodecahedral\" (co: icosahedron)"},
     {1/4, "truncated-octahedral (A15)"}, {1/(2 GoldenRatio), "icosahedron"}, {1/2, "cuboctahedron"}}, Abs[u - #[[1]]] < 0.004 &, {0, ""}][[2]];


(* ::Subsection:: *)
(*4.1 A block of cells*)


(* ::Text:: *)
(*flBlock[g, n] is the n x n x n block as a framework, built exactly as the page builds it: cells in the order (i, j, k), faces in the order of flFaces, joints numbered in order of first appearance. Each joint remembers the cell and local vertex it first came from, so flBlockJoints[block, g'] places the same joints in another configuration g' (used for the uniform tangents of section 4.4). The spin sense of a face is the sign product of its octant.*)


(* ::Input::Initialization:: *)
flFaceSense = Times @@ Sign[Mean[flGeneralPts[{2, 2, 2}, {0.3, 0.3, 0.3}][[#]]]] & /@ flFaces;
flFaceOctant = Sign[Mean[flGeneralPts[{2, 2, 2}, {0.3, 0.3, 0.3}][[#]]]] & /@ flFaces;
flBlock[g_Association, n_Integer] := Module[{P = flCellPts[g], a = g["a"], key, idx = <||>, origin = {}, tris = {}, bars},
  key[x_] := Round[x, 10.^-6];
  Do[With[{c = {i, j, k}},
     Do[With[{ids = Table[With[{x = P[[v]] + c a},
            If[! KeyExistsQ[idx, key[x]], idx[key[x]] = Length[origin] + 1; AppendTo[origin, {c, v}]]; idx[key[x]]], {v, flFaces[[f]]}]},
        AppendTo[tris, <|"ids" -> ids, "cell" -> c, "face" -> f, "sense" -> flFaceSense[[f]]|>]], {f, 8}]],
    {i, 0, n - 1}, {j, 0, n - 1}, {k, 0, n - 1}];
  bars = DeleteDuplicates[Flatten[Sort /@ {#[[{1, 2}]], #[[{2, 3}]], #[[{1, 3}]]} & /@ tris[[All, "ids"]], 1]];
  <|"n" -> n, "origin" -> origin, "triangles" -> tris, "bars" -> bars|>];
flBlockJoints[block_Association, g_Association] := With[{P = flCellPts[g], a = g["a"]}, (P[[#[[2]]]] + #[[1]] a) & /@ block["origin"]];


(* ::Subsection:: *)
(*4.2 Riding a triangle, and the cut plane*)


(* ::Text:: *)
(*flRideTransform gives the rigid motion that holds face 3 of the focus cell where it is in the reference configuration (the cubic one at u = 1/4, or the current one in the three-parameter mode): with F the frame (e1, e2, n) at the face's centroid, it is F_ref . F_current^-1. Applied to the whole picture it shows the twist that the cubic frame hides. flCutPlane gives {normal, offset} for the page's cut: a plane perpendicular to x, y, z or (1,1,1); the part kept is normal . x + offset >= 0, the near side. Triangles, spokes and rods are clipped exactly (flClipPolygon, flClipSegment); the focus cell is never clipped.*)


(* ::Input::Initialization:: *)
flTriangleFrame[{v1_, v2_, v3_}] := Module[{c = (v1 + v2 + v3)/3, e1, n, e2},
  e1 = Normalize[v1 - c]; n = Normalize[Cross[v2 - v1, v3 - v1]]; e2 = Cross[n, e1];
  AffineTransform[{Transpose[{e1, e2, n}], c}]];
flRideTransform[gRef_Association, g_Association, focus_List, view_] := Module[{tri},
  tri[gg_, vw_] := vw /@ (flCellPts[gg][[flFaces[[3]]]] + ConstantArray[focus gg["a"], 3]);
  TransformationFunction[TransformationMatrix[flTriangleFrame[tri[gRef, view[gRef]]]] . Inverse[TransformationMatrix[flTriangleFrame[tri[g, view[g]]]]]]];
flCutPlane[axis_, cut_?NumericQ, n_Integer, side_?NumericQ] := Module[{nrm, span, lowest},
  If[axis === None, Return[None]];
  nrm = Switch[axis, "x", {-1, 0, 0}, "y", {0, -1, 0}, "z", {0, 0, -1}, "d", -{1, 1, 1}/Sqrt[3.]];
  span = If[axis === "d", n side Sqrt[3.], n side]; lowest = If[axis === "d", -0.6 Sqrt[3.], -0.6];
  {nrm, lowest side + cut span}];
flClipPolygon[pts_List, None] := pts;
flClipPolygon[pts_List, {nrm_, off_}] := Module[{d = (nrm . # + off) & /@ pts, out = {}, m = Length[pts]},
  Do[With[{p = pts[[i]], q = pts[[Mod[i, m] + 1]], dp = d[[i]], dq = d[[Mod[i, m] + 1]]},
     If[dp >= 0, AppendTo[out, p]];
     If[dp dq < 0, AppendTo[out, p + dp/(dp - dq) (q - p)]]], {i, m}];
  out];
flClipSegment[{p_, q_}, None] := {p, q};
flClipSegment[{p_, q_}, {nrm_, off_}] := With[{dp = nrm . p + off, dq = nrm . q + off},
  Which[dp >= 0 && dq >= 0, {p, q}, dp < 0 && dq < 0, {},
   dp >= 0, {p, p + dp/(dp - dq) (q - p)}, True, {q + dq/(dq - dp) (p - q), q}]];


(* ::Subsection:: *)
(*4.3 The scene*)


(* ::Text:: *)
(*flScene[g, opts] draws what the page draws. Options, with the page's control in brackets: "n" (cells / side), "trueSize" (true size), "ride" (ride a triangle), "triangles", "spokes", "rods", "beads", "co" (co-jitterbug at the focus cell's +++ corner), "paths" (vertex paths of the focus cell), "ghost" (others' opacity), "focus" (focus cell, {i, j, k} from 0), "cutAxis" (None, "x", "y", "z", "d") and "cut" (cut at, 0 to 1). In the unit view each coordinate is divided by the cell side, so the rods stand still; at true size the edge is Sqrt[6]. "edges" draws the edges of the triangles ("edgeWidth" in points). Rods along x, y, z are blue, yellow, red (flRodColors), and "latticeTone" -> {brightness, colour strength} adjusts all the lattice colours through flTone. "tracks" and "loose" add the rod frame of section 4.5. Everything of one colour and opacity is drawn as one primitive with many parts, because drawing time depends mostly on the number of primitives: the triangles come from flDrawBlock[n], which lists the corners of the cells by number and is kept for each n, and flBlock is used only when joints are given. The page also draws small x, y, z axes in a corner of the view, which are not drawn here. "joints" -> X draws the block with its joints at X instead (the mode viewer). flLatticeGraphics[u, opts] is flScene[flCubicGeometry[u], opts].*)


(* ::Input::Initialization:: *)
flWarm = RGBColor["#d9732a"]; flCool = RGBColor["#2f6bc4"]; flCoColor = RGBColor["#2e9e62"];
flRodColors = {RGBColor["#3651c9"], RGBColor["#d4a915"], RGBColor["#c93434"]};  (* rods along x, y, z: blue, yellow, red *)
flTrackColors = {RGBColor["#6fa8ff"], RGBColor["#ffd83d"], RGBColor["#ff6b5e"]};  (* tracks along x, y, z *)
flCageColor = RGBColor["#a3a8ad"]; flEdgeColor = RGBColor["#1b232c"];
(* {brightness, colour strength} applied to a colour in hue-saturation-lightness terms, as on the page: brightness below 1 goes
   towards black and above 1 towards white; strength 0 is grey, 1 leaves the colour as it is *)
flTone[col_RGBColor, {b_?NumericQ, s_?NumericQ}] := Module[{c = N[List @@ ColorConvert[col, "RGB"]][[;; 3]], l, chroma, room, l2, sat},
  l = (Max[c] + Min[c])/2; chroma = Max[c] - Min[c]; room = 1 - Abs[2 l - 1];
  sat = If[chroma < 10^-9 || room < 10^-9, 0., Min[1, s chroma/room]]; l2 = If[b <= 1, l b, l + (1 - l) (b - 1)];
  RGBColor @@ Clip[l2 + If[sat == 0, 0. c, (c - l) sat (1 - Abs[2 l2 - 1])/chroma], {0, 1}]];
Options[flScene] = {"n" -> 2, "trueSize" -> False, "ride" -> False, "triangles" -> True, "spokes" -> True, "rods" -> True,
   "beads" -> True, "co" -> False, "paths" -> False, "ghost" -> 0.55, "focus" -> Automatic, "cutAxis" -> None, "cut" -> 0.6,
   "joints" -> None, "rodOpacity" -> 1, "tracks" -> False, "loose" -> False, "tilt" -> 0.7, "phase" -> 0,
   "edges" -> True, "edgeWidth" -> 1.5, "cage" -> True, "latticeTone" -> {1, 1}, "frameTone" -> {1, 1}, "frameOpacity" -> 1, "rodColors" -> Automatic, "trackColors" -> Automatic, "label" -> None, ImageSize -> 460};
(* for drawing: the corners of the n^3 cells and their triangles, straight from the cell numbers without looking for shared joints.
   "corners" has {cell, vertex of flPts} for every corner; "triangles" indexes it; "beads" are the corners left when those that two
   cells share for every u are counted once. All of it depends on n only, so it is kept. *)
flDrawBlock[n_Integer] := flDrawBlock[n] = Module[{cells = Tuples[Range[0, n - 1], 3], first},
  first = Values@PositionIndex[Round[Flatten[Table[c + v, {c, cells}, {v, flUnitPts[0.1]}], 1], 10.^-6]][[All, 1]];
  <|"cells" -> Developer`ToPackedArray[Flatten[ConstantArray[#, 12] & /@ cells, 1]], "vertices" -> Flatten[ConstantArray[Range[12], n^3]],
    "triangles" -> Developer`ToPackedArray[Flatten[Table[12 (m - 1) + flFaces, {m, n^3}], 1]], "beads" -> first,
    "cell" -> Flatten[ConstantArray[#, 8] & /@ Range[n^3]], "sense" -> Flatten[ConstantArray[flFaceSense, n^3]]|>];
flCellNumber[{i_, j_, k_}, n_] := (i n + j) n + k;  (* from 0, in the order of flDrawBlock *)
(* line pieces {{p, q}, ...} on the kept side of the plane, as one Line; only the pieces that cross it are cut one at a time *)
flClippedLines[{}, _] := {};
flClippedLines[segs_, None] := Line[segs];
flClippedLines[segs_, plane : {nrm_, off_}] := Module[{in = Total[UnitStep[segs . nrm + off], {2}], l},
  l = Join[Pick[segs, in, 2], DeleteCases[flClipSegment[#, plane] & /@ Pick[segs, in, 1], {}]]; If[l === {}, {}, Line[l]]];
flScene[g_Association, OptionsPattern[]] := Module[{n = OptionValue["n"], view, scale, X, focus, side, plane, idx, sense, inFocus, beads, tris, faces,
    triG, spokeG, rodG, rodTube, beadG, coG, pathG, frameG, edgeG, rodCols, tone, tracked, bare, trueSize, ride, a = g["a"], r, lo, hi},
  rodCols = Replace[OptionValue["rodColors"], Automatic :> flRodColors]; tone[c_] := flTone[c, OptionValue["latticeTone"]];
  bare = TrueQ[OptionValue["loose"]]; tracked = bare || TrueQ[OptionValue["tracks"]]; trueSize = tracked || OptionValue["trueSize"];
  view = If[trueSize, Function[gg, Identity], Function[gg, Function[x, x/gg["a"]]]];
  focus = Replace[OptionValue["focus"], Automatic :> ConstantArray[Floor[(n - 1)/2], 3]];
  scale = If[trueSize, {1., 1., 1.}, 1/a];
  side = If[trueSize, a[[1]], 1.];
  plane = flCutPlane[OptionValue["cutAxis"], OptionValue["cut"], n, side];
  If[bare, tris = {},
   If[OptionValue["joints"] === None,
    With[{b = flDrawBlock[n]}, X = flCellPts[g][[b["vertices"]]] + b["cells"] . DiagonalMatrix[a]; beads = X[[b["beads"]]];
     {idx, sense, inFocus} = {b["triangles"], b["sense"], 1 - Unitize[b["cell"] - 1 - flCellNumber[focus, n]]};
     (* one face of the co-jitterbug lies exactly on a triangle of the focus cell: leave that triangle to it *)
     If[OptionValue["co"], inFocus[[8 flCellNumber[focus, n] + First@FirstPosition[flFaceOctant, {1, 1, 1}]]] = 2]],
    With[{b = flBlock[g, n]["triangles"]}, X = beads = N@OptionValue["joints"];
     {idx, sense, inFocus} = {b[[All, "ids"]], b[[All, "sense"]], Boole[# === focus] & /@ b[[All, "cell"]]}]];
   X = X . DiagonalMatrix[scale]; beads = beads . DiagonalMatrix[scale];
   tris = Partition[X[[Flatten[idx]]], 3]];
  (* the triangles of one colour as one Polygon; the focus cell is never cut *)
  faces[s_, f_] := Module[{l = Pick[tris, 3 inFocus + sense, 3 f + s], in},
    If[f == 0 && plane =!= None && l =!= {}, in = Total[UnitStep[l . plane[[1]] + plane[[2]]], {2}];
     l = Join[Pick[l, in, 3], Select[flClipPolygon[#, plane] & /@ Pick[l, in, 1 | 2], Length[#] >= 3 &]]];
    If[l === {}, {}, {tone[If[s > 0, flWarm, flCool]], Polygon[l]}]];
  triG = If[OptionValue["triangles"] && ! bare, {EdgeForm[], {Opacity[OptionValue["ghost"]], faces[1, 0], faces[-1, 0]}, {faces[1, 1], faces[-1, 1]}}, {}];
  edgeG = If[OptionValue["edges"] && ! bare, {tone[flEdgeColor], AbsoluteThickness[OptionValue["edgeWidth"]],
     flClippedLines[Partition[Flatten[tris[[All, {1, 2, 2, 3, 3, 1}]], 1], 2], plane]}, {}];
  spokeG = If[OptionValue["spokes"] && ! bare, {GrayLevel[0.05], AbsoluteThickness[1.6],
     flClippedLines[Transpose[{Total[tris, {2}]/3, tris[[All, 1]]}], plane]}, {}];
  beadG = If[OptionValue["beads"] && ! bare, {GrayLevel[0.12], Sphere[If[plane === None, beads, Pick[beads, UnitStep[beads . plane[[1]] + plane[[2]]], 1]], 0.019 side]}, {}];
  {lo, hi} = {-0.5, n - 0.5}; r = 0.008 side;  (* bead and rod sizes as on the page: 0.045 and 0.019 of its 2.4 cell *)
  rodTube[f_, ends_] := With[{l = flClippedLines[Flatten[Table[# scale & /@ ends[h, m], {h, -1, n - 1}, {m, 0, n - 1}], 1], plane]},
    If[l === {}, {}, {tone[rodCols[[f]]], Tube[First[l], r]}]];
  rodG = If[OptionValue["rods"] && ! tracked, {Opacity[OptionValue["rodOpacity"]],
      rodTube[3, Function[{h, m}, {{m a[[1]], (h + 0.5) a[[2]], lo a[[3]]}, {m a[[1]], (h + 0.5) a[[2]], hi a[[3]]}}]],
      rodTube[1, Function[{h, m}, {{lo a[[1]], m a[[2]], (h + 0.5) a[[3]]}, {hi a[[1]], m a[[2]], (h + 0.5) a[[3]]}}]],
      rodTube[2, Function[{h, m}, {{(h + 0.5) a[[1]], lo a[[2]], m a[[3]]}, {(h + 0.5) a[[1]], hi a[[2]], m a[[3]]}}]]}, {}];
  coG = If[OptionValue["co"] && ! bare && OptionValue["joints"] === None,
    {tone[flCoColor], Opacity[0.85], Table[With[{cell = focus + (1 - flFaceOctant[[f]])/2},
       Polygon[view[g] /@ (flCellPts[g][[flFaces[[f]]]] + ConstantArray[cell a, 3])]], {f, 8}]}, {}];
  pathG = If[OptionValue["paths"] && ! bare && OptionValue["joints"] === None,
    {RGBColor["#0a8f4f"], AbsoluteThickness[2], Line[Transpose[Table[With[{gs = flCubicGeometry[0.5 s/48]},
         view[gs] /@ (flCellPts[gs] + ConstantArray[focus gs["a"], 12])], {s, 0, 48}]]]}, {}];
  frameG = If[tracked, GeometricTransformation[flRodFrame[g, n, If[bare, flFrameSize[g, n]["swing"] OptionValue["tilt"], 0], OptionValue["phase"], "cage" -> OptionValue["cage"], "latticeTone" -> OptionValue["latticeTone"],
      "frameTone" -> OptionValue["frameTone"], "frameOpacity" -> OptionValue["frameOpacity"], "rodColors" -> rodCols, "trackColors" -> OptionValue["trackColors"]], TranslationTransform[(n - 1)/2 a]], {}];
  ride = If[TrueQ[OptionValue["ride"]], flRideTransform[If[KeyExistsQ[g, "t"], flCubicGeometry[0.25], g], g, focus, view], TransformationFunction[IdentityMatrix[4]]];
  Graphics3D[GeometricTransformation[{triG, edgeG, spokeG, rodG, beadG, coG, pathG, frameG}, ride],
   Boxed -> False, Lighting -> "Neutral", SphericalRegion -> True, ViewPoint -> {2.6, 1.9, 2.1},
   PlotLabel -> OptionValue["label"], ImageSize -> OptionValue[ImageSize]]];
Options[flLatticeGraphics] = Options[flScene];
flLatticeGraphics[u_?NumericQ, opts : OptionsPattern[]] := flScene[flCubicGeometry[u], opts];
flSceneLabel[g_Association] := Module[{u = g["p"][[1]]/g["a"][[1]], t},
  If[KeyExistsQ[g, "t"], t = g["t"];
   Column[{Row[{"u = ", NumberForm[u, {4, 3}], "   t = ", NumberForm[t/Degree, {4, 1}], "\[Degree] (each triangle's turn about its normal)"}],
     Row[{"cell side ", NumberForm[g["a"][[1]], {4, 3}], " (edge \[Sqrt]6)   centroid radius 2 sin t = ", NumberForm[2 Sin[t], {4, 3}]}],
     Row[{"jitterbug: ", flPhaseName[u] /. "" -> "\[LongDash]", "   co-jitterbug: ", flPhaseName[1/2 - u] /. "" -> "\[LongDash]"}]}, BaseStyle -> {FontFamily -> "Menlo", 11}],
   Column[{Row[{"u = ", NumberForm[g["p"]/g["a"], {4, 3}], " per rod family"}],
     Row[{"cell a = ", NumberForm[g["a"], {4, 3}], "   edges ", NumberForm[Sqrt[flGeneralEdges[g["a"], g["p"]]], {5, 4}]}]}, BaseStyle -> {FontFamily -> "Menlo", 11}]]];


(* ::Subsection:: *)
(*4.4 The mode viewer*)


(* ::Text:: *)
(*flAnalyseBlock[g, n] is the page's analysis: the rigidity matrix of the block, its null space and the self-stresses, the six rigid motions removed, and the mechanisms ordered with the three uniform tangents of section 3.2 first (the cubic jitterbug direction, which is the sum of the three d/du_i, then two orthorhombic directions orthonormal to it), then the rest. Each mechanism carries its second-order score. flModeJoints[an, k, amp, phase] is the linear animation x + A Sin[phase] d with the largest joint displacement scaled to amp Sqrt[6]. flFollowMode[an, k, h, steps] walks mechanism k keeping every bar length fixed and reports the distance, the largest error in squared edge length and the cosine between the displacement and the mode: near 1 means a rigid path leaves along this mode; clearly below 1 at every step size means none does.*)


(* ::Input::Initialization:: *)
flOrthonormalise[vs_List, against_List: {}, tol_: 10^-8] := Module[{out = {}, v},
  Do[v = v0;
   Do[Do[v = v - (v . w) w, {w, Join[against, out]}], {2}];
   If[Norm[v] > tol Max[1, Norm[v0]], AppendTo[out, v/Norm[v]]], {v0, vs}];
  out];
(* Null space from the reduced row echelon form, free columns in increasing order: the canonical basis the page also uses,
   so that "mode k" means the same vector in both. *)
flRREFNullSpace[A_?MatrixQ, rtol_: 10^-9] := Module[{rr = RowReduce[A, Tolerance -> rtol Max[1, Max[Abs[A]]]], piv, free, m = Length[First[A]]},
  piv = Flatten[FirstPosition[#, x_ /; Abs[x] > 10^-6, {}, {1}, Heads -> False] & /@ rr];
  free = Complement[Range[m], piv];
  Table[Module[{v = ConstantArray[0., m]}, v[[f]] = 1.; MapIndexed[(v[[#1]] = -rr[[#2[[1]], f]]) &, piv]; v], {f, free}]];
flAnalyseBlock[g_Association, n_Integer] := Module[{block = flBlock[g, n], X, bars, R, ns, st, rig, uu, h = 10.^-5, tang, jb, uniform, others, rho, score, modes},
  X = N@flBlockJoints[block, g]; bars = block["bars"];
  R = N@Normal@flRigidityMatrix[X, bars];
  ns = flRREFNullSpace[R]; st = flOrthonormalise[NullSpace[Transpose[R], Tolerance -> 10^-8]];
  rig = flRigidMotions[X];
  uu = g["p"]/g["a"];
  tang = DeleteCases[Table[With[{gp = flFreeGeometry[uu + h UnitVector[3, i]], gm = flFreeGeometry[uu - h UnitVector[3, i]]},
      If[MissingQ[gp] || MissingQ[gm], Nothing, Flatten[flBlockJoints[block, gp] - flBlockJoints[block, gm]]/(2 h)]], {i, 3}], Nothing];
  jb = If[Length[tang] == 3, {Total[tang]}, {}];
  uniform = flOrthonormalise[Join[jb, tang], rig, 10^-6];
  others = flOrthonormalise[ns, Join[rig, uniform], 10^-7];
  rho[d_] := With[{dd = Partition[d, 3]}, (#.#) & /@ (dd[[#[[1]]]] - dd[[#[[2]]]] & /@ bars)];
  score[d_] := With[{r = rho[d]}, If[st === {} || Norm[r] == 0, 0., Norm[st . r]/Norm[r]]];
  modes = Join[MapIndexed[<|"v" -> #1, "label" -> If[#2[[1]] == 1, "uniform: jitterbug (cubic)", "uniform: orthorhombic " <> ToString[#2[[1]] - 1]], "uniform" -> True|> &, uniform],
    MapIndexed[<|"v" -> #1, "label" -> "mode " <> ToString[#2[[1]]], "uniform" -> False|> &, others]];
  modes = Append[#, "second" -> score[#["v"]]] & /@ modes;
  <|"g" -> g, "block" -> block, "X" -> X, "bars" -> bars, "rank" -> MatrixRank[R, Tolerance -> 10^-8],
    "mechanisms" -> 3 Length[X] - 6 - MatrixRank[R, Tolerance -> 10^-8], "selfStresses" -> Length[st],
    "maxwell" -> 3 Length[X] - 6 - Length[bars], "modes" -> modes, "L2" -> flBarLengths2[X, bars]|>];
flModeJoints[an_Association, k_Integer, amp_?NumericQ, phase_?NumericQ] := Module[{v = Partition[an["modes"][[k]]["v"], 3], mx},
  mx = Max[Norm /@ v]; an["X"] + amp Sqrt[6.] Sin[phase] v/mx];
flFollowMode[an_Association, k_Integer, h_?NumericQ, steps_Integer, dir_: 1] := Module[{d = an["modes"][[k]]["v"], res},
  res = flFollow[an["X"], an["bars"], dir d, h, steps];
  Append[res, "cos" -> Abs[Flatten[res["x"] - an["X"]] . d]/Max[10^-300, res["displacement"]]]];
flModeLabel[an_Association, k_Integer, follow_: None] := Module[{md = an["modes"][[k]]},
  Column[Join[{Row[{"block ", an["block"]["n"], "^3: ", Length[an["X"]], " joints, ", Length[an["bars"]], " bars, rank ", an["rank"]}],
     Row[{"mechanisms ", an["mechanisms"], "   self-stresses ", an["selfStresses"], "   Maxwell ", an["maxwell"]}],
     Row[{md["label"], ": ", If[md["second"] < 10^-7, "passes the second-order test", "blocked at second order (score " <> ToString[NumberForm[md["second"], 2]] <> ")"]}]},
    If[follow === None, {}, {Row[{"followed ", NumberForm[follow["distance"], {4, 3}], "   edge\.b2 error ", ScientificForm[follow["barError"], 2],
        "   direction kept cos ", NumberForm[follow["cos"], {5, 4}]}]}]], BaseStyle -> {FontFamily -> "Menlo", 11}]];


(* ::Subsection:: *)
(*4.5 The rod frame*)


(* ::Text:: *)
(*flRodFrame[g, n, tilt, phase] draws the page's rod-end tracks for the perpendicular arrangement of section 3.4, at true size and centred on the block: the ball-ended rods, the tracks and the fixed cubic cage along whose edges the tracks slide. A track is a cylinder with a slot along it, an eighth of a turn wide: the ball on the rod's end glides in the bore, the rod passes through the slot, and the ball, wider than the slot, cannot. A track ends in larger balls on thin stems, held in the same way by slotted cylinders of the same shape, "big" times larger, that form the edges of the cage. Of the four cage edges in each direction one carries two sets of tracks and so has two slots, two carry one set, and one carries none; on the shared edge the balls of the two sets alternate and never have to pass each other. Sizes are flRodEndSizes, and flRodEndPlay is the clearance of a ball in its bore. flFrameSize gives "ball", the distance from the centre to the planes that hold the axes of tracks and cage edges, "tube", the half-length of a track's cylinder, and "swing", how far a rod end can move at each end before the leaning rod has used up the play of both balls. The freedoms of section 3.4 are for balls that fit exactly. A track is kept square to the cage only by its fixed length between two cage edges, which is a second-order hold, so with play the block can rock: flFrameRock[g, n] is the angle at which a leaning rod uses up its play.*)


(* ::Text:: *)
(*With tilt > 0 each rod is swung the two ways the tracks leave free when the lattice is absent: along b at its + end and along c at its - end, keeping its length. flFrameRods gives {family, + ball, - ball} for every rod. flFrameCylinders gives the slotted cylinders as associations: "centre", "axis", "half" (half-length), "slots" (unit vectors), "scale", and for a track "family" and "end". flSlottedCylinders[list] draws any number of them as one mesh (flSlottedCylinder one, or a stretch of one), placed from the cross-section flCylinderSection, which is computed once for each axis, set of slots and scale. flRodEndDetail[g, n, k, end] is the page's close-up of one rod end, with the track cut open at the ball: rod k in the order of flFrameRods, end 1 or -1, with the options "width" for the zoom and "cut" -> False for the whole track. flTrackEndDetail[g, n, k, side] shows the ball at one end of track k in its cage cylinder. In flScene the option "tracks" -> True adds the frame (and sets true size), "loose" -> True leaves the lattice out, and "tilt" (0 to 1, a fraction of the swing) and "phase" set the swing. Rods and tracks follow one colour convention: blue, yellow, red for the axis x, y, z along which each lies, with lighter colours for the tracks (flTrackColors); the cage is grey. "cage" -> False leaves the cage out, and "frameTone" and "frameOpacity" adjust the tracks and cage apart from the lattice.*)


(* ::Input::Initialization:: *)
(* radii of the rod's ball, the rod and the bore; wall; angle cut out; the cage is "big" times larger; radius of the cage's corners *)
flRodEndSizes = <|"ball" -> 0.09, "rod" -> 0.024, "bore" -> 0.097, "wall" -> 0.02, "slot" -> Pi/4, "big" -> 1.5, "corner" -> 0.26|>;
flRodEndPlay := flRodEndSizes["bore"] - flRodEndSizes["ball"];
flFrameSize[g_Association, n_Integer] := With[{reach = If[KeyExistsQ[g, "t"], flTrackReach[n], n Sqrt[6.]], s = flRodEndSizes, play = flRodEndPlay},  (* a cell side is at most 4, or 2 Sqrt[6] when the families slide separately *)
  With[{ball = reach + 0.85}, <|"ball" -> ball, "tube" -> ball - s["big"] (s["bore"] + s["wall"]) - 0.04, "swing" -> Min[0.5, Sqrt[4 ball play - 2 play^2]]|>]];
flFrameRock[g_Association, n_Integer] := With[{ball = flFrameSize[g, n]["ball"]}, ArcCos[1 - flRodEndPlay/ball]];  (* ball (1 - Cos[angle]) == play at each end *)
flFrameRods[g_Association, n_Integer, tilt_: 0, phase_: 0] := Module[{a = g["a"], ball = flFrameSize[g, n]["ball"], k = -1, b, c, y, z, db, dc, half},
  Flatten[Table[b = Mod[f + 1, 3, 1]; c = Mod[f + 2, 3, 1]; y = (m - (n - 1)/2) a[[b]]; z = (h - n/2) a[[c]]; k++;
    db = tilt Sin[phase (1 + 0.13 Mod[k, 4]) + 2.4 k]; dc = tilt Sin[phase (1.1 + 0.11 Mod[k, 3]) + 1.7 k + 1];
    half = Sqrt[4 ball^2 - db^2 - dc^2]/2;  (* the rod keeps its length, 2 ball *)
    {f, half UnitVector[3, f] + (y + db) UnitVector[3, b] + z UnitVector[3, c],
     -half UnitVector[3, f] + y UnitVector[3, b] + (z + dc) UnitVector[3, c]},
    {f, 3}, {m, 0, n - 1}, {h, 0, n}], 2]];
flFrameCylinders[g_Association, n_Integer] := Module[{a = g["a"], size = flFrameSize[g, n], H, e = IdentityMatrix[3], tracks, cage},
  H = size["ball"];
  tracks = Flatten@Table[Module[{along = Mod[f + If[end > 0, 1, 2], 3, 1], slide, rows = If[end > 0, n + 1, n]}, slide = 6 - f - along;
     Table[<|"centre" -> end H e[[f]] + (t - (rows - 1)/2) a[[slide]] e[[slide]], "axis" -> along, "half" -> size["tube"], "slots" -> {-end e[[f]]}, "scale" -> 1, "family" -> f, "end" -> end|>, {t, 0, rows - 1}]],
    {f, 3}, {end, {1, -1}}];
  (* along the edge at s on the next axis p and t on the one after, q, slide the + tracks of family p if s is +, and the - tracks of family q if t is - *)
  cage = Flatten@Table[With[{p = e[[Mod[d + 1, 3, 1]]], q = e[[Mod[d + 2, 3, 1]]]},
     <|"centre" -> H (s p + t q), "axis" -> d, "half" -> H - 0.19, "slots" -> Join[If[s > 0, {-t q}, {}], If[t < 0, {-s p}, {}]], "scale" -> flRodEndSizes["big"]|>], {d, 3}, {s, {1, -1}}, {t, {1, -1}}];
  <|"tracks" -> tracks, "cage" -> cage|>];
(* the walls of slotted cylinders as one mesh. flCylinderSection is the part all cylinders with the same axis, slots and scale share,
   kept once made: "cross", the vertices' positions across the axis; "far", 0 at the lower end and 1 at the upper; "normals"; and
   "quads", four vertex numbers per facet. Outer wall, inner wall, end faces and slot sides have vertices of their own, so the
   edges between them stay sharp; end faces and slot sides are ordered to agree with their normals, or they would be lit from behind. *)
flCylinderSection[i_Integer, slots_List, k_, s_Association] := flCylinderSection[i, slots, k, s] = Module[{e = N@IdentityMatrix[3], x, y, r0, r1, angles, arcs, parts, sizes},
  x = e[[Mod[i + 1, 3, 1]]]; y = e[[Mod[i + 2, 3, 1]]]; r0 = k s["bore"]; r1 = k (s["bore"] + s["wall"]);
  angles = Sort[N@Mod[ArcTan[#.x, #.y] & /@ slots, 2 Pi]];
  arcs = If[angles === {}, {{0., 2. Pi}}, Transpose[{angles + s["slot"]/2, RotateLeft[angles] + ReplacePart[ConstantArray[0, Length[angles]], -1 -> 2 Pi] - s["slot"]/2}]];
  parts = Flatten[Table[Module[{w = Subdivide[arc[[1]], arc[[2]], Ceiling[(arc[[2]] - arc[[1]])/(Pi/20)]], d, m, strip, side},
      m = Length[w]; d = Outer[Times, Cos[w], x] + Outer[Times, Sin[w], y];
      strip = Table[{j, j + 1, m + j + 1, m + j}, {j, m - 1}];
      side[j_, sgn_, quad_] := {{r0, r1, r1, r0} ConstantArray[d[[j]], 4], {0, 0, 1, 1}, ConstantArray[sgn (-Sin[w[[j]]] x + Cos[w[[j]]] y), 4], {quad}};
      Join[{{Join[r1 d, r1 d], Join[0 w, 0 w + 1], Join[d, d], strip}, {Join[r0 d, r0 d], Join[0 w, 0 w + 1], -Join[d, d], strip},
        {Join[r0 d, r1 d], Join[0 w, 0 w], ConstantArray[-e[[i]], 2 m], strip}, {Join[r0 d, r1 d], Join[0 w, 0 w] + 1, ConstantArray[e[[i]], 2 m], Reverse /@ strip}},
       If[angles === {}, {}, {side[1, -1, {1, 2, 3, 4}], side[m, 1, {4, 3, 2, 1}]}]]], {arc, arcs}], 1];
  sizes = Length /@ parts[[All, 2]];
  <|"cross" -> N@Join @@ parts[[All, 1]], "far" -> N@Join @@ parts[[All, 2]], "normals" -> N@Join @@ parts[[All, 3]],
    "quads" -> Developer`ToPackedArray[Join @@ (parts[[All, 4]] + Most[FoldList[Plus, 0, sizes]])]|>];
(* {vertices, normals, quads} of one cylinder from lo to hi along its axis, measured from its centre *)
flCylinderMesh[cyl_Association, {lo_, hi_}] := With[{c = flCylinderSection[cyl["axis"], cyl["slots"], cyl["scale"], flRodEndSizes], ax = N@UnitVector[3, cyl["axis"]]},
  {c["cross"] + ConstantArray[cyl["centre"] + lo ax, Length[c["far"]]] + (hi - lo) Outer[Times, c["far"], ax], c["normals"], c["quads"]}];
flMeshGraphics[meshes_List] := GraphicsComplex[Join @@ meshes[[All, 1]],
  Polygon[Join @@ (meshes[[All, 3]] + Most[FoldList[Plus, 0, Length /@ meshes[[All, 1]]]])], VertexNormals -> Join @@ meshes[[All, 2]]];
flSlottedCylinder[cyl_Association, {lo_, hi_}] := flMeshGraphics[{flCylinderMesh[cyl, {lo, hi}]}];
flSlottedCylinder[cyl_Association] := flSlottedCylinder[cyl, cyl["half"] {-1, 1}];
flSlottedCylinders[cyls_List] := flMeshGraphics[flCylinderMesh[#, #["half"] {-1, 1}] & /@ cyls];
(* what tracks of equal length carry at their ends: discs closing the cylinders, stems, and the balls that run in the cage *)
flTrackEnds[cyls_List, H_] := Module[{s = flRodEndSizes, h = First[cyls]["half"], at},
  at[l_] := Flatten[Table[c["centre"] + side l N@UnitVector[3, c["axis"]], {c, cyls}, {side, {1, -1}}], 1];
  {Cylinder[Transpose[{at[h], at[h + 0.02]}], s["bore"] + s["wall"]], Cylinder[Transpose[{at[h], at[H]}], s["big"] s["rod"]], Sphere[at[H], s["big"] s["ball"]]}];
Options[flRodFrame] = {"cage" -> True, "latticeTone" -> {1, 1}, "frameTone" -> {1, 1}, "frameOpacity" -> 1, "rodColors" -> Automatic, "trackColors" -> Automatic};
flRodFrame[g_Association, n_Integer, tilt : (_?NumericQ) : 0, phase : (_?NumericQ) : 0, OptionsPattern[]] := Module[{s = flRodEndSizes, H = flFrameSize[g, n]["ball"], cyl = flFrameCylinders[g, n], rods = flFrameRods[g, n, tilt, phase], rodCols, trackCols, tone},
  rodCols = Replace[OptionValue["rodColors"], Automatic :> flRodColors]; trackCols = Replace[OptionValue["trackColors"], Automatic :> flTrackColors];
  tone[c_] := flTone[c, OptionValue["frameTone"]];
  {EdgeForm[], Table[With[{ends = Select[rods, First[#] == f &][[All, 2 ;; 3]]}, {flTone[rodCols[[f]], OptionValue["latticeTone"]], Cylinder[ends, s["rod"]], Sphere[Flatten[ends, 1], s["ball"]]}], {f, 3}],
   (* never quite opaque: in a scene with nothing transparent the renderer's coarser depth test lets the balls show through the walls *)
   {Opacity[Min[OptionValue["frameOpacity"], 0.999]],
     Table[With[{set = Select[cyl["tracks"], #["axis"] == d &]}, {tone[trackCols[[d]]], flSlottedCylinders[set], flTrackEnds[set, H]}], {d, 3}],
     If[OptionValue["cage"], {tone[flCageColor], flSlottedCylinders[cyl["cage"]], Sphere[N[H] Tuples[{1, -1}, 3], s["corner"]]}, {}]}}];
(* a ball at p on a rod or stem that leaves towards "away", in the cylinder cyl, cut open at the ball; the rest is drawn only as far as the box *)
flBallDetail[cyl_, p_, away_, {ballColor_, tubeColor_}, w_, cut_, size_] := Module[{s = flRodEndSizes, k = cyl["scale"], e = N@IdentityMatrix[3], i = cyl["axis"], c, out = cyl["slots"][[1]]},
  c = (p - cyl["centre"])[[i]];
  Graphics3D[{EdgeForm[], {ballColor, Sphere[p, k s["ball"]], Cylinder[{p, p + w Normalize[away]}, k s["rod"]]},
    {tubeColor, flSlottedCylinder[cyl, {Max[-cyl["half"], c - w], If[TrueQ[cut], c, Min[cyl["half"], c + w]]}]}},
   PlotRange -> Transpose[{p - 1.02 w, p + 1.02 w}], PlotRangePadding -> None, Boxed -> False, Lighting -> "Neutral",
   ViewPoint -> 3 (e[[i]] + 0.45 Cross[out, e[[i]]] + 0.25 out), ImageSize -> size]];
Options[flRodEndDetail] = {"width" -> 0.3, "tilt" -> 0, "phase" -> 0, "cut" -> True, ImageSize -> 360};
flRodEndDetail[g_Association, n_Integer, k_Integer: 1, end : (1 | -1) : 1, OptionsPattern[]] := Module[
  {rod = flFrameRods[g, n, flFrameSize[g, n]["swing"] OptionValue["tilt"], OptionValue["phase"]][[k]], p, q, cyl},
  {p, q} = If[end > 0, rod[[{2, 3}]], rod[[{3, 2}]]];
  cyl = First@MinimalBy[Select[flFrameCylinders[g, n]["tracks"], #["family"] == rod[[1]] && #["end"] == end &], Norm[Delete[p - #["centre"], {{#["axis"]}}]] &];
  flBallDetail[cyl, p, q - p, {flRodColors[[rod[[1]]]], flTrackColors[[cyl["axis"]]]}, OptionValue["width"], OptionValue["cut"], OptionValue[ImageSize]]];
Options[flTrackEndDetail] = {"width" -> 0.45, "cut" -> True, ImageSize -> 360};
flTrackEndDetail[g_Association, n_Integer, k_Integer: 1, side : (1 | -1) : 1, OptionsPattern[]] := Module[{cyls = flFrameCylinders[g, n], track, e, p, edge},
  track = cyls["tracks"][[k]]; e = UnitVector[3, track["axis"]]; p = track["centre"] + side flFrameSize[g, n]["ball"] e;
  edge = First@MinimalBy[cyls["cage"], Norm[Delete[p - #["centre"], {{#["axis"]}}]] &];
  flBallDetail[Append[edge, "slots" -> SortBy[edge["slots"], Norm[# + side e] &]], p, -side e, {flTrackColors[[track["axis"]]], flCageColor}, OptionValue["width"], OptionValue["cut"], OptionValue[ImageSize]]];


(* ::Subsection:: *)
(*4.6 Driving the lattice by its rods*)


(* ::Text:: *)
(*Make every vertex a bead that can only slide along its rod, and move the rods sideways (never along themselves) in three orthogonal sets. The rod positions are fixed by the three cell sides: z-rods at (m a1, (h + 1/2) a2), x-rods at (m a2, (h + 1/2) a3) in (y, z), y-rods at ((h + 1/2) a1, m a3) in (x, z). Moving the rods apart along x sets a1, and so on: three inputs. The rod-end tracks of section 3.4 allow these motions. With the rods held, the edge equations flGeneralEdges[a, p] == {6, 6, 6} are three equations in the three bead offsets p, with Jacobian determinant 72 Cos[t] - 24 Sqrt[3] Sin[t] along the cubic motion. That is nonzero except at t = Pi/3, so the rods fix the beads, and blocks of 1, 2 and 3 cells with beads on held rods have no mechanism at u = 0.15 or 0.35 and exactly one at u = 1/4.*)


(* ::Text:: *)
(*At every setting of the rods we sampled the edge equations have two real solutions or none (none once the cubic spacing leaves [2 Sqrt[3], 4]): one on the octahedral side (det > 0) and one on the cuboctahedral side (det < 0). Near the limits of the spacings one of the two can have a bead slightly outside 0 <= u <= 1/2, past its neighbour or past the face centre, and flRodSolutions, which keeps only offsets in that range, then gives a single configuration. On the cubic diagonal they are each other's co-lattice, u and 1/2 - u, since the edge length is the same at u and 1/2 - u (section 2.1). They meet where det = 0: the dead point, at the truncated-octahedral phase on the cubic diagonal. det changes sign between the two sides, so every path of identical-cell lattices from one side to the other passes through a dead point (det = 0). Rods alone cannot carry the lattice through; inertia, a spring that biases the beads, or a push on the beads can.*)


(* ::Text:: *)
(*Power. An ideal, frictionless mechanism transmits power without loss: rod force times rod speed equals bead force times bead speed. What grows near the dead point is the transmission ratio flRodTransmission[g], the largest bead speed per unit rod speed. By virtual work it is also the rod force needed per unit force resisting the beads (friction, gravity, inertia). On the cubic path it is |(Sqrt[3] Cos[t] + Sin[t])/(2 (Sqrt[3] Cos[t] - Sin[t]))|: 1 at the octahedral end, 5.2 at 5 degrees from the dead point, 25 at 1 degree, 250 at 0.1 degree, unbounded at the dead point. So the drive needs ever larger force at ever smaller speed there; the power is whatever the losses and loads take. In the other direction the lattice is a toggle: near the dead point a large load on the rods is held by small forces on the beads.*)


(* ::Input::Initialization:: *)
flRodJacobians[g_Association] := Module[{x, y, z, b1, b2, b3},
  <|"Jp" -> (D[flGeneralEdges[g["a"], {x, y, z}], {{x, y, z}}] /. Thread[{x, y, z} -> g["p"]]),
    "Ja" -> (D[flGeneralEdges[{b1, b2, b3}, g["p"]], {{b1, b2, b3}}] /. Thread[{b1, b2, b3} -> g["a"]])|>];
flRodDeterminant[g_Association] := Quiet[Det[flRodJacobians[g]["Jp"]], Det::luc];  (* singular at the dead point, as it should be *)
flRodTransmission[g_Association] := With[{J = flRodJacobians[g]},
  If[Abs[flRodDeterminant[g]] < 10^-12, Infinity, Max@SingularValueList[-Inverse[J["Jp"]] . J["Ja"]]]];
flRodSolutions[a : {_?NumericQ, _?NumericQ, _?NumericQ}] := Module[{x, y, z, ps},
  ps = Select[{x, y, z} /. NSolve[flGeneralEdges[N@a, {x, y, z}] == {6, 6, 6}, {x, y, z}, Reals], AllTrue[#/a, -10^-9 <= # <= 0.5 + 10^-9 &] &];
  SortBy[<|"a" -> N@a, "p" -> #, "det" -> flRodDeterminant[<|"a" -> N@a, "p" -> #|>],
       "side" -> If[flRodDeterminant[<|"a" -> N@a, "p" -> #|>] >= 0, "octahedral side", "cuboctahedral side"]|> & /@ ps, -#["det"] &]];
flRodTransmissionPlot[] := Plot[Abs[(Sqrt[3] Cos[t] + Sin[t])/(2 (Sqrt[3] Cos[t] - Sin[t]))], {t, Pi/6, Pi/2},
  PlotRange -> {0, 30}, Exclusions -> {Pi/3}, GridLines -> {{Pi/3}, None}, Frame -> True,
  FrameLabel -> {"phase t (dead point at \[Pi]/3)", "bead speed per unit rod speed"}, ImageSize -> 420];
flRodExplorer[] := Manipulate[
  With[{a = If[cubic, {ac, ac, ac}, {a1, a2, a3}]},
   With[{sol = flRodSolutions[a]},
    If[sol === {},
     Style["No bead configuration with rigid triangles for these rod spacings.", 14, Red],
     With[{c = If[Length[sol] == 1, First[sol], If[side === "octahedral side", First[sol], Last[sol]]]},
      flScene[KeyTake[c, {"a", "p"}], "n" -> n, "trueSize" -> True, "spokes" -> spokes, "tracks" -> tracks,
       "label" -> Column[{Row[{"rod spacings a = ", NumberForm[c["a"], {4, 3}], "   bead offsets u = ", NumberForm[c["p"]/c["a"], {4, 3}]}],
          Row[{c["side"], "   det \[PartialD]E/\[PartialD]p = ", NumberForm[c["det"], 3], "   bead speed per unit rod speed ",
            With[{tr = flRodTransmission[KeyTake[c, {"a", "p"}]]}, If[tr === Infinity, "\[Infinity]", NumberForm[tr, 3]]],
            If[Abs[c["det"]] < 1, Style["   near the dead point", Red], ""]}]}, BaseStyle -> {FontFamily -> "Menlo", 11}]]]]]],
  {{cubic, True, "move the three sets together"}, {False, True}},
  {{ac, 3.7, "rod spacing a"}, 2 Sqrt[3.] + 10^-6, 4., Appearance -> "Labeled"},
  {{a1, 3.6, "spacing along x"}, 3.2, 4.4, Appearance -> "Labeled"},
  {{a2, 3.9, "spacing along y"}, 3.2, 4.4, Appearance -> "Labeled"},
  {{a3, 3.8, "spacing along z"}, 3.2, 4.4, Appearance -> "Labeled"},
  {{side, "octahedral side", "beads on the"}, {"octahedral side", "cuboctahedral side"}},
  {{n, 2, "cells / side"}, {1, 2, 3}},
  {{spokes, True, "spin markers"}, {False, True}}, {{tracks, False, "rod-end tracks"}, {False, True}},
  ControlPlacement -> Left, SaveDefinitions -> True];


(* ::Subsection:: *)
(*4.7 The explorers*)


(* ::Text:: *)
(*flExplorer[] has the page's panels as controls: the motion (u, with the five named shapes as bookmarks), View (true size, ride a triangle, rod-end tracks, cells per side), Layers, Colours, Inside (focus cell, cut plane) and the three degrees of freedom. flModeExplorer[n, u] is the page's mode viewer for the n x n x n block at bead offset u: choose a mode, then either animate it linearly (phase, amplitude) or follow it with the edges kept rigid (follow distance; the walk is recomputed when the distance is released).*)


(* ::Input::Initialization:: *)
flExplorer[] := Manipulate[
  With[{g = If[free, Replace[flFreeGeometry[{ux, uy, uz}], _Missing -> flCubicGeometry[0.25]], flCubicGeometry[u]]},
   flScene[g, "n" -> n, "trueSize" -> trueSize, "ride" -> ride, "tracks" -> tracks, "loose" -> loose, "tilt" -> tilt, "phase" -> phase, "triangles" -> triOn, "edges" -> edgesOn, "edgeWidth" -> edgeWidth, "cage" -> cageOn,
    "latticeTone" -> {latBright, latSat}, "frameTone" -> {frBright, frSat}, "frameOpacity" -> frOpacity, "rodColors" -> {rodX, rodY, rodZ}, "trackColors" -> {trackX, trackY, trackZ}, "spokes" -> spokes, "rods" -> rodsOn,
    "beads" -> beadsOn, "co" -> coOn, "paths" -> pathsOn, "ghost" -> ghost, "focus" -> Clip[{fi, fj, fk}, {0, n - 1}],
    "cutAxis" -> cutAxis, "cut" -> cut,
    "label" -> If[free && MissingQ[flFreeGeometry[{ux, uy, uz}]], Style["no rigid cell for those offsets", Red], flSceneLabel[g]]]],
  {{u, 0.25, "u"}, 0, 0.5, Appearance -> "Labeled"},
  Delimiter, Style["View", Bold],
  {{trueSize, False, "true size (rods move apart)"}, {False, True}},
  {{ride, False, "ride a triangle"}, {False, True}},
  {{tracks, False, "rod-end tracks"}, {False, True}}, {{loose, False, "take the lattice out"}, {False, True}},
  {{tilt, 0.7, "tilt"}, 0, 1, Appearance -> "Labeled"}, {{phase, 0, "swing"}, 0, 20 Pi, ControlType -> Animator, AnimationRate -> 1.5, AnimationRunning -> False},
  {{n, 2, "cells / side"}, {1, 2, 3, 4}},
  Delimiter, Style["Layers", Bold],
  {{triOn, True, "triangle faces"}, {False, True}}, {{edgesOn, True, "triangle edges"}, {False, True}}, {{spokes, True, "spin markers"}, {False, True}},
  {{rodsOn, True, "rods"}, {False, True}}, {{beadsOn, True, "beads"}, {False, True}},
  {{coOn, False, "co-jitterbug at the focus cell's +++ corner"}, {False, True}},
  {{pathsOn, False, "vertex paths of the focus cell"}, {False, True}},
  {{ghost, 0.55, "others' opacity"}, 0, 1, Appearance -> "Labeled"},
  {{cageOn, True, "cage around the tracks"}, {False, True}},
  Delimiter, Style["Colours", Bold],
  {{rodX, flRodColors[[1]], "rods x"}, ColorSetter}, {{rodY, flRodColors[[2]], "rods y"}, ColorSetter}, {{rodZ, flRodColors[[3]], "rods z"}, ColorSetter},
  {{latBright, 1, "lattice brightness"}, 0.3, 1.8, Appearance -> "Labeled"}, {{latSat, 1, "lattice colour"}, 0, 2, Appearance -> "Labeled"},
  {{edgeWidth, 1.5, "edge width"}, 0.5, 4, Appearance -> "Labeled"},
  {{trackX, flTrackColors[[1]], "tracks x"}, ColorSetter}, {{trackY, flTrackColors[[2]], "tracks y"}, ColorSetter}, {{trackZ, flTrackColors[[3]], "tracks z"}, ColorSetter},
  {{frBright, 1, "tracks and cage brightness"}, 0.3, 1.8, Appearance -> "Labeled"}, {{frSat, 1, "tracks and cage colour"}, 0, 2, Appearance -> "Labeled"},
  {{frOpacity, 1, "tracks and cage opacity"}, 0.1, 1, Appearance -> "Labeled"},
  Delimiter, Style["Inside", Bold],
  {{fi, 0, "focus i"}, 0, 3, 1, Appearance -> "Labeled"}, {{fj, 0, "focus j"}, 0, 3, 1, Appearance -> "Labeled"}, {{fk, 0, "focus k"}, 0, 3, 1, Appearance -> "Labeled"},
  {{cutAxis, None, "cut plane"}, {None -> "none", "x", "y", "z", "d" -> "x+y+z"}},
  {{cut, 0.6, "cut at"}, 0, 1, Appearance -> "Labeled"},
  Delimiter, Style["Three degrees of freedom", Bold],
  {{free, False, "each rod family slides on its own"}, {False, True}},
  {{ux, 0.15, "u on x-rods"}, 0, 0.5, Appearance -> "Labeled"}, {{uy, 0.25, "u on y-rods"}, 0, 0.5, Appearance -> "Labeled"}, {{uz, 0.35, "u on z-rods"}, 0, 0.5, Appearance -> "Labeled"},
  Bookmarks -> {"octahedron" :> (u = 0), "\"dodecahedral\"" :> (u = N[1/(2 GoldenRatio^2)]), "truncated octahedral / A15" :> (u = 1/4),
    "icosahedron" :> (u = N[1/(2 GoldenRatio)]), "cuboctahedron" :> (u = 1/2)},
  ControlPlacement -> Left, SaveDefinitions -> True];
flModeExplorer[n : (_Integer) : 2, u : (_?NumericQ) : 0.25] := DynamicModule[{an = flAnalyseBlock[flCubicGeometry[u], n]},
  Manipulate[
   With[{fl = If[kind === "follow" && dist > 0, flFollowMode[an, k, 0.02, Max[1, Round[dist/0.02]], dir], None]},
    flScene[an["g"], "n" -> n, "trueSize" -> True, "co" -> False, "paths" -> False, "rodOpacity" -> 0.45,
     "joints" -> If[fl === None, flModeJoints[an, k, amp, phase], fl["x"]], "label" -> flModeLabel[an, k, fl]]],
   {{k, 1, "mode"}, Thread[Range[Length[an["modes"]]] -> (#["label"] <> If[#["uniform"], "", If[#["second"] < 10^-7, "  (2nd order ok)", "  (2nd order blocked)"]] & /@ an["modes"])], ControlType -> PopupMenu},
   {{kind, "animate", ""}, {"animate", "follow"}},
   {{amp, 0.35, "amplitude"}, 0, 1, Appearance -> "Labeled"},
   {{phase, Pi/2, "phase"}, 0, 2 Pi, ControlType -> Animator, AnimationRate -> 1.5, AnimationRunning -> False},
   {{dist, 0.2, "follow distance"}, 0, 1, ContinuousAction -> False, Appearance -> "Labeled"},
   {{dir, 1, "direction"}, {1 -> "forward", -1 -> "reverse"}},
   ControlPlacement -> Left, TrackedSymbols :> {k, kind, amp, phase, dist, dir}],
  SaveDefinitions -> True];

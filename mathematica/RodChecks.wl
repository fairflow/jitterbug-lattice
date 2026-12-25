(* ::Package:: *)

(* Recomputes the results quoted in section 4.6 of FlowerLattice.wl (driving the lattice by its rods) and compares them.
   Run:  wolframscript -file mathematica/RodChecks.wl
   Exit code 0 if every check passes, 1 otherwise. *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "FlowerLattice.wl"}]];
failed = 0;
check[label_, value_, expected_, tol_: 0] := Module[{ok = TrueQ[If[tol === 0, value === expected, Max[Abs[Flatten[{value - expected}]]] <= tol]]},
  If[! ok, failed++]; Print[If[ok, "pass  ", "FAIL  "], label, ": ", value, If[ok, "", Row[{"   expected ", expected}]]]];
cubic[t_] := flCubicGeometry[flU[t]];

(* the determinant and the transmission ratio along the cubic motion *)
phases = Range[0.55, 1.55, 0.1];
check["determinant is 72 Cos[t] - 24 Sqrt[3] Sin[t]: largest error", Max@Abs@Table[flRodDeterminant[cubic[t]] - (72 Cos[t] - 24 Sqrt[3] Sin[t]), {t, phases}], 0., 10^-10];
check["it is zero at the truncated-octahedral phase", flRodDeterminant[flCubicGeometry[0.25]], 0., 10^-10];
check["and the ratio is unbounded there", flRodTransmission[flCubicGeometry[0.25]], Infinity];
check["transmission formula: largest relative error", Max@Abs@Table[flRodTransmission[cubic[t]]/Abs[(Sqrt[3] Cos[t] + Sin[t])/(2 (Sqrt[3] Cos[t] - Sin[t]))] - 1, {t, phases}], 0., 10^-10];
check["transmission at the octahedral end, and 5, 1 and 0.1 degrees from the dead point", flRodTransmission[cubic[# Degree]] & /@ {30.001, 55, 59, 59.9}, {1., 5.2, 25.06, 248.35}, 0.01];

(* the ratio against bead displacements found by solving for the beads at slightly changed rod spacings, off the cubic path *)
Do[Module[{h = 10.^-5, p, J, found, svd},
   p[b_] := Select[flRodSolutions[b], #["side"] === side &][[1]]["p"];
   J = Transpose@Table[(p[a + h UnitVector[3, i]] - p[a - h UnitVector[3, i]])/(2 h), {i, 3}];
   check[Row[{"bead speed per unit rod speed at a = ", a, ", ", side, ", against finite differences"}],
    flRodTransmission[SelectFirst[flRodSolutions[a], #["side"] === side &]] - Max[SingularValueList[J]], 0., 10^-5]],
  {a, {{3.7, 3.7, 3.7}, {3.6, 3.9, 3.8}}}, {side, {"octahedral side", "cuboctahedral side"}}];

(* bead configurations for given rods: rigid triangles, and on the cubic diagonal u and 1/2 - u *)
Module[{as = {{3.7, 3.7, 3.7}, {3.6, 3.9, 3.8}, {3.75, 3.6, 3.95}}},
  check["edges squared are 6: largest error", Max@Abs@Table[flGeneralEdges[s["a"], s["p"]] - 6, {a, as}, {s, flRodSolutions[a]}], 0., 10^-9];
  check["sides of the two configurations", Table[#["side"] & /@ flRodSolutions[a], {a, as}], ConstantArray[{"octahedral side", "cuboctahedral side"}, 3]]];
Do[With[{s = flRodSolutions[{a, a, a}]}, check[Row[{"cubic spacing ", a, ": offsets u and 1/2 - u"}], {Length[s], Max[Abs[s[[1]]["p"]/a + s[[2]]["p"]/a - 1/2]] < 10^-8}, {2, True}]], {a, {3.47, 3.7, 3.99}}];
check["cubic spacing outside [2 Sqrt[3], 4]: configurations", Length[flRodSolutions[{#, #, #}]] & /@ {3.46, 4.001}, {0, 0}];

(* 400 random settings: two real solutions with determinants of opposite sign, or none; flRodSolutions keeps those with every offset in [0, 1/2] *)
Module[{x, y, z, roots, as, all},
  roots[a_] := Replace[{x, y, z} /. NSolve[flGeneralEdges[a, {x, y, z}] == {6, 6, 6}, {x, y, z}, Reals], Except[{{__?NumericQ} ..}] -> {}];
  SeedRandom[7]; as = RandomReal[{3.2, 4.6}, {400, 3}]; all = roots /@ as;
  check[Row[{"random settings (", Counts[Length /@ all], "): numbers of solutions, and signs of the determinants"}],
   {Union[Length /@ all], Union[MapThread[Function[{a, r}, If[r === {}, Nothing, Sort[Sign[flRodDeterminant[<|"a" -> a, "p" -> #|>]] & /@ r]]], {as, all}]]}, {{0, 2}, {{-1, 1}}}];
  With[{got = Length[flRodSolutions[#]] & /@ as, want = MapThread[Function[{a, r}, Count[r, p_ /; Min[p/a] >= -10^-9 && Max[p/a] <= 0.5 + 10^-9]], {as, all}]},
   check[Row[{"flRodSolutions gives those with 0 <= u <= 1/2 (", KeySort[Counts[got]], "): settings where it does not"}], Count[got - want, Except[0]], 0]]];

(* beads that can only slide along rods held still: motions left in blocks of 1, 2 and 3 cells per side *)
held[g_, n_] := Module[{block = flBlock[g, n], X, R, along}, X = N@flBlockJoints[block, g]; R = N@Normal@flRigidityMatrix[X, block["bars"]];
   along = MapIndexed[3 (#2[[1]] - 1) + flJointAxis[[#1[[2]]]] &, block["origin"]]; Length[X] - MatrixRank[R[[All, along]], Tolerance -> 10^-8]];
check["motions with the rods held, n = 1, 2, 3 at u = 0.15, 0.25, 0.35", Table[held[flCubicGeometry[u], n], {n, 3}, {u, {0.15, 0.25, 0.35}}], ConstantArray[{0, 1, 0}, 3]];

Print[If[failed == 0, "all checks passed", Row[{failed, " checks failed"}]]];
Exit[If[failed == 0, 0, 1]];

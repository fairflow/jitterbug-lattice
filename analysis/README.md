# Rod-end tracks: analysis

The rods end in small balls held in tracks. For the rods along axis *f*, the tracks at the + end lie along the next axis (cyclically) and those at the − end along the one after, so the two ends are at right angles. The page draws this arrangement under **View**, *Rod-end tracks*.

Notation: *u* is the bead offset as a fraction of the cell side (0 to ½); the triangle edge is √6. All results are numerical (matrix rank and random finite walks), not proofs. Triangles are rigid and rods straight.

## Freedoms

- With perpendicular end tracks, blocks of 2×2×2 and 3×3×3 have 3 internal freedoms at each of seven values of *u* from 0.05 to 0.45. A 4×4×4 block has 3 at *u* = 0.199, the one value tried. These are one cell side per direction.
- Without tracks the whole block can also move rigidly in 6 ways; the tracks leave 3 (translations), so the block cannot turn against the frame.
- A single cell has 6 internal freedoms, and its rods drift out of square by up to 26° in the walk tried.
- A track at 45°, holding two diagonal neighbours of one rod family, makes two cell sides equal. In a 2×2×2 block, one such track leaves 2 freedoms; tracks on two families leave 1, the cubic jitterbug motion. A third adds nothing. The equal sides also hold after a large finite walk.

## Tilt caused by play between beads and rods

RMS rod tilt in radians per unit of RMS bead play, with rigid triangles and play-free tracks. Smaller is stiffer.

| Block | u | no tracks | one end | perpendicular ends | parallel ends | crossed tracks, both ends |
|---|---|---|---|---|---|---|
| 2×2×2 | 0.1 | 1.46 | 1.14 | 0.65 | 1.02 | 0.45 |
| 2×2×2 | 0.199 | 0.81 | 0.69 | 0.48 | 0.56 | 0.30 |
| 2×2×2 | 0.4 | 0.94 | 0.53 | 0.40 | 0.39 | 0.26 |
| 3×3×3 | 0.1 | 0.58 | 0.30 | 0.22 | 0.23 | 0.14 |
| 3×3×3 | 0.199 | 0.34 | 0.25 | 0.19 | 0.19 | 0.12 |
| 3×3×3 | 0.4 | 0.24 | 0.22 | 0.17 | 0.17 | 0.11 |

## Running

Needs numpy and scipy. Each script takes under half a minute, except `tracks.py`, which repeats every arrangement.

- `tracks.py`: the constraint model and freedom counts.
- `chk.py`: do the rods stay square along a finite motion?
- `perp.py`: perpendicular ends over the motion, diagonal tracks, and the tilt table.
- `diag.py`: which freedom diagonal tracks leave, and the 4×4×4 count.

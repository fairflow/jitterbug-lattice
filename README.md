# The jitterbug lattice

Buckminster Fuller's *jitterbug* (*Synergetics*, 1975, §460) is eight rigid equilateral triangles joined at their corners. Twisting the triangles opens a regular octahedron into a cuboctahedron, Fuller's "vector equilibrium", passing through an icosahedron on the way. This repository fills space with jitterbugs: one at every point of a cubic lattice, with neighbours sharing their corners.

The web page (`index.html`, also at projects.fairflow.co.uk/jitterbug-lattice/) draws a block of the lattice in three.js. Seen at a fixed cell size, the lattice is a scaffold of straight rods in three directions that never move. The corners of the triangles slide along the rods like beads. The eight triangles around each cube corner form a second jitterbug, which closes as the centre ones open, so the two families of cells exchange shapes. Each triangle turns about its own axis by the phase angle, with neighbours turning in opposite senses. The page can hold one triangle still to show the whole lattice twisting about it, cut into the block, let each rod direction slide on its own (with identical cells the lattice has exactly three degrees of freedom), and compute and animate every way a block of cells can flex with the triangles kept rigid.

`mathematica/FlowerLattice.wl` is a Wolfram Language package with the same model, and `mathematica/FlowerLattice.nb` is a notebook generated from it, with the derivations as text and evaluated examples. Load the package with `Get["FlowerLattice.wl"]` (from the `mathematica` folder) and run `flExplorer[]` for an interactive view.

<p>
<img src="images/fig-web-co.png" width="32%" alt="A 2×2×2 block with the co-jitterbug at a cube corner">
<img src="images/fig-web-cut.png" width="32%" alt="A 3×3×3 block cut by the plane x+y+z">
<img src="images/fig-web-ride.png" width="32%" alt="True size, riding one triangle">
</p>

## Running it

- **The page.** Open `index.html` in a browser with WebGL, from a clone or at
  <https://projects.fairflow.co.uk/jitterbug-lattice/>. It loads three.js
  0.160.0 from jsDelivr, so it needs a network connection; there is no build
  step.
- **The package and notebook.** Need Mathematica.

## Files

| Path | What |
|---|---|
| `index.html` | the interactive page, self-contained apart from three.js |
| `mathematica/FlowerLattice.wl` | the Wolfram Language package |
| `mathematica/FlowerLattice.nb` | the notebook generated from it |
| `images/` | three screenshots of the page |

## Licence

Licensed under the GNU General Public License, version 3 or (at your option) any later version (SPDX: `GPL-3.0-or-later`); see `LICENSE`.

This page is one of five described at
<https://projects.fairflow.co.uk/visual-aids/>.

# Legacy scripts

The original scripts and notebooks of this repository, kept unchanged for reference. They are being replaced by the
`idsurf` package (`src/idsurf`):

| file | replaced by |
|---|---|
| `local_global.py`, `Local_global_nematic.ipynb`, `gui_local_global.py` | `idsurf.flatten` (`LocalGlobal`, `flatten`) |
| `Inverse desing baromophs.ipynb` | `idsurf.flatten.height_projection_design` (pattern part: Phase 4) |
| `phasor.py`, `pattern.py`, `marching_squares.py`, `close_cycle.py` | Phase 4 toolpaths |

The meshes they load from `data/` are now in `examples/data/`. They need `libigl`, `polyscope`, `shapely` and
`scikit-image`.

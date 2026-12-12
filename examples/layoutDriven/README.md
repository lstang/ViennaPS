# Layout-Driven Workflow Example

Reads a GDS layout, turns one of its layers into a patterned hard mask on a
level-set domain, runs a mask-protected isotropic etch whose lateral pattern
comes from that layout, and writes the resulting volume mesh to disk.

## What it does

1. **Read the layout** with `ps::GDSReader` (same idiom as
   `examples/GDSReader`) into a `ps::GDSGeometry` at `gridDelta = 0.01` um,
   fine enough for the smallest mask feature (~0.05 um).
2. **Build the domain**: a Si substrate plane (z &le; 0) sized by the layout
   bounds, plus a Si3N4 hard mask (z in [0, 0.15] um) built from GDS layer 0
   with `layerToLevelSet(0, 0., maskHeight, mask=true, blur=false)`.
   `mask=true` inverts the extruded layer, so the *drawn* polygons become the
   openings of the mask.
3. **Run the process**: `ps::IsotropicProcess` with an etch rate of
   0.05 um/s for the substrate and rate 0 for Si3N4. The etch therefore only
   proceeds through the layout-defined openings (0.1 um deep).
4. **Save the result** with `Domain::saveVolumeMesh` before and after the
   etch.

## Input asset

`examples/GDSReader/mask.gds` (copied next to the example binary by CMake):
one structure, three layers, GDSII database unit 1 nm, layout extent of
roughly 0.75 x 0.5 um with bars about 0.05 um wide. The reader converts all
coordinates to micrometers, which is the length unit of this example. Layer 0
(four long bars) is used as the etch-mask openings layer; the other layers are
not consumed here.

The path can be overridden with the first command-line argument:

```
layoutDriven.exe <path/to/file.gds>
```

## Artefacts

Written to the working directory of the process:

- `layoutDriven_initial_volume.vtu` - domain before the etch
- `layoutDriven_etched_volume.vtu` - domain after the etch

Both are VTK unstructured-grid volume meshes (one cell per material region),
viewable in ParaView.

## Honest gaps demonstrated

- **2D outline only.** GDSII stores a 2D mask outline. The GDS-to-level-set
  conversion (`GDSGeometry::layerToLevelSet`) extrudes it into a prismatic
  slab; no topography comes from the layout. All vertical dimensions
  (substrate depth, mask height) are example parameters, not layout data.
- **No material semantics in GDSII.** The mapping "layer 0 = openings of the
  Si3N4 etch mask" is a convention of this example.
- **No lithography step.** `GDSGeometry::addBlur` can blur a mask layer
  (aerial-image/proximity model), but it is a direct kernel convolution whose
  cost scales poorly with the ~0.75 x 0.5 um layout, so this example reads the
  drawn geometry directly (`blur=false`). The lithography models in
  `include/viennaps/models/psLithography.hpp` operate on a 1D profile stack,
  not on a level-set domain, so they cannot feed this flow directly today.
- **No `ProcessOrchestrator` scaffold.** The example runs a single process
  step directly. The multi-step orchestration (mask-to-process binding,
  parametric layout, multi-cell simulation) that the gap analysis calls for
  is future work.
- **Illustrative process parameters.** The etch rate/time are placeholders in
  a physically plausible range, not calibrated data. The etch model is a
  simple material-rate model (no angular dependence, no transport physics).
- **Simple GDS reader.** `psGDSReader.hpp` supports a GDSII subset (no PATH
  or TEXT records etc., see its header comment).

## Build and run

Enabled together with the other examples (`VIENNAPS_BUILD_EXAMPLES=ON`;
examples require OpenMP):

```
cmake --build build --config Release --target layoutDriven
cd build/examples/layoutDriven        # mask.gds is copied here by CMake
./Release/layoutDriven.exe            # or: ./Release/layoutDriven.exe path/to/file.gds
```

The binary needs an explicit GDS path or a `mask.gds` in its working
directory; it exits with a message instead of crashing when neither is found.

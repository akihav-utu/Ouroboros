# Add a trajectory

Adds a sequence of geometries (frames) of one molecule and plays them as
an NGL trajectory: a geometry optimisation
([`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md)),
a normal mode
([`addNormalMode()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md)),
a scan or an MD run. The frames are sent as a multi-model PDB file
(bonds from the first frame) and loaded by the Ouroboros render hook
with NGL's `asTrajectory` option.

## Usage

``` r
addTrajectory(
  NGLVieweR,
  frames,
  representation = "ball+stick",
  param = list(),
  timeout = 50,
  step = 1,
  interpolateType = "",
  interpolateStep = 5,
  mode = c("loop", "once"),
  direction = c("forward", "backward", "bounce"),
  play = TRUE,
  name = "trajectory"
)
```

## Arguments

- NGLVieweR:

  An NGLVieweR widget.

- frames:

  A list of molecules (anything
  [`as_molecule()`](https://akihav-utu.github.io/Ouroboros/reference/as_molecule.md)
  accepts, all with the same atoms), a multi-frame XYZ file or text, or
  the result of
  [`geomopt_trajectory()`](https://akihav-utu.github.io/Ouroboros/reference/geomopt_trajectory.md).

- representation, param:

  NGL representation and its parameters.

- timeout:

  Milliseconds per frame.

- step:

  Frames to advance per step.

- interpolateType:

  `""` (none), `"linear"` or `"spline"` interpolation between frames,
  with `interpolateStep` intermediate steps.

- interpolateStep:

  Number of interpolated steps.

- mode:

  `"loop"` or `"once"`.

- direction:

  `"forward"`, `"backward"` or `"bounce"`.

- play:

  Start playing.

- name:

  Name of the NGL component.

## Value

The widget.

## Details

The widget's other molecules stay visible; start with
`NGLVieweR_mole(frames[[1]], representation = NULL)` to show only the
trajectory.

## See also

[`normal_mode_frames()`](https://akihav-utu.github.io/Ouroboros/reference/normal_mode_frames.md),
[`write_pdb()`](https://akihav-utu.github.io/Ouroboros/reference/write_pdb.md).

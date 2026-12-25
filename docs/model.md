# Model and validation

## State and boundary conditions

A 51 × 5 grid spans 300 × 45 mm. Each node has three translational degrees of freedom. The center surface carries 0.057 kg/m with half weights at boundaries. The effective thickness is 1.2 mm. All computations use SI units, with gravity along negative Y. The static roller axis follows Z. Its lateral surface has radius 50 mm and 96 sectors, each split into two triangles. The end caps and axle in the video are decorative.

Row 0 stays at X = −150 mm, Y = 56 mm. Row 50 starts at X = 150 mm at the same height. Its center follows an approximate involute of the roller. The angle increases smoothly from 0 to 1.76 radians between 0.5 and 3.35 s. The total run is 4 s. The jaw angle parameter describes the input path. It does not measure the contact arc. All interior positions come from the solve.

## One time step

1. Predict motion using gravity and exponentially damped velocity. Impose the end rows. Find candidate roller contacts and candidate non-neighbor strip pairs in swept boxes.
2. Assemble the backward Euler inertial term and elastic gradients. Lengthwise and transverse edges resist stretch. Cell derivatives resist shear. Second differences penalize bending and mixed differences penalize twist.
3. Add normal penalty forces and regularized tangential friction. The roller has a 0.630 mm penalty threshold, a 0.600 mm clearance test and friction coefficient 0.25. Self-contact uses a 1.240 mm penalty threshold and 1.200 mm clearance. Coefficients are illustrative.
4. Solve the banded Gauss–Newton system with LDLᵀ factorization and apply rank-one updates for nonlocal fold contacts. Each trial allows up to 16 iterations. The solver rejects a final maximum nodal correction above 1 mm. This guard is not an accuracy bound.
5. Check the swept triangles again. Subdivide uncertain time intervals and reject unresolved clearances. Rebuild contact candidates when needed. At most six trials are allowed per substep. A failed check stops the run.

The implementation uses one simulation per process with shared scratch storage. The reference step is 1/1080 s. The solver saves every 36th substep. It assumes small increments and nondegenerate triangles. Large changes to the motion can trigger unresolved contact.

## Output

| CSV field | Meaning |
| --- | --- |
| frame | Integer 0 through 120 inclusive. Divide by 30 for seconds. |
| row, col | Zero-based material grid indices, along and across the strip |
| x_m, y_m, z_m | World coordinates in meters |
| normal_N | Sum of roller contact normal magnitudes for the entire frame, repeated at each node |

The normal sum depends on the penalty model and discretization. It is distinct from net load, jaw force and axial tension.

## Checks and limits

The C++ tests cover mid-step crossing, a separated pass, thickness, moving folds, opposing forces and a friction bound. The Python test checks numbering, finite coordinates, anchor position, clearance of sampled nodes, sag, strain and contact during the final hold. Swept checks run inside the integrator on every substep.

This release does not validate grid convergence, a self-folding trajectory, material calibration, free grasp, a rotating bearing, retraction, slot insertion or motion after release. The synthetic output cannot replace measured robot or egocentric trajectories.

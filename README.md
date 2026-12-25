# Ego seatbelt simulation

[中文说明](docs/README.zh-CN.md) · [Demo video](docs/demo.mp4) · [Solver notes](docs/model.md) · [MIT](LICENSE)

A small, reproducible experiment in **flexible webbing contact**. A 300 mm strip settles under gravity. A prescribed end jaw then draws the strip around a fixed roller and holds it in place. The orange surface shows the computed mesh. The chart tracks the sum of normal contact forces on the roller.

[![Simulated webbing bending around the roller, with the contact force trace](docs/preview.png)](docs/demo.mp4)

The project grew out of work on transferring egocentric manipulation trajectories to robots. This public example isolates the contact problem with synthetic geometry and motion. It contains no human recordings, robot assets, or factory data. Neither end is released. The example cannot establish physical grasp stability, slot insertion, or completion of a robot task.

## Run

Use GNU Make, a C++17 compiler and Python 3.8+ on Linux. The solver uses the C++ standard library. The tests need no Python packages. Tested with GCC 13 on Linux.

```sh
git clone https://github.com/RCSGalileo/ego-seatbelt-simulation.git
cd ego-seatbelt-simulation
make test
```

This builds the solver, runs four simulated seconds and checks **all 121 frames** including the initial state. Use `make demo` to simulate without the tests. The output is `build/motion.csv`. A failed solve exits with an error and can leave a partial CSV. Use only complete runs.

| Quantity | Reference run | How to read it |
| --- | ---: | --- |
| Midpoint drop at 0.5 s | 5.370 mm | Both ends stationary through frame 15 |
| Peak absolute axial strain | 0.1141% | Maximum over lengthwise edges in saved frames |
| Peak normal force sum | 1.928 N | Scalar sum at sampled times, dependent on contact parameters |

These values characterize this synthetic mesh and time step. They are regression references, not measured material properties or safety limits.

## Recreate the video

The included [MP4](docs/demo.mp4) plays at half speed. To render it again, install Pillow, DejaVu fonts and FFmpeg with libx264. The optional renderer uses the reference mesh dimensions and drum geometry.

```sh
# Example for Debian or Ubuntu
sudo apt install python3-pil fonts-dejavu-core ffmpeg
python3 tools/render.py
```

The renderer reads the saved node coordinates and writes `build/preview.png` and `build/demo.mp4`. Set `FFMPEG` to select another executable. Rendering has no effect on the simulation.

## Explore the experiment

- [Motion and integration](src/demo.cpp) — change `jaw(t)` to vary the prescribed path. The first row stays fixed. Only the last row follows this command.
- [Elasticity](src/elastic.hpp) — axial and transverse stretch, shear, bending and twist, with a banded linear solve.
- [Contact](src/contact.hpp) and [geometry](src/geometry.hpp) — mesh proximity, friction and swept clearance checks.
- [Self-contact](src/fold.hpp) — nonlocal coupling between nearby folds. The default wrap has no deliberate folds. [Separate tests](tests/contact.cpp) exercise moving triangles and patch friction.

See [model assumptions and units](docs/model.md) before changing geometry. The regression checks target the default example. Keep a baseline run for comparison.

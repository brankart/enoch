# EnOCH visualization (Python)

Figures and animations from EnOCH trajectory files.

## Environment

```sh
python3 -m venv visualization/.venv          # Python ≥ 3.10
source visualization/.venv/bin/activate
pip install --only-binary=netCDF4 -r visualization/requirements.txt
```

`requirements.txt` gives minimum versions (any Python ≥ 3.10); the exact
versions tested (macOS, Python 3.12) are in `requirements-tested.txt`. On
clusters, use a recent Python module if the default `python3` is old (e.g.
`module load cray-python` on Adastra) before creating the environment.

Run the tools from the `visualization` directory, or add it to `PYTHONPATH`.

## Trajectory map

```sh
python -m enoch_viz.trajectories traj_A_m1.nc traj_A_m2.nc --grid mesh_mask.nc \
    --color source --max-particles 500 -o map.png
```

- One panel per file (e.g. ensemble members), shared extent and colour scale.
- `--color source`: release sites in fixed categorical order (a single colour
  beyond 8 sites); `--color <tracer>`: sampled tracer on a sequential blue ramp
  with colour bar; `--color none`: single ink.
- Dots: start positions; crosses: positions where particles were lost.
  Land (surface `tmask = 0`) from `--grid`.
- `--max-particles`: reproducible random subset (`--seed`).

## Animation

```sh
python -m enoch_viz.animate traj_A_m1.nc --grid mesh_mask.nc --tail 4 --fps 8 -o anim.gif
```

One frame per output time (dates of a regular clock, see below); `.mp4` needs
ffmpeg (not required for `.gif`).

## Particles of several members (animation)

```sh
python -m enoch_viz.particles work/output                       # all members and labels -> particles.gif
python -m enoch_viz.particles work/output --members 1 2 --labels sites \
    --region 53 60 -22 -14 --dot-size 4 --grid grid.nc -o spread.gif
python -m enoch_viz.particles work/output --frame 24 -o day3.png  # one frame
```

One frame per date of a regular clock: every particle present at that date
(released, and not lost or completed) is a dot, coloured by its member; the
model land is shaded light grey and the model coastline (edges between land and
ocean cells) drawn in black.

**Dates of the frames.** In the trajectory files, observation k of a particle
is k output intervals after its own release (`time(trajectory, obs)`).
- **Clock:** the animations use a regular clock with the output interval,
  from the first observation of all the files read.
- **Positions:** a particle whose observations fall on that clock is drawn at
  its exact position. A particle released between two clock dates (uniform
  release on the time-step clock) is drawn at a position interpolated
  linearly in time between its two observations around the date. This is for
  display only; the files keep the exact observations.
- **Older files:** files written before this layout (`time(obs)`) are read
  too.

| Option | Default | Meaning |
|---|---|---|
| `paths` | `.` | trajectory files, or directories holding them (`*.nc`; member and label read from the file attributes; `--part` files joined) |
| `--members` | all found (first 8 if more) | members to draw; at most 8 (one categorical colour each, fixed per member) |
| `--labels` | all found | labels of the particle sets |
| `--region LON0 LON1 LAT0 LAT1` | extent of the particles + 5 % | map region [°] |
| `--dot-size` | 2.5 | dot diameter [points] |
| `--grid` | `input.grid_file` of the files, if found | NEMO `mesh_mask` or CROCO grid file (land, coastline) |
| `--every` | 1 | draw one output time in `every` |
| `--fps` | 8 | frames per second |
| `--frame` | -1 (last) | frame written when the output is `.png` |
| `--max-particles` | all | random subset per member and label (`--seed`) |
| `-o` | `particles.gif` | `.gif`, `.mp4` (needs ffmpeg) or `.png` |

Dates in the titles are the offsets from the time origin of the files (calendar
ignored, as in EnOCH). Longitudes are not wrapped across the date line.

## Tests

```sh
cd visualization && python -m unittest discover -s tests
```

Colours follow the reference palette of the data-viz guidelines
(`enoch_viz/style.py`): light mode only; the palette validator was not run in
this environment (Node.js not installed), the values are the documented,
validated reference ones.

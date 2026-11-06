# EnOCH visualization (Python)

Figures and animations from EnOCH trajectory files.

## Environment

```sh
python3 -m venv visualization/.venv          # Python ≥ 3.10
source visualization/.venv/bin/activate
pip install --only-binary=netCDF4 -r visualization/requirements.txt
```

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

One frame per output time; `.mp4` needs ffmpeg (not required for `.gif`).

## Tests

```sh
cd visualization && python -m unittest discover -s tests
```

Colours follow the reference palette of the data-viz guidelines
(`enoch_viz/style.py`): light mode only; the palette validator was not run in
this environment (Node.js not installed), the values are the documented,
validated reference ones.

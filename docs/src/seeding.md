# Seeding

`enoch seed <config.toml>` creates the particle file of one label
(template: `julia bin/enoch.jl params seed`). Positions and distances are in
degrees on the sphere. Release times are in seconds since `time_origin`,
which must be the time origin of the velocity files.

## Methods (`[seeding] method`)

| Method | Section | Description |
|---|---|---|
| `gaussian` | `[gaussian]` | isotropic Gaussian clouds around centres, truncated by the ocean mask |
| `uniform` | `[uniform]` | uniform per unit volume of water in circular areas between two depths |
| `points` | `[points]` | explicit lists `lon_deg`, `lat_deg`, `depth_m`, `release_time_s` |
| `csv` | `[csv]` | text file, columns lon, lat, depth, release_time (commas or blanks; `#` comments and one header line allowed) |

### Gaussian clouds

For every release time t and centre c = (λc, φc), `particles_per_center`
particles are placed at

    p = Exp_c(ξ e_east + η e_north),    ξ, η ~ N(0, σ²) independent,

with σ = `sigma_deg` in radians and Exp_c the exponential map of the sphere
at c (great-circle displacement of angle √(ξ² + η²) in the direction of the
tangent vector). σ is thus the standard deviation of each component in the
tangent plane, in degrees of arc; the angular distance to the centre follows
a Rayleigh distribution (mean σ√(π/2)). For σ ≪ 1 rad this is the usual
isotropic Gaussian of standard deviation σ R in metres along each axis.
A new independent sample is drawn for every release time. All particles are
at `depth_m`. `source` = index of the centre.

**Release times** (`release`):
- `"instant"` (default): `particles_per_center` particles per centre at
  each time of `release_times_s`.
- `"uniform"`: progressive release. `release_times_s` holds the boundaries
  t₀ < t₁ < … < t_m of consecutive windows [t_(j−1), t_j). In each window,
  each centre releases `particles_per_center` particles. Each particle gets
  an independent release time drawn from the discrete uniform distribution

      t = t_(j−1) + k·Δ,   k ∈ {0, …, (t_j − t_(j−1))/Δ − 1},

  with Δ = `release_step_s`. Its position is drawn as above.
  - **Clock:** `enoch advect` releases particles only at its time steps,
    so Δ must be a multiple of the advection time step and t₀ must lie on
    its clock (it stops otherwise). Use Δ = the time step for the finest
    resolution.
  - **Window lengths:** each window must be a multiple of Δ.
  - **Order:** the particles are sorted by release time in the file (stable
    sort). This lets `enoch advect` visit only the particles in flight
    ([running.md](running.md)).
  - **Examples:** one long period is two boundaries. For 10⁶ particles per
    month, give the month boundaries in seconds and set
    `particles_per_center` = 10⁶ / (number of centres).

  ```toml
  [gaussian]
  release = "uniform"
  release_step_s = 1800.0
  release_times_s = [31536150.0, 32054550.0]   # one 6-day window
  particles_per_center = 20000
  ```

**Truncation by the mask.** Gaussian seeding requires the model grid
(`[seeding] grid_file`). A draw is rejected and redrawn when the particle
would not be active at its release: land cell, depth below the bottom,
outermost row of the grid or outside it (same test as the advection, see
[numerics.md](numerics.md)). The distribution is therefore the Gaussian
restricted to the ocean domain and renormalised. More than 1000 draws per
particle on average for a centre (centre essentially on land) is an error.

Explicit positions (`points`, `csv`) are not resampled: a particle on land
is lost at its release (status and position recorded).

### Uniform over a volume (`uniform`)

- **Region:** for each centre c, a circular area of radius r (`radius_km`;
  one value or one per centre) between `depth_min_m` and `depth_max_m`.
  Use a large `depth_max_m` (default 10 000 m) for the whole water column.
- **Horizontal draw:** uniform in area on the sphere. The angular distance
  θ to the centre has cos θ uniform in [cos(r/R), 1], with R the radius of
  the grid's sphere. The direction is uniform.
- **Vertical draw:** the depth is uniform in the depth range.
- **Water only:** draws outside the water are rejected, as for the Gaussian
  clouds (land cell, below the bottom, outermost row). The particles are
  therefore uniform per unit volume of water in the region: the number in
  each model cell is proportional to its water volume there (density
  weighted by cell volumes).
- **`depth_reference`:**
  - `"mean_sea_level"` (default): depths are counted below z = 0, as for
    all seedings.
  - `"free_surface"` (CROCO only): depths are counted below the free
    surface ζ at the release time. ζ is read from `[seeding] vertical_file`
    (variables `zeta_var`, `time_var`), bilinear on ocean ρ points and
    linear in time, as in the advection. The seeding is then uniform over
    the actual water column [ζ, −h].
    - **Stored depth:** d − ζ, from z = 0. It is negative where the
      particle is above z = 0; CROCO grids accept such depths, and the
      advection measures depth from z = 0 on them.
    - **Why it matters:** with `"mean_sea_level"`, the water between z = 0
      and ζ > 0 receives no particle. On SWIO, ζ ≈ 0.4 m while the top
      s-layer is 1–2 m thick, so the top cells would start 20–40 % short.
- **Release times:** as for the Gaussian clouds. `release = "uniform"`
  draws the times uniformly in windows. With `"free_surface"`, ζ is taken
  at each particle's own release time.
- **Source:** `source` is the index of the centre.

### Reproducibility

`instant` draws exactly the same particles as before the `uniform` option
existed (no extra random draw, same order).

The random generator is `Random.Xoshiro(rng_seed)`. Julia does not guarantee
identical random streams across Julia versions; the particle file stores the
positions, so an advection is reproducible from the file whatever the version.

## Adding a method

Write `seed_particles(::Val{:name}, params, rng)` returning
`(lon, lat, depth, release_time, source)` in a new file of `src/Seeding`,
add the name to `SEEDING_METHODS` and its parameter section to `SEED_SCHEMA`
(`src/Seeding/seeding.jl`), and add a test.

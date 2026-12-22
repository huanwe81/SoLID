## Workflow

**Simulation file → `gem_geometry.C` → update `db_gemc.dat` → digitization → `gem_strip_rate.C`**

### 1. Extract the GEM geometry

Run `gem_geometry.C` on the simulation file:

```bash
root -l -b -q 'gem_geometry.C("sim.root")'
```

For each GEM, this fits the chamber plane from the hits in the `solid_gem` tree and prints its position and tilt.

### 2. Update `db_gemc.dat`

Copy the printed values into `db_gemc.dat` for each GEM:

```
gemc.gem1.r     = ...   # m
gemc.gem1.theta = ...   # deg
gemc.gem1.phi   = ...   # deg
```

### 3. Digitize

Set `data_dir` in `Digitize_HallC_BeamTest_2gem_qgsp.C` to the folder containing the simulation file. Then run it with `analyzer` (not `root`) from the directory containing `db_gemc.dat`:

```bash
analyzer -l -b -q 'Digitize_HallC_BeamTest_2gem_qgsp.C("sim", NULL, NULL, 0, 1000000000)'
```

- Give the file name without `.root`. The output is `sim_digitized.root`.
- The fourth argument is the background ratio; `0` means no background is added.
- The fifth argument is the maximum number of events. Its default is 10000, so set it high enough to cover the whole file; otherwise the strip rates will be too low.

### 4. Plot the strip rates

Run `gem_strip_rate.C` on the digitized file:

```bash
root -l -b -q 'gem_strip_rate.C("sim_digitized.root")'
```

The beam current in μA and number of thrown events are read from the file name (e.g. `..._4.4715e12_80uA_...`). If they are not in the name, pass them explicitly:

```bash
root -l -b -q 'gem_strip_rate.C("sim_digitized.root", 80, 4.4715e12)'
```

Output:

- `sim_digitized_striprate.png`: rate per strip (kHz) for the X and Y strips of each GEM
- `sim_digitized_stripcounts_YvsX.png`: Y strip vs. X strip count map for each GEM

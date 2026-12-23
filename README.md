## Software

| Package | Version | Source |
|---|---|---|
| `libsolgem` | `master`, commit `d27909e` ("VMM update") plus uncommitted changes | JLab: `/w/halla-scshelf2102/solid/xiongw/install_test/libsolgem_merged` |
| `analyzer` (Hall A) | 1.7.15 | https://github.com/JeffersonLab/analyzer |
| ROOT | 6.32.14 | https://root.cern |

The `libsolgem` folder is a clone of [xweizhi/libsolgem](https://github.com/xweizhi/libsolgem), but commit `d27909e` is not on GitHub (checked December 2026). The folder also has uncommitted changes: 23 modified files, 2 deleted files (`TSolEVIOFile`), and new source files `TSolGEMShape`, `TSolRect` and `hitdata`. The commit alone is therefore not enough to rebuild this version; use the copy at JLab.

`libsolgem` must be a version that reads the flat-chamber keys in `db_gemc.dat` (`xsize`, `ysize`, `r`, `phi`, `theta`). The public `master` branch (commit `4e1b720`) reads `r0`, `r1`, `phi0`, `dphi` and `z0` instead, so it does not work with this file.

To load this environment on `ifarm` (tcsh):

```tcsh
module use /group/halla/modulefiles/
module load analyzer/1.7.15
setenv LIBSOLGEM /w/halla-scshelf2102/solid/xiongw/install_test/libsolgem_merged
setenv LD_LIBRARY_PATH ${LIBSOLGEM}:$LD_LIBRARY_PATH
```

### Without JLab access

The version of `libsolgem` used here cannot be downloaded publicly yet. The public [xweizhi/libsolgem](https://github.com/xweizhi/libsolgem) is an older version and will not work with the `db_gemc.dat` in this repository.

To ask for this version, [open an issue](https://github.com/huanwe81/SoLID/issues) in this repository. Sharing it depends on the permission of the `libsolgem` authors.

Without it, you can still use plain ROOT to:

- extract the GEM geometry from the simulation files (step 1)
- plot the strip rates, if you already have a digitized file (step 4)

Only the digitization (step 3) needs `libsolgem` and `analyzer`.

## Simulation files

All ROOT files in this repository are in **lab coordinates**: in the `solid_gem` tree, the hit positions `x/y/z`, `lxin/lyin/lzin` and `lxout/lyout/lzout` are in mm, measured from the target. This is what `libsolgem` expects, so the files can be digitized as they are with the `db_gemc.dat` in this repository.

| File | Events | Notes |
|---|---|---|
| `HallC_beamtest_beamOntarget_60uA_..._1.147625e9_trim.root` | 12454 | Written in lab coordinates by the simulation |
| `HallC_beamtest_beamOntarget_4e9_..._beamline_vacuum_trim_lab.root` | 11575 | `lxin/lyin/lzin` and `lxout/lyout/lzout` were converted from chamber to lab coordinates |

If you use another simulation file, check `lzin` first. Values around 20000 mm mean lab coordinates; values within a few mm of zero mean chamber coordinates, and the file must be converted with `local_to_lab.C` before digitizing:

```bash
root -l -b -q 'local_to_lab.C("sim.root")'
```

This writes `sim_lab.root` and leaves the original unchanged. It stops if the file is already in lab coordinates. The macro is written for these four GEMs, on the -x side of the beam (`phi` = 180°) at `theta` = 18°. For a different `theta`, pass it as the third argument: `local_to_lab.C("sim.root", "sim_lab.root", 82)`.

## Workflow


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

Run `Digitize_HallC_BeamTest_2gem_qgsp.C` with `analyzer` (not `root`) from the directory containing the `db_*.dat` files:

```bash
analyzer -l -b -q 'Digitize_HallC_BeamTest_2gem_qgsp.C("sim", NULL, NULL, 0, 1000000000, 0, false, "/path/to/simulation")'
```

The arguments, in order:

| # | Name | Meaning | Default |
|---|---|---|---|
| 1 | `filename` | Simulation file to digitize, without `.root` | `disrate` |
| 2 | `outfile` | Start of the output name; `NULL` uses `filename` | `NULL` |
| 3 | `backgr_file` | Background file to mix in; `NULL` means none | `NULL` |
| 4 | `bgratio` | Fraction of the full background to add; must be `0` if there is no background file | `0.1` |
| 5 | `nevents` | Maximum number of events | `10000` |
| 6 | `startevent` | Where to start; `0` is the beginning of the file | `0` |
| 7 | `interactive` | `true` prints each event and steps through them | `false` |
| 8 | `data_dir` | Folder containing the simulation file | current directory |

- The output is `sim_digitized.root`, written to the directory you run from.
- Set `nevents` high enough to cover the whole file; otherwise the strip rates will be too low.
- If the simulation file is in the current directory, you can stop after `nevents`.

### 4. Plot the strip rates

Run `gem_strip_rate.C` on the digitized file:

```bash
root -l -b -q 'gem_strip_rate.C("sim_digitized.root")'
```

The beam current in μA and number of thrown events are read from the file name (e.g. `..._4.4715e12_80uA_...`). If they are not in the name, pass them explicitly:

```bash
root -l -b -q 'gem_strip_rate.C("sim_digitized.root", 80, 4.4715e12)'
```

The beam current for the `4e9` file (`HallC_beamtest_beamOntarget_4e9_..._beamline_vacuum_trim_lab.root`) is assumed to be 60 μA. It is not in the file name, so pass it as the second argument; the number of thrown events is still read from the name:

```bash
root -l -b -q 'gem_strip_rate.C("HallC_beamtest_beamOntarget_4e9_sangle_4SC_18deg_LD2_r20m_shielding_30x30x2.54cm3_EMonly_beamline_vacuum_trim_lab_digitized.root", 60)'
```

Output:

- `sim_digitized_striprate.png`: rate per strip (kHz) for the X and Y strips of each GEM
- `sim_digitized_stripcounts_YvsX.png`: Y strip vs. X strip count map for each GEM

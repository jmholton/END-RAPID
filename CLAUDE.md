# CLAUDE.md - END/RAPID

Guidance for Claude Code (or any assistant) working in a clone of this repository.

## What this is

Scripts that turn a finished `phenix.refine` job into:
- **END maps** - Electron Number Density on an absolute scale (vacuum = 0 e-/A^3).
- **RAPID maps** - per-voxel noise, estimated by re-refining against perturbed copies of
  the data (Refinement Against Perturbed Input Data) and taking the voxel-wise RMS spread.

Method paper: Lang PT, Holton JM, Fraser JS, Alber T. *PNAS* 111, 237-247 (2014).

There are two implementations of the same pipeline:
- `end.rapid/END_RAPID.com` - the original tcsh script; needs CCP4 and Phenix.
- `end.rapid/END_RAPID.py` - a Python port run with `phenix.python`; needs Phenix only
  (map/MTZ work done with cctbx/iotbx/numpy). It is validated against the shell
  version but is not bit-identical (see "Known differences").

## Layout

```
end.rapid/
  END_RAPID.com / .py          master pipeline
  kick_data.com / .py          perturb Fobs by Gaussian noise of rms sigma(F)
  kick_data_bydiff.com / .py   perturb Fobs by Gaussian noise of rms |Fo-Fc|
  map_rmsd.com / .py           voxel-wise RMS across a set of maps
  map_vacuum_level.com / .py   robust estimate of a map's vacuum (solvent-free) level
  coot_map_boiling.scm         Coot script for viewing END/RAPID maps
Documentation/                 HTML manual (end.rapid.Manual.htm) and overview page
TestSets/                      PDB ID lists and figures from the 2014 paper (not automated tests)
index.html                     project web page
```

The `.com` helpers and their `.py` twins are drop-in equivalents; the master script of each
flavour calls helpers of the same flavour. The `.py` master finds its helpers by importing
them from its own directory, so keep the files together.

## Dependencies

- **Phenix** (both versions): `phenix.refine`, `phenix.fmodel`, `phenix.ready_set`, and for the
  Python port `phenix.python` (which supplies cctbx, iotbx, numpy; `scipy` is imported for
  the scale fit). Found on `PATH` - source Phenix's own `phenix_env` setup script first.
  The README states Phenix 1.6-2.1 for the shell version and 2.x for the Python version.
- **CCP4** (shell version only): `fft`, `mapmask`, `sfall`, `scaleit`, `sftools`, `cad`,
  `mapdump`, `mapsig`, found on `PATH`. The script also reads `$CLIBD/symop.lib` and
  `$CLIBD/atomsf.lib` and writes temporary files under `$CCP4_SCR`, so CCP4's standard setup
  script (`ccp4.setup-csh` / `ccp4.setup-sh`) must have been sourced.
- **tcsh** for the `.com` scripts.
- On SBGrid-managed systems these packages live under `/programs`; nothing in the repo
  hard-codes that location.

Nothing compiles. There is no install step beyond putting `end.rapid/` on `PATH` (shell) or
calling the `.py` by path (Python). There are no per-machine settings files.

## Running

Run in a fresh working directory: the scripts write many intermediate files
(`find_F000*`, `seed_*`, `sigF_seed_*`, `*.map`, `*.mtz`, logs) into the current directory.
The input is the `.eff` parameter file written by `phenix.refine` at the end of your last
refinement; the data and model files it names must be reachable from where you run.

```
END_RAPID.com              phenixrefine.eff [seeds=5] [cycles=5] [cpus=N] [-nofofc] [-nosigf] [-norapid]
phenix.python END_RAPID.py phenixrefine.eff [seeds=5] [cycles=5] [cpus=N] [-nofofc] [-nosigf] [-norapid]
```

Other options parsed by both: `-nohydro` (skip adding hydrogens), `-noscale`, `ksol=`, `Bsol=`.
The shell version also accepts a resolution like `2.0A` and `Rsolv=` / `Rshrink=`.
`cpus=auto` (default) uses the local core count; seeds run as parallel local
`phenix.refine` processes. There is no cluster or queue support - everything runs on one host.

Main outputs: `2FoFc_END.map`, `2FoFc_error.map` (Fo-Fc RAPID), `2FoFc_sigF_error.map`
(sigma-F RAPID), `2FoFc_snr.map`, `FoFc_scaled.map`, `FoFc_error.map`.

## Testing

There is no automated test suite. A practical check is to run both versions on the same
refined structure (any well-behaved high-resolution PDB entry with deposited data, after a
`phenix.refine` run) and compare the map statistics, e.g. with CCP4 `mapdump`. Expect END
map means to agree to about 1%, and see the differences below.

## Known differences between the two versions

- **sigma-F RAPID maps from Python are ~30% smaller.** The shell scales the perturbed MTZ with
  `scaleit refine anisotropic`, which applies a resolution-dependent correction to SIGFOBS;
  the Python port applies a flat isotropic scale and leaves SIGFOBS untouched. Fo-Fc RAPID
  maps (the more meaningful ones) agree more closely. Fixing this means implementing
  anisotropic scaling of SIGFOBS in the Python port.
- **Python maps cover the whole unit cell**; the shell trims to the ASU with
  `mapmask xyzlim asu`. Statistics are the same, files are larger.

## Gotchas for anyone editing the code

- **Eff-file preprocessing.** Both versions rewrite the input `.eff` into
  `find_F000_input.eff`: force volume (not sigma) map scaling, and strip parameter blocks the
  running `phenix.refine` rejects (currently the `ddr { }` block that Phenix 2.x writes but
  will not read back). If a future Phenix adds another such block, add its keyword to
  `skip_keywords` in `preprocess_eff()` (Python) and to the awk filter in `END_RAPID.com`.
- **Seed eff files must have the `data_manager { }` block stripped**, or the seed refinements
  see two sets of input files and fail with "Wrong number of models of each type supplied".
- **Do not inject `serial_format` inside PHIL scopes where Phenix 2.x does not accept it**
  (e.g. helix blocks); it causes "unrecognized PHIL parameter" failures.
- **Column labels differ between Phenix programs**: Phenix 2.x `phenix.refine` writes
  hyphenated labels (`F-obs`, `F-model`, `R-free-flags`) while `phenix.fmodel` writes
  `FMODEL`, `PHIFMODEL`, `FOBS`. Label matching must tolerate both.
- **F000 is not in the diffraction data.** The absolute scale comes from the model: the
  vacuum level is `-(sum_j Z_j * occ_j * N_symop) / V_cell`. Do not take it from an FFT mean.
- **Scaling must match `scaleit`.** The Python `scale_mtz` uses scaleit's initial
  `k = sqrt(sum(ref^2)/sum(tgt^2))`, unweighted intensity residuals (scaleit NOWT=1), and
  `common_sets()` (not two separate `common_set()` calls, which can return different index
  orders). A dot-product or amplitude least-squares scale gives badly wrong k for
  Wilson-distributed data. Call `.amplitudes()` on complex Miller arrays before comparing.
- **Pick the right column to perturb.** `kick_data` must choose the observed amplitudes
  (FOBS, FP, ...), not derived F-type columns such as `K_MASK` or `K_ISOTROPIC`;
  `kick_data_bydiff` needs the model column passed explicitly (`FC_label='FMODEL'`) or the
  difference, and hence the noise, is zero.
- **cctbx/flex details**: map data must be reshaped to `flex.grid(shape)` before
  `customized_copy`; MTZ `set_values` needs `flex.float` plus a `flex.bool` mask; read cell
  and symmetry with `iotbx.pdb.input().crystal_symmetry()`, not by slicing CRYST1.
- The `.gitignore` excludes all `.mtz`, `.map`, `.pdb`, `.cif`, `.eff` and `.log` files, so test
  data cannot be committed without changing it.

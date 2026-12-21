# Filing generated files

We keep what our codes compute (densities, Φ files, results of the reaction codes) apart from the downloaded
densities and the stored results, but in the same directory trees, so that the existing tools find it.
`file_generated.py` copies a file to its place (`--help` gives the syntax and the target paths). It does not
overwrite, and it records every file in `GENERATED.md` at the top of the nucleus directory. The directory
`densities-<nuc>` or `results-<nuc>` must exist, so that a misspelt nucleus is refused; for a new nucleus add
`--new-nucleus`.

- A density goes to `densities-<nuc>/{1N,2N,3N}densities/<E>MeV/[<θ>deg/]generated-<variant>/`. Its name is that
  of a downloaded file with `generated-<variant>-` inserted after `dens-`, and `denshash` is the sha256 of the
  file. `<variant>` says how it was made (`classic`, `evolved`, `back3N`, `nat`, …). `lambdaSRG`, `Ntotmax` and
  `omegaH` are those of our calculation (`0.000`, `00`, `00` without SRG and oscillator basis).
- A Φ file goes to `densities-<nuc>/Phi/[<E>MeV/[<θ>deg/]]` and a file in one of our own formats to
  `<n>Ndensities/generated-store/`. Both keep their names.
- A result goes to `results-<nuc>/<n>bod/<E>MeV/generated-<variant>/`, in the layout of the stored results. The
  reaction code is run on the filed density, so `generated-<variant>` is part of every result name. Results of a
  kernel revision other than the original one end in `.kernel=<revision>.dat`; the revision is that of `--kernel`, or of
  the line `Kernel revision: <revision>` in the log or in the result.

## From a density file to a filed result

Our files have the datasets, attributes and storage of the downloaded ones, so `Compton.1n`, `Compton.2n`,
`Pion.1n`, `varsub-Pion.2n` and the other one- and two-nucleon kernels read them unchanged.

1. Write the file for one energy and angle. For ⁶Li this is `generateDens.py density 6Li --energy 60 --angles 125`,
   for ⁴He `generateDens.py density 4He --energy 133 --angles 60` (by hand:
   `directphi/run_rho2.sh PREFIX NTOT ANGLE OUTDIR`). For ³He and ³H it is
   `construct/construct … --n 1 --n 2 --out OURS.bin` followed by
   `construct/write_densfiles.py OURS.bin TEMPLATE1N TEMPLATE2N OUTDIR`, where the templates are downloaded files
   of the same nucleus and kinematics (checked). The new files have the names of the templates with their own sha256 as
   `denshash`.
2. Put the path of the file into `input.dat` of the kernel and run it, as in the example of the top README.
3. To keep the file and the result with the downloaded ones, file the density first, for example
   `file_generated.py density OUTDIR/twobody-….h5 6Li twobody 60 125 450 1.880 14 16 back3N`. The file then has
   the name of a downloaded file, with `generated-back3N-` after `dens-` and the sha256 as `denshash`, and the
   files of all angles are in one folder. `tools/package/runfolderTwobody.py` of DensityScattering runs all files
   of a folder and builds the output names from the density names.
4. File the result with `file_generated.py result OUT NUC 2 60 generated-back3N --log LOG --input input.dat`. The run
   time is taken from the last line `<label> <seconds> s` of the log (`/usr/bin/time -f 'LABEL %e s'`); without it the
   filed result has no run time, and its production date is the modification time of `OUT`.

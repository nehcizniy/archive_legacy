# Working legacy Glauber environment

This directory restores the runnable DP3Quark generator from
`E:\glauber\Archive.zip` (`/mnt/e/glauber/Archive.zip`). It is independent of
the later `Archive/` studies: all generator sources and supported run macros
are local files, and no current-study tables or event samples are included.

The eight `macros/run_*.C` files and `source/glauber_mc.h` match the ZIP
byte for byte. `source/glauber_mc.C` uses the already preserved legacy
ROOT 6 compatibility fixes. Its complete difference from the ZIP is in
`ZIP_COMPATIBILITY.patch`, and file hashes are in `PROVENANCE.json`.

## Run

From this directory:

```bash
./build.sh
./run.sh AuAu_15GeV 1000 193001
./run.sh CuCu_200GeV 1000 200001 /tmp/legacy_CuCu200.root
```

Arguments are scenario, number of **accepted QQ events**, nonzero ROOT seed,
and optional output filename. Defaults are 1,000 accepted events and seed
193001. Outputs go in `output/` by default. Existing output files are refused.
`root-run.log` captures each run; set `LEGACY_LOG` to choose another log path.
`LEGACY_BUILD_LOG` similarly controls the build log. Run long jobs in a PTY
and monitor their progress.

Supported scenarios:

- `AuAu_7GeV`, `AuAu_15GeV`, `AuAu_19GeV`, `AuAu_27GeV`
- `AuAu_39GeV`, `AuAu_62GeV`, `CuCu_062GeV`, `CuCu_200GeV`

Scenario names, cross sections, nuclear inputs, and response parameters are
the original ZIP settings. For example, `AuAu_15GeV` specifies 14.5 GeV in
the macro. The original macros request one million events; `run.sh` overrides
only event count, progress interval, output filename, and the global seed.
It initializes the otherwise uninitialized attempted-event bookkeeping counter
to zero. It preloads the library before interpreting the original macro.

The library is built under `install/lib/`. Rebuild it after moving this
directory or changing ROOT versions. The source tree itself is relocatable.

## Runtime

`root-env.sh` uses the existing Singularity installation and ROOT container:

```text
/usr/bin/singularity
/home/nehcizniy/eic/local/lib/eic_xl-nightly.sif
```

The 5.3 GB container is shared, not copied into this folder. Set `SIF` and
`SINGULARITY` to use another installation, or set `LEGACY_ROOT_BIN` to a
native ROOT executable. `ENVIRONMENT.json` records the tested runtime.
The historical PHENIX autotools build is unnecessary; ROOT ACLiC builds the
standalone generator without the missing PHENIX framework libraries.

## Legacy behavior retained

Nuclei use the archived spherical Woods–Saxon sampler. The empirical
three-quark radial profile, triplet recentering, fixed collision-pair cutoff,
finite NBD histogram, internal NBD rounding RNG, and QQ event selection are
retained. ROOT can warn that the quark radial function has negative bins and
uses absolute values; this is the archived sampling behavior. The seed
controls ROOT's global stream; the internal rounding RNG remains as archived.

This is a runnable legacy implementation, not a validation of every legacy
physics prescription or a claim of bitwise equivalence with historical ROOT.
No later clipping, deformation, or NN event-selection changes were imported.
The output contains the original `gl` tree, parameter histogram, and geometry
histograms, with added driver/seed metadata.

## ZIP content intentionally omitted

The ZIP has no U+U driver or uranium deformation implementation.
Its `dAu`, `CuAu`, and `HeAu` drivers request `libglauberQuark.so` or
`libglauberQuarkHe.so`, which are absent from the ZIP. The dAu script also
contains the invalid literal `9.36.`. These drivers are not substituted with
the different DP3Quark model.

`GetEccenNpart.C` and `dostuff.cxx` require external efficiency/systematic
inputs not supplied in the ZIP, so they are omitted from this runnable
event-generator environment. Old CVS/autotools files, Windows metadata,
production data, plots, and unrelated study directories are also excluded.
`PROVENANCE.json` lists every omitted ZIP file and the reason.

`VALIDATION.json` records compilation and short-run checks. No validation
ROOT samples are retained in this folder.

Recheck the package with `python3 verify.py`. This generates 50 accepted
events per supported scenario under `/tmp` and checks output counts,
participant bounds, QQ selection, finite quantities, and overwrite protection.

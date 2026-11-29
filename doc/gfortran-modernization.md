# UrQMD 3.4 modernization for GNU Fortran

The starting revision, `09eeac2`, built with GNU Fortran 15.2.0 and reported warnings for deleted `DO` forms, preprocessor line splicing, and an out-of-bounds PYTHIA diagnostic. This update addresses those warnings and an invalid access found by runtime bounds checking.

## Source changes

| File | Change |
| --- | --- |
| `urqmd/src/hepnam.f` | Use `LEN_TRIM` to find the last nonblank character in a particle name. |
| `urqmd/src/iso.f` | Initialize the full Clebsch–Gordan cache with the existing `-9.d0` sentinel using array assignment. |
| `urqmd/src/make22.f`, `scatter.f`, `string.f` | Replace loops that ended on executable statements with block `DO` loops. Retain the loop bounds, update order, and arithmetic for boosts, rotations, and string fragmentation. |
| `urqmd/src/input.f`, `tabinit.f` | Replace the GNU `GETENV` extension with standard `GET_ENVIRONMENT_VARIABLE` for the logical-unit filenames, `URQMD_TAB`, and the existing executable-path fallback. |
| `urqmd/src/pythia6409.f` | Replace five loop constructs that used shared labels or executable terminal statements. Limit the `PYXXZ6` negative-weight diagnostic to the ten valid elements of `XXC`. The negative-weight handling still sets the weight to zero. |
| `urqmd/src/urqmd.f` | Evaluate the invariant mass diagnostic only for two-particle collisions. Fortran can evaluate both operands of `.AND.`, so the old expression could call `sqrts` with index zero for a decay or a negative index for a wall collision. The decay mass check retains its original tolerance. |

## Build and repository changes

- The root and component makefiles now consult the source-level builds on each invocation. They copy the executables to their existing locations when needed. UrQMD retains its build objects so subsequent changes can be rebuilt incrementally.
- The two source makefiles default to `gfortran` while accepting `FC` overrides. They accept caller-supplied `FFLAGS` and `LDFLAGS`, create the object directory before parallel compilation, and track Fortran include dependencies at the object level. `distclean` removes the selected object directory and the generated executables.
- UrQMD uses explicit rules for fixed-form `.f` and free-form `.f90` files. Its default optimization remains `-O3`. The sources use Fortran `INCLUDE` statements, so the default build no longer needs `-cpp`, which was splicing lines at trailing backslashes in comments.
- [AGENTS.md](../AGENTS.md) records the repository's physics conventions, numerical verification practices, and AI commit sign-off format.

## Verification

Tested on Linux with GNU Make 4.4.1 and GNU Fortran 15.2.0.

- The optimized root build completed with `make -j8`. UrQMD compiled without diagnostics under its default flags. The OSCAR converter still emits its pre-existing `-Wall` warnings for tabs, unused declarations and a label, and integer division in its random-number generator.
- A repeated build performed no recompilation or copying. Updating the timestamp of `outcom.f` in a scratch copy rebuilt `output.o`, relinked UrQMD, and refreshed the executable in `urqmd/`.
- Five fixed-seed proton–proton events at each of two center-of-mass energies, 5 and 200 GeV, produced byte-for-byte identical unit 13 and unit 14 output against the optimized baseline. The 5 GeV test also generated a byte-identical decay-width table in a fresh directory.
- A two-proton OSCAR event produced identical unit 14 input through `osc2u`. Feeding that input through the optimized afterburner produced identical unit 13 and unit 14 output.
- A build with `-O0 -g -fcheck=all -fbacktrace` completed the five-event 200 GeV run. Its event records matched the baseline built at `-O0` without runtime checks. The 200 GeV records differed between `-O0` and `-O3` on both revisions, so the byte comparisons used the same optimization level.

To reproduce the standalone smoke run, build from the repository root and save this input as `smoke.in` in a fresh directory. Use `ecm 200.0` for the higher-energy case.

```text
pro 1 1
tar 1 1
ecm 5.0
imp 0.0
nev 5
rsd 1944955121
tim 30 30
f15
f16
f18
f19
f20
f30
xxx
```

Run from that directory with `ftn09=smoke.in ftn14=events.f14 /path/to/repo/urqmd/urqmd.e`. UrQMD creates `fort.13` and `events.f14`. It builds `tables.dat` when the decay-width table is missing. For matched comparisons, point `URQMD_TAB` at the same valid table for both binaries.

Use a clean or separate build tree when changing compiler or flags. This verification covers the tested gfortran build and event samples. The code still uses legacy Fortran constructs such as `COMMON` and star-kind declarations, and strict `-std=f2018` remains outside the supported build configuration.

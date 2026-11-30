# UrQMD afterburner performance investigation

The baseline was commit `1f97845`. The investigation used GNU Fortran 15.2.0 at `-O3` on Linux on an Intel Core i7-9750H. The inputs were synthetic OSCAR hadron events converted with `osc2u`. All timed runs used a fixed seed, the same cached decay-width table from the [5 GeV smoke run](gfortran-modernization.md), and unit 13 output with collision logs disabled. Timings cover the full UrQMD invocation, including startup, input, and output. They exclude OSCAR conversion and table generation.

## What the profile showed

- In one dense 1,600-hadron event, `nxtcoll` accounted for 52.7% of executed instructions and `collupd` for another 14.0%, counting each routine's own instructions. The early-rejection prototype reduced the total from 12.33 billion to 8.59 billion instructions for the same event. [Pair scan and geometry](../urqmd/src/coload.f)
- In one 64-hadron event with 0.25 fm/c steps, `memset` accounted for 46.9% of executed instructions. The collision-table initializer wrote about 4.4 MB per step even when the table was nearly empty. [Collision table storage](../urqmd/src/colltab.f) · [Initialization](../urqmd/src/coload.f)
- Incoming-channel logging called `paulibl` to obtain a density even when both consumers were disabled. The benchmark that isolated this change reduced the median for one dense event from 1.795 s to 1.748 s. [Collision writers](../urqmd/src/output.f)

Instruction counts are from Callgrind 3.26.0. The prototypes were timed separately, outside Callgrind.

## Implemented changes

1. **Reject pairs before computing the boost.** For open geometry and solid walls, the computational-frame closest-approach time can be tested before computing the pair center-of-momentum boost and impact parameter. The existing strict time window, geometric cut, cross-section calculations, candidate order, and random draws for eligible pairs are preserved. Periodic boxes still examine the neighboring images because their closest-approach times can differ.
2. **Use the collision table's active length.** A full reload resets the entry count and cursor. Insertion initializes each new slot, checks for duplicates only among live entries, and checks capacity before writing or shifting entries. Compaction runs only when the cursor has passed entries that can be discarded.
3. **Compute incoming collision density when a log uses it.** Either unit 15 or OSCAR 99A unit 20 enables the calculation. The Pauli-blocking call that can reject a collision remains in the transport path.

The pair search still scales quadratically at a full reload. A future spatial index would need conservative bounds for trajectories over the timestep, periodic images, and tests that preserve collision ordering and the sequence of random draws.

## Benchmark results

### Isolated prototypes

Elapsed seconds are medians of five interleaved runs per variant. The combination in this table includes early rejection and the active table reset. The logging change was timed separately.

| Workload | Baseline | Early rejection | Active table reset | Both |
| --- | ---: | ---: | ---: | ---: |
| Dilute, 8 × 1,600 hadrons | 1.256 | 0.687 | 1.255 | 0.676 |
| Dense, 8 × 1,600 hadrons | 12.580 | 7.905 | 12.610 | 8.092 |
| Short steps, 12 × 64 hadrons | 0.387 | 0.279 | 0.252 | 0.145 |

Every prototype produced byte-identical unit 13 output for these samples.

### Repository implementation

All three changes were tested together against the baseline. Both binaries were pinned to the same logical CPU. The table gives median elapsed seconds over five interleaved runs of each binary per workload.

| Workload | Baseline | Implemented | Speedup |
| --- | ---: | ---: | ---: |
| Dilute | 1.235 | 0.613 | 2.02× |
| Dense | 12.391 | 7.168 | 1.73× |
| Short steps | 0.369 | 0.132 | 2.79× |

Unit 13 was byte-identical in every run.

## Regression checks

- Optimized and bounds-checked builds matched baseline unit 13 output for periodic boundaries, full collision-table reloads, and color fluctuations. The 5 and 200 GeV standalone proton–proton smoke runs also matched units 13 and 14.
- Collision records matched byte for byte with both logging units enabled and with each enabled independently.
- A bounds-checked scheduler probe covered a stale slot after reset, duplicate and sorted insertion, reuse of the final table slot, overflow, and compaction at high occupancy. Geometry probes covered closest approach at either endpoint of the strict time window and a periodic image with a future encounter when the primary pair was separating.

The samples exercise cascade and afterburner paths. Production heavy-ion input and mean-field performance were outside this benchmark.

## Reusing particle kinematics during collision searches

A follow-up profile used commit `68bbc9f` as the baseline. For the first dense event below, Callgrind counted 20.56 million calls to `nxtcoll`. The routine and its caller, `collupd`, accounted for 55.7% of the baseline's executed instructions. The optimized build reduced the whole event from 8.06 to 7.77 billion instructions.

The scheduler now computes each active particle's on-shell energy in GeV and its computational-frame velocity in units of `c` once per collision-table load or post-scatter update. Refreshing the cache after scattering accounts for changes in momentum, mass, or particle index. The collision search retains its candidate order, random draws, closest-approach time test, and pair-rest-frame distance calculation. The full-load pair scan still scales quadratically. [Collision geometry](../urqmd/src/coload.f) · [Post-scatter refresh](../urqmd/src/urqmd.f)

The follow-up used the same hardware, gfortran 15.2.0 with `-O3`, input decks, and seed `1944955121` as above. Both binaries used the decay-width table generated by the baseline's 5 GeV smoke run, with SHA-256 `46a31a0307d9285ccf166a297c7562e1e194df440c3ac50e5c5b7ac901ef4cb9`.

Wall times are medians of five interleaved runs per build on the same logical CPU.

| Workload | Baseline (s) | Cached kinematics (s) | Runtime reduction |
| --- | ---: | ---: | ---: |
| Dilute | 0.603 | 0.522 | 13.4% |
| Dense | 7.145 | 6.340 | 11.3% |
| Short steps | 0.146 | 0.129 | 11.8% |

Unit 13 matched byte for byte across the timed workloads. Additional fixed-seed comparisons covered delayed formation in the afterburner, full collision-table reloads, color fluctuations, periodic and solid boxes, 5 and 200 GeV proton–proton runs, and a small mean-field run. Units 13–15 matched in optimized builds. Separate builds using `-O0 -g -fcheck=all -fbacktrace` also matched, with one exception. A pre-existing uninitialized partial cross section in unit 15 wall records varied between binaries. The rest of the wall records and both event records matched byte for byte.

## Testing the time window in the pair scan

The baseline for this comparison is the cached-kinematics build immediately above. The old scan called `nxtcoll` and traversed the returned image arrays even when the routine had already rejected the pair on time. The scan now skips directly to the next pair when its closest approach falls outside the open time window. For eligible pairs it reuses the time it just computed. Periodic boxes still evaluate the time at each image, since a neighbor can approach even when the primary pair is separating.

On the first dense 30 fm/c event, Callgrind counted 20,558,006 calls to `nxtcoll` in the cached baseline and 1,264,282 with the updated scan. The whole event used 5.78 billion instructions, down from 7.77 billion.

| Workload | Cached baseline (s) | Updated scan (s) | Runtime reduction |
| --- | ---: | ---: | ---: |
| Shipped 8,000 fm/c deck, one dense event | 0.862 | 0.707 | 18.0% |
| Dense, 8 events | 6.354 | 5.137 | 19.2% |
| Dilute, 8 events | 0.527 | 0.401 | 23.9% |
| Short steps, 12 events | 0.130 | 0.102 | 21.8% |

Each row measures end-to-end wall time on one logical CPU, using gfortran 15.2.0 at `-O3` and the same decay-width table and seed as the preceding comparison. The shipped-deck run used the first dense event and enabled the sample deck's `rsd 1944955121` line. The other rows use the inputs below. Times are medians of five interleaved runs per binary, with ten further interleaved runs per binary for the dilute row because its first timings varied substantially.

Unit 13 matched byte for byte in every timed run. The optimized regression runs also matched units 13, 14, and 15 with full collision-table reloads, color fluctuations, and both wall types. In bounds-checked runs the previously observed uninitialized unit 15 wall field differed for solid walls. A two-particle probe exercised equal velocities, zero closest-approach time, and a timestep ending exactly at closest approach or one representable value to either side. Only the timestep ending after closest approach scheduled a collision.

## Reproduce the timed workloads

Use the following parameters with the OSCAR fixture generator below. Positions and their Gaussian widths are in fm. Momentum components have a thermal width of 0.25 GeV and a mean of `flow * position` in GeV. All hadrons have production and formation times of zero. Each workload runs to 30 fm/c.

| Workload | Events | Hadrons per event | Transverse width | Longitudinal width | Flow coefficient | Step (fm/c) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dilute | 8 | 1,600 | 12 | 10 | 0.07 | 30 |
| Dense | 8 | 1,600 | 5 | 4 | 0.03 | 30 |
| Short steps | 12 | 64 | 5 | 4 | 0.03 | 0.25 |

Run this Python generator in a scratch directory. Set `events, count, sx, sz, flow` from the row above.

```python
from math import sqrt
from pathlib import Path
from random import Random

events, count, sx, sz, flow = 8, 1600, 5., 4., .03
rng = Random(1944955121)
header = (f"{'UrQMD':8}  {'3.4':8}  ({1:3},{1:6}) ({1:3},{1:6})"
          f"  {'eqsp':4}  {11.45:10.4E}  {1:8}")
records = ['OSC1997A', 'final_id_p_x', header]
species = [211, -211, 111, 211, -211, 111, 321, -321, 2212, -2212, 2112]
masses = {211: .13957, 111: .13498, 321: .49368, 2212: .93827, 2112: .93957}
for event in range(1, events + 1):
    records.append(f'{event:10}  {count:10}  {0:8.3f}  {0:8.3f}')
    for index in range(1, count + 1):
        pid = rng.choice(species)
        mass = masses[abs(pid)]
        xyz = [rng.gauss(0, sigma) for sigma in (sx, sx, sz)]
        p = [rng.gauss(flow * x, .25) for x in xyz]
        energy = sqrt(mass**2 + sum(q**2 for q in p))
        fields = (*p, energy, mass, *xyz, 0., 0.)
        records.append(f'{index:10}  {pid:10}  ' +
                       '  '.join(f'{v:24.16E}' for v in fields))
Path('input.oscar').write_text('\n'.join(records) + '\n')
```

Convert with `/path/to/repo/osc2u/osc2u.e < input.oscar` to create `fort.14`. Use the deck below as `deck.in`. Insert `cdt 0.25` before `xxx` only for the short-step workload.

```text
tim 30 30
rsd 1944955121
ctp 22 1.0
f14
f15
f16
f18
f19
f20
f30
xxx
```

Set `ftn09=deck.in ftn10=fort.14 ftn13=events.f13` and use the same absolute `URQMD_TAB` path for both binaries. Run each binary in its own directory or choose distinct output filenames. Compare output with `cmp` and time several runs in interleaved order on the same CPU.

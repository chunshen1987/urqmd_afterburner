# Repository guidance

## Scope

- `urqmd/` contains the UrQMD 3.4 hadronic transport code and its afterburner input and launcher. `osc2u/` converts OSCAR events to UrQMD unit 14 format. Build both with `make -j FC=gfortran`, or build only the transport code with `make -C urqmd -j FC=gfortran`.
- Keep compiler compatibility changes and physics changes in separate diffs. Keep patches to bundled PYTHIA 6.4.09 localized so they can be audited against the upstream version.

## Physics and numerical conventions

- Document the units, reference frame, sign convention, and valid kinematic range when changing equations, input fields, or observables. Verify conventions at the relevant call sites. UrQMD uses coordinates in fm, times in fm/c, momenta and energies in GeV, and cross sections in mb in its standard event output.
- Preserve established kinematic thresholds, conservation laws, resonance and cross-section tables, and the event record layout for compatibility work. For a physics change, identify the model assumptions and reference, then quantify the effect on the affected observables.
- Preserve floating-point precision, summation order, and the sequence of random draws where practical. Avoid fast-math and global kind-promotion flags in reference builds. Use explicit tolerances with physical or numerical justification when exact agreement is inappropriate.

## Fortran and verification

- Respect fixed form in `.f` files, including labels in columns 1–5, continuations in column 6, and executable text through column 72. Use free form in `.f90` files. Verify procedure argument types, kinds, and ranks at call sites, and keep every declaration of a shared `COMMON` block consistent.
- Build in optimized mode and use a clean rebuild when changing compiler or flags. Use `FFLAGS='-O0 -g -fcheck=all -fbacktrace'` for a separate diagnostic build. Keep compiler diagnostics actionable by addressing their causes at the relevant source lines.
- Run small tests in scratch directories. Record the revision, compiler version, flags, input deck, seed, and table provenance. For compatibility changes, compare fixed-seed event records against the baseline. For changes that alter trajectories, test the applicable conservation laws and compare ensemble observables with uncertainties.
- For I/O changes, exercise the affected reader and writer with representative files. Keep executables, objects, generated tables, and event output out of commits unless a small fixture is needed for verification.

## Commits

Write a brief, imperative subject and include a short summary of the changes in the message. Add a `Signed-off-by: Agent Name <agent-address>` trailer using the AI agent's own identity, for example `Signed-off-by: Codex <codex@openai.com>`. When relevant, record the validation command and result in the commit body.

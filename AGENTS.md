# IMGT/StatAssembly agent guide

## Quick commands

Use Rust 1.93 or newer, as required by `Cargo.toml`.

```bash
cargo build --release
cargo run --release -- --help
cargo test --release -- --include-ignored
cargo fmt --check
```

## Executing the software

The CLI provides three commands:

- `find`: identify IG/TR loci and generate a gene list; requires an assembly (`-a`).
- `analyze`: analyze provided loci and genes; requires a BAM file (`-f`).
- `full`: run `find` followed by `analyze`; this is the default command.

See `README.md` for installation, input formats, examples, and output descriptions. Tests and some analyses may require Git LFS data, network access, `samtools`, and `blastn` for the LOSAT equivalence test.

## Project structure

- `src/main.rs`: CLI entry point and high-level analysis orchestration.
- `src/struct.rs`: clap arguments, commands, data types, and parsers.
- `src/identification.rs`: locus detection, LOSAT searches, and bornes/alignment handling.
- `src/submissions.rs`: LOSAT execution and report parsing, downloads, sequence/BAM helpers, and submission support.
- `src/pileup.rs`: optional pileup generation.
- `src/bed.rs` and `src/pdf.rs`: optional output helpers.
- `src/test.rs`: unit and integration tests.
- `example_files/`: test inputs and expected results; large files are managed with Git LFS.

## Editing the code

- Change CLI arguments and data types in `src/struct.rs`, then update their uses and tests.
- Change locus detection or LOSAT behavior in `src/identification.rs` and `src/submissions.rs`.
- Change sequence/BAM helpers and submission preparation in `src/submissions.rs`.
- Change optional output generation in `src/pileup.rs`, `src/bed.rs`, or `src/pdf.rs`.
- Avoid making code that would lead to clippy warnings or deny, check `main.rs` for a list of clippy lints.
- Keep changes focused and consistent with the existing Rust 2024 style. Run `cargo fmt --check` and the relevant tests before the full suite.
- LOSAT provides BLAST-compatible nucleotide searches. `Blastlevel` selects `megablast`, `blastn`, or `blastn-short` through LOSAT's `-task` option while preserving the existing search parameters.
- BAM and FASTA processing uses `extended-htslib`; long-read alignment uses `rammap`.

## Testing

Run the complete suite with the default test parallelism:

```bash
cargo test --release -- --include-ignored
```

Use `--test-threads=1` only when diagnosing tests that interfere through shared files or external tools; it is not the default workflow. Do not remove or ignore a failing test to make the suite pass.

## Code style and Git workflow

- Follow the existing Rust naming, error-handling, and module patterns; use `cargo fmt` for formatting.
- Preserve existing user changes. Do not create commits or branches unless explicitly requested.
- Keep CLI options, input formats, and output formats stable unless a change is intentional. Update related tests and documentation with behavior changes.
- Ask before changing dependencies, CI configuration, or generated data.

## Boundaries

- Do not edit large files under `example_files/results` or other Git LFS objects directly.
- Do not commit secrets, generated binaries, or vendor/dependency sources.
- Do not modify unrelated code or tests to work around a failure; investigate the root cause first.
- Keep `README.md` user-facing and this file aligned with contributor and agent workflows.

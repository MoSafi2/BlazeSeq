# Contributing to BlazeSeq

Start with a small input that demonstrates the behavior you want to change.
For a parser bug, include the last valid record and the first failing one.
For a performance change, keep a correct implementation as a reference.

## Set up a checkout

Install [Pixi](https://pixi.sh/) and run these commands from the repository root.
The default environment includes Mojo, MAX, libdeflate and Modo.

```bash
git clone https://github.com/MoSafi2/BlazeSeq.git
cd BlazeSeq
pixi install --locked
pixi run build
pixi run mojo run --Werror -I . examples/checked_readers.mojo
```

`build` precompiles the package. `-I .` makes the checkout available to
standalone programs. See [examples](../examples/README.md) for individual
workflows and [Python](../python/README.md) for the bindings.

## Find the code to change

| Concern | Start here |
| --- | --- |
| Public names | [Package exports](../blazeseq/__init__.mojo) |
| Files, buffers, compression and checked output | [I/O](../blazeseq/io/) |
| Borrowed fields and owned records | The format's `reader.mojo` and `record.mojo`, for example [FASTQ](../blazeseq/fastq/) |
| Intervals and annotation attributes | [Features](../blazeseq/features/) |
| Shared alignment behavior, indexes, pileup and output | [Alignment](../blazeseq/alignment/) |
| Text fields and binary layouts | [SAM](../blazeseq/sam/) and [BAM](../blazeseq/bam/) |

Keep the contract visible at the boundary where a caller observes it.
A borrowed field must not survive reuse of its buffer. Retaining an encoded
alignment must preserve deferred checks. A batch of native BAM records
can span BGZF members but must never deliver a partial record. The
application chooses order and filtering. An indexed writer must reject
out-of-order input.

## Write and document Mojo

Follow the surrounding module. Group imports by standard library, third
party, absolute BlazeSeq and relative imports. Keep imports explicit.
Place constants and aliases before traits, then enums, structs, public
functions and private helpers. In a trait, put requirements before defaults.
In a struct, keep fields and construction together, then operators, public
methods and private helpers. Preserve field, case and overload order when
reorganizing declarations. These orders can change layout or behavior.

Use `PascalCase` for types, `snake_case` for functions, arguments and
enum cases, and `UPPER_SNAKE_CASE` for named constants. Prefix private
declarations with `_`. Format edited files with `pixi run mojo format PATH`.

Start each docstring with the caller's decision. For example, a summary of
`next_view()` should say when the borrow ends and how to keep a record.
State units, coordinate conventions and missing values where relevant.
For cursors, distinguish EOF, partial results and failure. For transfers,
identify the buffers that must remain live and the point at which reuse is safe.

Document each overload at its definition. Put shared rules on the type.
Use a small example when similar operations differ in a way that can
silently change results. Include imports and show the result. The checker
supplies the enclosing function for fenced Mojo docstring snippets.

## Test a change

Run the nearest test first. For example, after changing BED validation, run
`pixi run mojo run --Werror -I . -D ASSERT=all tests/bed/test_bed_parser_correctness.mojo`.
Add a regression test that fails for the original reason.

| Command | What it checks |
| --- | --- |
| `pixi run test` | CPU Mojo tests with assertions |
| `pixi run check-borrows` | Examples the compiler must reject |
| `pixi run check-readers` and `pixi run check-writer` | Reader and writer checks |
| `python3 scripts/check_fastq_streams.py` | Paired pipes and diagnostic streams |
| `pixi run check-gpu` | GPU cross-compilation without device execution |
| `pixi run test-gpu` | GPU tests on a supported device |
| `pixi run check-api-docs` | Public declaration summaries and compilation of docstring snippets |

### Compare alignment results

For SAM/BAM changes, follow the [alignment suite](../tests/alignments/README.md)
to build the independent readers and run the differential checks. Compare
logical values separately from their storage. Normalize one-based starts to
zero-based offsets, compare placement separately from span, and distinguish
a missing end from the minimum one-base interval used for overlap queries.
Compare a long CIGAR by its resolved operations. Check physical `CG` tags,
integer widths and auxiliary bytes separately when testing preservation.

Use checked reads through EOF. An unknown index count differs from zero.
Count placed unmapped rows against their reference and keep the unplaced
tail separate. For writer changes, check decoded records, output order and
index queries before timing. The [writer harness](../benchmark/alignments/README.md)
documents the interoperability test and data generation steps.

## Generate the API reference locally

Run `pixi run docs` and open `docs/api/blazeseq/_index.md` in a Markdown
viewer. [Modo](../modo.yaml) reads the JSON produced by `mojo doc`. Both
the JSON and the Markdown output are local build products. Edit the
declarations and regenerate. No web server is required.

Modo reports coverage for individual parameters, return values and errors.
Its percentage can be lower than the declaration count from
[check_api_docs.py](../scripts/check_api_docs.py). That script compiles
docstring snippets but does not execute them. Run guide examples separately
and compare output against a fixture.

## Benchmark a CPU change

Suppose a change affects FASTQ quality checks. Hold the input and access
mode constant and vary only the validation setting. This small run uses a
temporary directory without mounting a RAM filesystem. It requires Python 3
and the Pixi benchmark environment for Hyperfine.

```bash
set -eu
work=$(mktemp -d)
python3 benchmark/minimizers/generate.py "$work" --dataset short
pixi run mojo build -I . benchmark/throughput/run_throughput_validation_blazeseq.mojo -o "$work/validate"
for check in none ascii ascii_quality; do
    "$work/validate" "$work/short.fastq" views "$check"
done
pixi run -e benchmark hyperfine --warmup 1 --runs 5 \
    -L check none,ascii,ascii_quality "$work/validate $work/short.fastq views {check}"
```

Each line before timing should read `20000 3000000` (reads and bases).
Stop if counts differ or the reader reports a diagnostic. This short run
includes process startup. If the spread between trials is as large as the
difference between settings, repeat on a larger input before drawing a
conclusion. Use the [throughput tasks](../benchmark/README.md) for file,
memory and compressed comparisons.

## Benchmark a GPU workload

The [minimizer harness](../benchmark/minimizers/README.md) compares CPU
and GPU implementations on short and long reads. Run on a machine with a
supported GPU. The default inputs are synthetic and small enough for a
functional check.

```bash
set -eu
work=$(mktemp -d)
python3 benchmark/minimizers/generate.py "$work"
pixi run mojo build --Werror -O3 -I . benchmark/minimizers/main.mojo -o "$work/bench"
for name in short long; do
    "$work/bench" "$work/$name.fastq" > "$work/$name.txt"
done
python3 benchmark/minimizers/report.py "$work/short.txt" "$work/long.txt"
```

The harness checks hashes and positions in input order. Use the overall
column to assess the file-to-result workload. Use the minimizer-only column
to investigate computation. Faster kernels can leave parsing and transfer
as the largest costs. For BAM, use the [GPU field and transfer benchmarks](../benchmark/alignments/gpu/README.md).

## Submit a change

Describe the observable behavior, tests run and any untested platforms.
For performance claims, include the baseline and candidate commits, commands,
compiler and driver versions, hardware, input size and read distribution,
compression, validation, worker counts, peak memory and trial variation.
Keep generated files and machine-specific reports out of the commit.

## Publish the Mojo package

Keep `pixi.toml`, `recipe.yaml` and `python/pyproject.toml` at the same
version. Run `pixi run --locked -e dev rtest` to build the source
package and test it in an isolated environment. Check the artifact in
`.pixi/build/noarch/`. The Mojo sources are portable. Pixi selects the
native compression libraries for each platform.

Tag the release commit on `main` with `git tag v0.5.1` and push it with
`git push origin v0.5.1`. Substitute the release version.
[Publish to Mojo Forge](../.github/workflows/publish.yml) checks the tag,
builds and tests the package, then uploads it to prefix.dev.
Python wheels are built and tested on the same tag. PyPI publishing is disabled.

Verify the [installation instructions](../README.md#install-from-mojo-forge)
in a fresh directory outside the checkout. Run the CPU example without
`-I .` to check that the installed package supplies the import.

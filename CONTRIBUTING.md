# Contributing to BlazeSeq

Use Pixi from the repository root. Add a minimal regression fixture and an error case for reader changes. Run `pixi run test` and `pixi run check-borrows`. Use `pixi run check-gpu` for cross-compilation and `pixi run test-gpu` on supported hardware.

## Documentation

- `pixi run -e docs docs-serve` previews the handbook. Restart after changing examples or APIs.
- `pixi run -e docs docs-check` rebuilds the reference and site, checks links, then runs CPU examples.
- `pixi run -e dev test-python-wheel-build` followed by `pixi run -e dev test-python-wheel-install` checks Python examples and bindings in isolation.
- Edit guides in `docs/site/src/content/docs/`. The `api/` subtree is regenerated. Keep public behavior in source docstrings. Update the Python stubs alongside the package. Refer to the [build notes](docs/README.md) for publishing and coverage.

Put runnable programs in `examples/`. Use an `example` code fence containing just the filename on the site. Add an output check to `docs/check_examples.py`. In a README, put `<!-- example: filename -->` above the matching code block. Run `pixi run -e docs docs-sync` to refresh these blocks. Explain missing context for short fragments.

Benchmark changes with the [existing harnesses](benchmark/README.md). Include the revision, input, work performed, toolchain, hardware and raw measurements. Avoid comparing a partial scan to a complete validation pass.

# Inline documentation for BlazeSeq

Start each docstring with the decision a caller needs to make. For example,
`next_view()` borrows the next read. Tell readers when that borrow ends and
point to `next_record()` if they need to keep the data.

- Document each overload at its definition, including constructors and
  meaningful operators. Explain what an alias selects. Re-exports share their
  definition’s documentation.
- Name units, coordinate conventions and missing values where they matter.
  For a cursor, describe EOF, partial results and how to propagate errors.
  For device operations, explain which buffers stay live and when to wait.
- Keep simple accessors short. Use Mojo’s Parameters, Args, Returns and Raises
  sections when they clarify a choice. Put guidance shared by several methods
  on the type as well.
- Use a fenced `mojo` block for a short example. Include imports, setup and
  a use of the result. The checker supplies the enclosing function. Keep
  complete programs in [examples](../examples/README.md).

## Checking a change

Run `pixi run check-api-docs` from the repository root. CI checks the summaries
in `mojo doc` for each public declaration and overload. Some returned cursors
and inherited methods have underscored owners that Mojo omits. When adding
one, check the owner patterns in
[check_api_docs.py](../scripts/check_api_docs.py). Review the wording and
behavior separately. The check can detect missing text but cannot judge it.

Modo also scores individual parameter, return and error sections. Its
percentage can be lower than declaration coverage when a short docstring
explains the entire operation in prose.

The same task compiles each snippet in its own function with warnings as
errors and a cross-compilation target for device code. It never runs the
examples or opens their data files. Run `pixi run -e docs docs` to preview
the generated reference in `docs/site/dist`.

## Reading docs in the editor

With the project toolchain, the Mojo language server showed documentation
on declarations and on calls constructing `FastqReader` and `BamReader`.
Calls to `next_view()` and `device_batches()` sometimes showed only the
signature. Use Go to Definition to read the full contract, especially for
methods inherited from a reader trait.

The language server’s `--check-docstrings` mode also reported missing names
and indentation errors for fragments without an enclosing function. The
project check supplies that context without changing editor settings.

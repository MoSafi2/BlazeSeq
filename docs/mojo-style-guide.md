# BlazeSeq Mojo style guide

Follow [Modular’s standard library coding guide](https://github.com/modular/modular/blob/main/Mojo/docs/contributing/stdlib/code-style.md)
for Mojo conventions and use `pixi run --locked mojo format` on edited files.
BlazeSeq adds a traits-first module order and uses short section comments.

## Modules

Use this order throughout each file. Omit empty groups.

1. Module docstring
2. Imports
3. Module-level compile-time constants and type aliases
4. Traits
5. Enums and unions
6. Structs
7. Public functions
8. Private functions

Within each group, put public declarations before private ones. Define base
traits before derived traits. Keep related declarations and overloads together.
For example, `alignment/record.mojo` starts with the `Alignment` contract and
its derived traits, then defines flags, borrowed views, owned records and
private storage types.

Group imports by standard library, third-party packages, absolute BlazeSeq
imports and relative imports, in that order. Separate groups with a blank
line. Sort modules and imported names lexicographically within each group.
Use explicit imports, including for package exports in `__init__.mojo`.

## Types

Start with the type docstring. Keep documentation, decorators and comments
with the declaration they describe. Use short comments like `# Required methods`
and `# Default implementations` to separate substantial sections in long types.
Use whitespace alone for small types.

In a **trait**, group associated types and compile-time constants first.
Then list required methods, default implementations and private helpers.
A required private hook belongs with the requirements.

In a **struct**, use the following order.

1. Compile-time members, including associated types
2. Fields
3. Lifecycle methods, including all constructors and the destructor
4. Factory methods
5. Operator methods, including indexing and iteration
6. Other trait implementations
7. Other public methods
8. Private helpers

Group methods by purpose within each section. Keep corresponding operations
in the same order across related implementations where practical. In an
**enum** or **union**, keep cases together before methods.

Preserve field order, enum case order, overload order and parameter order
during organizational edits. They may affect layout, values or callers.
Keep existing API names and trait requirements stable during such edits.

## Names

| Declaration | Convention | Example |
| --- | --- | --- |
| Struct, trait, enum, union or type alias | `PascalCase` | `AlignmentView` |
| Associated type | `PascalCase` | `ReferenceName` |
| Function, method, field or local variable | `snake_case` | `reference_span` |
| Named constant | `UPPER_SNAKE_CASE` | `PROPER_PAIR` |
| Enum or union case | `snake_case` | `unmapped` |
| Private declaration | Prefix with `_` | `_Layout` |

Retain standard protocol names and exact domain symbols such as the base
letters `A`, `C`, `G` and `T`. Use descriptive lowercase names for compile-time
value parameters and associated configuration values such as `encoding`.

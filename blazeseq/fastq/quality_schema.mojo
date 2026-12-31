from std.math import log10, pow
from blazeseq.errors import _report_diagnostic

# Quality schema struct and predefined schemas for FASTQ quality encoding.
#
# Values for schemas are derived from
# https://github.com/BioJulia/FASTX.jl/blob/master/src/fastq/quality.jl
# Also check: https://www.biostars.org/p/90845/


@fieldwise_init
struct QualitySchema(
    Copyable, ImplicitlyCopyable, Movable, TrivialRegisterPassable, Writable
):
    """ASCII quality range, score offset and scoring convention for FASTQ.

    Reader schemas `generic`, `sanger` and `illumina_1.8` use Phred+33.
    `illumina_1.3` and `illumina_1.5` use Phred+64. The `solexa` schema
    uses offset 64 with a different scoring scale. Unknown names warn and
    fall back to generic. Selecting a schema controls decoding. Enable
    `check_quality` to enforce its byte range during parsing.
    """
    var SCHEMA: StringSpan[ImmStaticOrigin]
    """Human-readable name of the encoding."""
    var LOWER: UInt8
    """Lowest accepted quality byte, inclusive."""
    var UPPER: UInt8
    """Highest accepted quality byte, inclusive."""
    var OFFSET: UInt8
    """ASCII value corresponding to a score of zero."""
    var is_solexa: Bool
    """Whether scores use Solexa log odds and need conversion to Phred."""

    def __init__(
        out self,
        name: StringSpan[ImmStaticOrigin],
        lower: Byte,
        upper: Byte,
        offset: Byte,
    ):
        """Define a Phred encoding by its name, inclusive byte range and
        ASCII offset.
        """
        self = Self(name, lower, upper, offset, False)

    def write_to[w: Writer](self, mut writer: w) -> None:
        """Describe the schema name, byte range and offset."""
        writer.write("Quality schema: ")
        writer.write(self.SCHEMA)
        writer.write("\nLower: ")
        writer.write(self.LOWER)
        writer.write("\nUpper: ")
        writer.write(self.UPPER)
        writer.write("\nOffset: ")
        writer.write(self.OFFSET)


comptime generic_schema = QualitySchema("Generic", 33, 126, 33)
"""Default FASTQ range, ASCII 33 through 126 with offset 33."""
comptime sanger_schema = QualitySchema("Sanger", 33, 126, 33)
"""Sanger Phred+33 quality encoding."""
comptime solexa_schema = QualitySchema("Solexa", 59, 126, 64, True)
"""Solexa log odds from ASCII 59 through 126, offset 64."""
comptime illumina_1_3_schema = QualitySchema("Illumina v1.3", 64, 126, 64)
"""Illumina 1.3 Phred+64, starting at ASCII 64."""
comptime illumina_1_5_schema = QualitySchema("Illumina v1.5", 66, 126, 64)
"""Illumina 1.5 Phred+64, starting at ASCII 66."""
comptime illumina_1_8_schema = QualitySchema("Illumina v1.8", 33, 126, 33)
"""Illumina 1.8 Phred+33 quality encoding."""


@inline(.always)
def _parse_schema(quality_format: String) -> QualitySchema:
    """Parse quality schema string into QualitySchema."""
    var schema: QualitySchema

    match quality_format:
        case "sanger":
            schema = materialize[sanger_schema]()
        case "solexa":
            schema = materialize[solexa_schema]()
        case "illumina_1.3":
            schema = materialize[illumina_1_3_schema]()
        case "illumina_1.5":
            schema = materialize[illumina_1_5_schema]()
        case "illumina_1.8":
            schema = materialize[illumina_1_8_schema]()
        case "generic":
            schema = materialize[generic_schema]()
        case _:
            _report_diagnostic(
                String(
                    t"Unknown FASTQ quality schema '{quality_format}'. Using"
                    t" generic."
                )
            )
            return materialize[generic_schema]()
    return schema


def _solexa_table() -> Array[Byte, 68]:
    """Nearest integer Phred for signed Solexa scores from -5 through 62."""
    var table = Array[Byte, 68](fill=0)
    for i in range(68):
        var q = Float64(i - 5)
        table[i] = Byte(10 * log10(1 + pow(Float64(10), q / 10)) + 0.5)
    return table^


comptime _SOLEXA_PHRED = _solexa_table()

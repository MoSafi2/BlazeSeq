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
    var SCHEMA: StringSpan[ImmStaticOrigin]
    var LOWER: UInt8
    var UPPER: UInt8
    var OFFSET: UInt8
    var is_solexa: Bool

    def __init__(
        out self,
        name: StringSpan[ImmStaticOrigin],
        lower: Byte,
        upper: Byte,
        offset: Byte,
    ):
        self = Self(name, lower, upper, offset, False)

    def write_to[w: Writer](self, mut writer: w) -> None:
        writer.write("Quality schema: ")
        writer.write(self.SCHEMA)
        writer.write("\nLower: ")
        writer.write(self.LOWER)
        writer.write("\nUpper: ")
        writer.write(self.UPPER)
        writer.write("\nOffset: ")
        writer.write(self.OFFSET)


comptime generic_schema = QualitySchema("Generic", 33, 126, 33)
comptime sanger_schema = QualitySchema("Sanger", 33, 126, 33)
comptime solexa_schema = QualitySchema("Solexa", 59, 126, 64, True)
comptime illumina_1_3_schema = QualitySchema("Illumina v1.3", 64, 126, 64)
comptime illumina_1_5_schema = QualitySchema("Illumina v1.5", 66, 126, 64)
comptime illumina_1_8_schema = QualitySchema("Illumina v1.8", 33, 126, 33)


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

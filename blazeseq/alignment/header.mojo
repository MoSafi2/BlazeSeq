"""Ordered alignment header and reference dictionary."""

from .record import _Slice


struct AlignmentHeader(Movable):
    """Retain header lines as bytes without line terminators, in input order."""

    var lines: List[List[Byte]]
    """Header lines in input order without line endings."""
    var names: List[String]
    """Reference names in dictionary order."""
    var lengths: List[Int]
    """Reference lengths indexed by reference ID."""
    var read_groups: Dict[String, Int]
    """Map each @RG ID to its zero-based index in lines."""
    var programs: Dict[String, Int]
    """Map each @PG ID to its zero-based index in lines."""
    var _bytes: List[Byte]
    var _locations: List[_Slice]
    var _ids: Dict[String, Int]

    def __init__(out self):
        """Create an empty header."""
        self.lines = List[List[Byte]]()
        self.names = List[String]()
        self.lengths = List[Int]()
        self.read_groups = Dict[String, Int]()
        self.programs = Dict[String, Int]()
        self._bytes = List[Byte]()
        self._locations = List[_Slice]()
        self._ids = Dict[String, Int]()

    def reference_id(self, name: String) -> Optional[Int]:
        """Look up a reference name in the ordered dictionary."""
        return self._ids.get(name)

    def _add_reference(mut self, var name: String, length: Int) raises:
        if not name.byte_length() or length <= 0 or length > 2147483647:
            raise Error("Invalid reference name or length")
        if name in self._ids:
            raise Error("Duplicate reference name")
        self._ids[name] = len(self.names)
        var start = len(self._bytes)
        self._bytes.extend(name.as_bytes())
        self._locations.append(_Slice(start, len(self._bytes)))
        self.names.append(name^)
        self.lengths.append(length)

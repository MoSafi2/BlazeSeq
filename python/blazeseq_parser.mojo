"""Owned Python bindings for the automatic FASTQ reader."""
from std.python import PythonObject, Python
from std.python.bindings import PythonModuleBuilder
from std.os import abort
from blazeseq import FastqReader, FastqRecord, FastqBatch, FileReader
from blazeseq.io.compression import GzipReader


@fieldwise_init
struct ReaderHolder(Movable, Writable):
    var source: FastqReader[GzipReader[FileReader]]

    def write_repr_to(self, mut writer: Some[Writer]):
        self.write_to(writer)

    def write_to(self, mut writer: Some[Writer]):
        writer.write("FastqReader")

    @staticmethod
    def has_more(obj: PythonObject) raises -> PythonObject:
        return PythonObject(
            obj.downcast_value_ptr[ReaderHolder]()[].source.has_more()
        )

    @staticmethod
    def next_record(obj: PythonObject) raises -> PythonObject:
        var ptr = obj.downcast_value_ptr[ReaderHolder]()
        var item = ptr[].source.next_record()
        if item:
            return PythonObject(alloc=item.take())
        return Python.none()

    @staticmethod
    def next_batch(
        obj: PythonObject, size: PythonObject
    ) raises -> PythonObject:
        var ptr = obj.downcast_value_ptr[ReaderHolder]()
        var item = ptr[].source.next_batch(Int(py=size))
        if item:
            return PythonObject(alloc=item.take())
        return Python.none()


def reader(
    path: PythonObject, schema: PythonObject, threads: PythonObject
) raises -> PythonObject:
    var source = FastqReader(
        String(path), schema=String(schema), threads=Int(py=threads)
    )
    return PythonObject(alloc=ReaderHolder(source^))


struct FastqRecordMethods:
    @staticmethod
    def get_id(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqRecord]()
        return String(self_ptr[].id())

    @staticmethod
    def get_sequence(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqRecord]()
        return String(self_ptr[].sequence())

    @staticmethod
    def get_quality(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqRecord]()
        return String(self_ptr[].quality())

    @staticmethod
    def get_len(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqRecord]()
        return PythonObject(self_ptr[].__len__())

    @staticmethod
    def get_phred_scores(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqRecord]()
        var scores = self_ptr[].phred_scores()
        var py_list = Python.evaluate("[]")
        for i in range(len(scores)):
            var append_def = py_list.__getattr__("append")
            append_def(Int(scores[i]))
        return py_list


# ---------------------------------------------------------------------------
# FastqBatch method wrappers
# ---------------------------------------------------------------------------


struct FastqBatchMethods:
    @staticmethod
    def get_num_records(py_self: PythonObject) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqBatch]()
        return PythonObject(self_ptr[].num_records())

    @staticmethod
    def get_record_at(
        py_self: PythonObject, index: PythonObject
    ) raises -> PythonObject:
        var self_ptr = py_self.downcast_value_ptr[FastqBatch]()
        var idx = Int(py=index)
        var record = self_ptr[].get_record(idx)
        return PythonObject(alloc=record^)


@export
def PyInit_blazeseq_parser() abi("C") -> PythonObject:
    try:
        var mb = PythonModuleBuilder("blazeseq_parser")
        mb.def_function[reader]("reader", docstring="Open a FASTQ path.")
        _ = (
            mb.add_type[ReaderHolder]("FastqReader")
            .def_method[ReaderHolder.has_more]("has_more")
            .def_method[ReaderHolder.next_record]("next_record")
            .def_method[ReaderHolder.next_batch]("next_batch")
        )
        _ = (
            mb.add_type[FastqRecord]("FastqRecord")
            .def_method[FastqRecordMethods.get_id](
                "id",
                docstring=(
                    "Return the read identifier (without the leading '@')."
                ),
            )
            .def_method[FastqRecordMethods.get_sequence](
                "sequence",
                docstring="Return the sequence line (bases).",
            )
            .def_method[FastqRecordMethods.get_quality](
                "quality",
                docstring="Return the quality line (encoded quality scores).",
            )
            .def_method[FastqRecordMethods.get_len](
                "__len__",
                docstring="Return the sequence length (number of bases).",
            )
            .def_method[FastqRecordMethods.get_phred_scores](
                "phred_scores",
                docstring=(
                    "Return Phred quality scores as a Python list of integers."
                ),
            )
        )
        _ = (
            mb.add_type[FastqBatch]("FastqBatch")
            .def_method[FastqBatchMethods.get_num_records](
                "num_records",
                docstring="Return the number of records in the batch.",
            )
            .def_method[FastqBatchMethods.get_record_at](
                "get_record",
                docstring=(
                    "Return the record at the given index (0-based) as a"
                    " FastqRecord."
                ),
            )
        )
        return mb.finalize()
    except e:
        print(String(e))
        abort()

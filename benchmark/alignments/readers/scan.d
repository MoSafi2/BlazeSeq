import bio.std.hts.bam.reader : BamReader;
import bio.std.hts.bam.read : BamRead;
import std.parallelism : TaskPool;
import std.conv : to;
import std.stdio : writeln;
import std.exception : enforce;

struct Tag {
    ushort key;
    char kind;
    long value;
    size_t size;
}
struct Op {
    char code;
    uint length;
}
struct Decoded {
    long[7] core;
    char[] name, bases, strings;
    ubyte[] qualities;
    Op[] cigar;
    Tag[] tags;

    pragma(inline, false)
    void decode(ref BamRead r) {
        core = [r.ref_id, r.position, r.flag, r.mapping_quality,
                r.mate_ref_id, r.mate_position, r.template_length];
        name.length = r.name.length;
        name[] = r.name[];
        auto seq = r.sequence;
        bases.length = seq.length;
        foreach (i; 0 .. seq.length)
            bases[i] = seq[i].asCharacter;
        auto q = r.base_qualities;
        qualities.length = q.length && q[0] != 255 ? q.length : 0;
        if (qualities.length) qualities[] = q[];
        auto ops = r.cigar;
        cigar.length = ops.length;
        foreach (i, op; ops) cigar[i] = Op(op.type, op.length);
        tags.length = 0;
        strings.length = 0;
        tags.assumeSafeAppend();
        strings.assumeSafeAppend();
        foreach (key, v; r) {
            Tag t = Tag(cast(ushort)(key[0]*256+key[1]), v.bam_typeid, 0, 0);
            if (v.is_string) {
                auto s = cast(string)v;
                t.value = strings.length;
                t.size = s.length;
                strings ~= s;
            } else if (v.is_character) {
                t.value = cast(char)v;
            } else {
                enforce(v.is_integer);
                t.value = cast(long)v;
            }
            tags ~= t;
        }
    }
}

void main(string[] args) {
    auto workers = to!uint(args[2]);
    auto pool = new TaskPool(workers == 1 ? 0 : workers);
    scope(exit) pool.finish();
    auto b = new BamReader(args[1], pool);
    b.assumeSequentialProcessing();
    ulong count, total;
    if (args[3] == "raw") {
        foreach (r; b.reads()) {
            total += r.raw_data.length;
            count++;
        }
    } else {
        enforce(args[3] == "full");
        Decoded d;
        foreach (r; b.reads()) {
            d.decode(r);
            total += d.name.length+d.bases.length+d.qualities.length+
                     d.cigar.length+d.tags.length+d.core[2]+d.core[3];
            count++;
        }
    }
    writeln(count, " ", total);
}

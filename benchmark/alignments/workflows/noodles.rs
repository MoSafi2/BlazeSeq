use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::cigar::op::Kind;
use std::{
    collections::HashMap,
    env,
    fs::File,
    io::{self, BufWriter, Write},
    num::NonZeroUsize,
};

#[derive(Clone, Copy, PartialEq)]
enum Task {
    Flags,
    Mapq,
    Fragments,
    Junctions,
    Hp1,
    Yield,
}

struct Summary {
    c: [u64; 2002],
    bases: [u64; 4],
    introns: HashMap<(usize, usize, usize), u64>,
}

impl Summary {
    fn add(&mut self, r: &bam::Record, mode: Task) -> io::Result<()> {
        let f = r.flags().bits();
        let qual = || r.mapping_quality().map(u8::from).unwrap_or(255);
        match mode {
            Task::Flags => {
                let i = if f & 512 != 0 { 16 } else { 0 };
                let c = &mut self.c[i..i + 16];
                c[0] += 1;
                c[4] += u64::from(f & 1024 != 0);
                c[6] += u64::from(f & 4 == 0);
                if f & 0x900 != 0 {
                    c[if f & 256 != 0 { 2 } else { 3 }] += 1;
                    return Ok(());
                }
                c[1] += 1;
                c[5] += u64::from(f & 1024 != 0);
                c[7] += u64::from(f & 4 == 0);
                if f & 1 != 0 {
                    c[8] += 1;
                    c[9] += u64::from(f & 64 != 0);
                    c[10] += u64::from(f & 128 != 0);
                    c[11] += u64::from(f & 6 == 2);
                    c[13] += u64::from(f & 12 == 8);
                    if f & 12 == 0 {
                        c[12] += 1;
                        if r.reference_sequence_id().transpose()?
                            != r.mate_reference_sequence_id().transpose()?
                        {
                            c[14] += 1;
                            c[15] += u64::from(qual() >= 5);
                        }
                    }
                }
            }
            Task::Mapq => {
                if f & 0x900 == 0 {
                    self.c[if f & 4 != 0 { 256 } else { usize::from(qual()) }] += 1;
                }
            }
            Task::Fragments => {
                if f & 0xf4f == 0x43 && (30..255).contains(&qual()) {
                    let n = r.template_length().unsigned_abs() as usize;
                    if n > 0 {
                        self.c[n.min(2001)] += 1;
                    }
                }
            }
            Task::Junctions => {
                if f & 0x904 == 0 {
                    let tid = r
                        .reference_sequence_id()
                        .transpose()?
                        .ok_or(io::ErrorKind::InvalidData)?;
                    let mut p = usize::from(
                        r.alignment_start()
                            .transpose()?
                            .ok_or(io::ErrorKind::InvalidData)?,
                    ) - 1;
                    for op in r.cigar().iter() {
                        let op = op?;
                        if op.kind() == Kind::Skip {
                            *self.introns.entry((tid, p, p + op.len())).or_default() += 1;
                        }
                        if op.kind().consumes_reference() {
                            p += op.len();
                        }
                    }
                }
            }
            Task::Hp1 | Task::Yield => {
                if mode == Task::Yield && (f & 0xf04 != 0 || !(20..255).contains(&qual())) {
                    return Ok(());
                }
                let hp = match r.data().get(b"HP").transpose()? {
                    Some(v) => v.as_int().ok_or(io::ErrorKind::InvalidData)?,
                    None => 0,
                };
                if mode == Task::Hp1 {
                    self.c[0] += u64::from(hp == 1);
                } else {
                    let k = if (0..=2).contains(&hp) {
                        hp as usize
                    } else {
                        3
                    };
                    self.c[k] += 1;
                    self.bases[k] += r.sequence().len() as u64;
                }
            }
        }
        Ok(())
    }
    fn emit(&self, mode: Task) -> io::Result<()> {
        let mut out = BufWriter::new(io::stdout().lock());
        match mode {
            Task::Flags => {
                for i in 0..16 {
                    writeln!(out, "{i} {} {}", self.c[i], self.c[i + 16])?;
                }
            }
            Task::Mapq | Task::Fragments => {
                for (i, n) in self.c.iter().enumerate() {
                    if *n > 0 {
                        writeln!(out, "{i} {n}")?;
                    }
                }
            }
            Task::Junctions => {
                for ((r, p, q), n) in &self.introns {
                    writeln!(out, "{r} {p} {q} {n}")?;
                }
            }
            Task::Hp1 => writeln!(out, "{}", self.c[0])?,
            Task::Yield => {
                for i in 0..4 {
                    writeln!(out, "{i} {} {}", self.c[i], self.bases[i])?;
                }
            }
        }
        out.flush()
    }
}
fn main() -> io::Result<()> {
    let a: Vec<_> = env::args().collect();
    let mode = match a[2].as_str() {
        "flags" => Task::Flags,
        "mapq" => Task::Mapq,
        "fragments" => Task::Fragments,
        "junctions" => Task::Junctions,
        "hp1" => Task::Hp1,
        "yield" => Task::Yield,
        _ => return Err(io::ErrorKind::InvalidInput.into()),
    };
    let n: NonZeroUsize = a[3].parse().unwrap();
    let f = File::open(&a[1])?;
    let src: Box<dyn io::BufRead> = if n.get() == 1 {
        Box::new(bgzf::io::Reader::new(f))
    } else {
        Box::new(bgzf::io::MultithreadedReader::with_worker_count(n, f))
    };
    let mut reader = bam::io::Reader::from(src);
    let _header = reader.read_header()?;
    let mut row = bam::Record::default();
    let mut stats = Summary {
        c: [0; 2002],
        bases: [0; 4],
        introns: HashMap::new(),
    };
    while reader.read_record(&mut row)? != 0 {
        stats.add(&row, mode)?;
    }
    stats.emit(mode)
}

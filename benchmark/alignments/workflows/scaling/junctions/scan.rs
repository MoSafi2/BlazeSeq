use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::cigar::op::Kind;
use std::{
    collections::HashMap,
    env,
    fs::File,
    io::{self, BufWriter, Write},
};

unsafe extern "C" {
    fn stamp();
}

fn scan<const S: usize>(reader: &mut bam::io::Reader<Box<dyn io::BufRead>>) -> io::Result<()> {
    let mut row = bam::Record::default();
    let mut introns = HashMap::<(usize, usize, usize), u64>::new();
    let mut c = [0usize; 9];
    unsafe { stamp() };
    while reader.read_record(&mut row)? != 0 {
        if row.flags().bits() & 0x904 != 0 {
            continue;
        }
        if S < 5 {
            c[0] += 1;
        }
        if S >= 1 {
            let tid = row
                .reference_sequence_id()
                .transpose()?
                .ok_or(io::ErrorKind::InvalidData)?;
            let mut pos = usize::from(
                row.alignment_start()
                    .transpose()?
                    .ok_or(io::ErrorKind::InvalidData)?,
            ) - 1;
            if S < 5 {
                c[1] += tid;
                c[2] += pos;
            }
            if S >= 2 {
                for op in row.cigar().iter() {
                    let op = op?;
                    if S < 5 {
                        c[3] += 1;
                    }
                    if S >= 3 && op.kind() == Kind::Skip {
                        if S < 5 {
                            c[5] += 1;
                            c[6] += tid;
                            c[7] += pos;
                            c[8] += pos + op.len();
                        }
                        if S >= 4 {
                            *introns.entry((tid, pos, pos + op.len())).or_default() += 1;
                        }
                    }
                    if op.kind().consumes_reference() {
                        pos += op.len();
                    }
                }
                if S < 5 {
                    c[4] += pos;
                }
            }
        }
    }
    unsafe { stamp() };
    let mut out = BufWriter::new(io::stdout().lock());
    writeln!(
        out,
        "{} {} {} {} {} {} {} {} {}",
        c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7], c[8]
    )?;
    for ((r, p, q), n) in &introns {
        writeln!(out, "{r} {p} {q} {n}")?;
    }
    out.flush()?;
    unsafe { stamp() };
    Ok(())
}
fn main() -> io::Result<()> {
    let a: Vec<_> = env::args().collect();
    let src: Box<dyn io::BufRead> = Box::new(bgzf::io::MultithreadedReader::with_worker_count(
        a[3].parse().unwrap(),
        File::open(&a[1])?,
    ));
    let mut reader = bam::io::Reader::from(src);
    let _header = reader.read_header()?;
    [
        scan::<0>, scan::<1>, scan::<2>, scan::<3>, scan::<4>, scan::<5>,
    ][a[2].parse::<usize>().unwrap()](&mut reader)
}

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::RecordBuf;
use std::{
    env,
    fs::File,
    io::{self, Read},
    num::NonZeroUsize,
};

fn scan<R: Read>(source: R, mode: &str) -> io::Result<()> {
    let mut reader = bam::io::Reader::from(source);
    let header = reader.read_header()?;
    let (mut count, mut total) = (0usize, 0usize);
    match mode {
        "raw" => {
            let mut r = bam::Record::default();
            loop {
                let n = reader.read_record(&mut r)?;
                if n == 0 {
                    break;
                }
                total += n;
                count += 1;
            }
        }
        "full" => {
            let mut r = RecordBuf::default();
            while reader.read_record_buf(&header, &mut r)? != 0 {
                total += r.name().map_or(0, |n| n.len())
                    + r.sequence().len()
                    + r.quality_scores().len()
                    + r.cigar().as_ref().len()
                    + r.data().len()
                    + usize::from(r.flags().bits())
                    + usize::from(r.mapping_quality().map_or(255, u8::from));
                count += 1;
            }
        }
        _ => panic!("unknown mode"),
    }
    println!("{count} {total}");
    Ok(())
}

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().collect();
    let f = File::open(&args[1])?;
    let n: NonZeroUsize = args[2].parse().unwrap();
    if n.get() == 1 {
        scan(bgzf::io::Reader::new(f), &args[3])
    } else {
        scan(
            bgzf::io::MultithreadedReader::with_worker_count(n, f),
            &args[3],
        )
    }
}

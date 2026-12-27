//! Writer benchmark sharing the alignment suite's locked dependencies.
use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::{self as sam, alignment::io::Write as _};
use std::{
    env,
    fs::File,
    io::{self, BufReader, BufWriter, Write},
    time::Instant,
};

fn main() -> io::Result<()> {
    let args: Vec<_> = env::args().collect();
    let workers: usize = args[4].parse().unwrap();
    let mut start = Instant::now();
    let src = File::open(&args[1])?;

    let mut count = 0;
    macro_rules! copy {
        ($reader:expr,$row:ty) => {{
            let mut reader = $reader;
            let header = reader.read_header()?;
            let mut row = <$row>::default();
            let mut rows = Vec::new();
            if args[3] == "preload" {
                while reader.read_record(&mut row)? != 0 {
                    rows.push(std::mem::take(&mut row));
                }
                start = Instant::now();
            }
            let dst = File::create(&args[2])?;
            macro_rules! stream {
                ($writer:expr) => {{
                    let mut w = $writer;
                    w.write_header(&header)?;
                    for record in &rows {
                        w.write_alignment_record(&header, record)?;
                        count += 1;
                    }
                    while args[3] != "preload" && reader.read_record(&mut row)? != 0 {
                        w.write_alignment_record(&header, &row)?;
                        count += 1;
                    }
                    w.into_inner()
                }};
            }
            if args[2].ends_with(".bam") {
                let level = bgzf::io::writer::CompressionLevel::new(6).unwrap();
                if workers == 1 {
                    let sink = bgzf::io::writer::Builder::default()
                        .set_compression_level(level)
                        .build_from_writer(dst);
                    stream!(bam::io::Writer::from(sink)).finish()?;
                } else {
                    let sink = bgzf::io::multithreaded_writer::Builder::default()
                        .set_compression_level(level)
                        .set_worker_count(workers.try_into().unwrap())
                        .build_from_writer(dst);
                    stream!(bam::io::Writer::from(sink)).finish()?;
                }
            } else {
                stream!(sam::io::Writer::new(BufWriter::new(dst))).flush()?;
            }
        }};
    }
    if args[1].ends_with(".bam") {
        copy!(bam::io::Reader::new(src), bam::Record);
    } else {
        copy!(sam::io::Reader::new(BufReader::new(src)), sam::Record);
    }
    println!("{count} {}", start.elapsed().as_nanos());
    Ok(())
}

//! Reuse the locked reader dependencies. Only the untimed dump formats SAM.
use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::{
    self as sam,
    alignment::{RecordBuf, io::Write},
};
use std::{
    env,
    fs::File,
    io::{self, BufReader, BufWriter},
    num::NonZeroUsize,
};

macro_rules! scan {
    ($reader:expr, $record:ty, $mode:expr) => {{
        let mut reader = $reader;
        let header = reader.read_header()?;
        let mut count = 0u64;
        let mut total = 0u64;
        if matches!($mode, "dump" | "full") {
            let mut writer = sam::io::Writer::new(BufWriter::new(io::stdout().lock()));
            if $mode == "dump" {
                writer.write_alignment_header(&header)?;
            }
            let mut row = RecordBuf::default();
            while reader.read_record_buf(&header, &mut row)? != 0 {
                count += 1;
                if $mode == "dump" {
                    // BAM permits i32::MIN, which the SAM writer rejects.
                    // Carry the actual value in a separate column for the comparator.
                    let tlen = row.template_length();
                    std::io::Write::write_fmt(writer.get_mut(), format_args!("{tlen}\t"))?;
                    *row.template_length_mut() = 0;
                    writer.write_alignment_record(&header, &row)?;
                } else {
                    total += (row.sequence().len()
                        + row.quality_scores().len()
                        + row.cigar().as_ref().len()
                        + row.data().len()) as u64;
                }
            }
            std::io::Write::flush(writer.get_mut())?;
        } else {
            let mut row = <$record>::default();
            while reader.read_record(&mut row)? != 0 {
                count += 1;
                if $mode == "filter" {
                    let flag = sam::alignment::Record::flags(&row)?.bits();
                    let mq = sam::alignment::Record::mapping_quality(&row)
                        .transpose()?
                        .map_or(255, u8::from);
                    total += u64::from(flag & 2308 == 0 && mq >= 30);
                }
            }
        }
        if $mode != "dump" {
            println!("{count} {total}");
        }
    }};
}

fn main() -> io::Result<()> {
    let a: Vec<_> = env::args().collect();
    let mode = a[2].as_str();
    let n: NonZeroUsize = a[3].parse().unwrap();
    let f = File::open(&a[1])?;
    if a[1].ends_with(".sam") {
        scan!(sam::io::Reader::new(BufReader::new(f)), sam::Record, mode);
    } else {
        let src: Box<dyn io::BufRead> = if n.get() == 1 {
            Box::new(bgzf::io::Reader::new(f))
        } else {
            Box::new(bgzf::io::MultithreadedReader::with_worker_count(n, f))
        };
        if a[1].ends_with(".bam") {
            scan!(bam::io::Reader::from(src), bam::Record, mode);
        } else {
            scan!(sam::io::Reader::new(src), sam::Record, mode);
        }
    }
    Ok(())
}

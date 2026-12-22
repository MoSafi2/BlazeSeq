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

// Exercise the lazy APIs without adding our own cross-field checks.
fn access(row: &dyn sam::alignment::Record, header: &sam::Header) -> io::Result<()> {
    use sam::alignment::record_buf::data::field::Value;
    let _ = row.name();
    row.flags()?;
    row.reference_sequence(header).transpose()?;
    row.alignment_start().transpose()?;
    row.mapping_quality().transpose()?;
    row.mate_reference_sequence(header).transpose()?;
    row.mate_alignment_start().transpose()?;
    row.template_length()?;
    for op in row.cigar().iter() {
        op?;
    }
    let _ = row.sequence().iter().count();
    for score in row.quality_scores().iter() {
        score?;
    }
    for field in row.data().iter() {
        let (_, value) = field?;
        Value::try_from(value)?;
    }
    Ok(())
}

macro_rules! scan {
    ($reader:expr, $record:ty, $mode:expr) => {{
        let mut reader = $reader;
        let header = reader.read_header()?;
        if $mode == "header" {
            println!("0 {}", header.reference_sequences().len());
            return Ok(());
        }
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
                if $mode == "access" {
                    access(&row, &header)?;
                } else if $mode == "filter" {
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
    if mode == "idle" {
        println!("0 0");
        return Ok(());
    }
    let f = File::open(&a[1])?;
    if mode == "bgzf" {
        if n.get() != 1 {
            return Err(io::Error::other("delivery probes require one worker"));
        }
        let mut input = bgzf::io::Reader::new(f);
        let mut buf = [0; 65536];
        let mut total = 0u64;
        loop {
            let got = io::Read::read(&mut input, &mut buf)?;
            if got == 0 {
                break;
            }
            total += got as u64;
        }
        println!("0 {total}");
        return Ok(());
    }
    if a[1].ends_with(".raw") {
        let input = BufReader::with_capacity(256 * 1024, f);
        scan!(bam::io::Reader::from(input), bam::Record, mode);
    } else if a[1].ends_with(".sam") {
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

//! Result tables and matrices.

use crate::Result;
use crate::contacts::Contacts;
use crate::ensemble::Summary;
use std::io::Write;

/// Names and per-point values of the result maps, in output order.
pub fn maps<'a>(c: &Contacts, s: &'a Summary) -> Vec<(&'static str, &'a [f64])> {
    let mut maps = vec![("density_a", &s.density[0][..])];
    if c.counts.len() > 1 {
        maps.extend([
            ("density_b", &s.density[1][..]),
            ("log2_ratio", &s.log_ratio[..]),
            ("log2_ratio_sd", &s.sd[..]),
            ("z", &s.z[..]),
        ]);
    }
    maps.push(("bin_area", &s.bin_area[..]));
    maps
}

/// Tab-separated table with one line per non-empty pixel: genomic coordinates when known, matrix
/// indices, counts, the bin in the first partition, and the ensemble means.
pub fn write_tsv(out: &mut impl Write, c: &Contacts, s: &Summary) -> Result<()> {
    let maps = maps(c, s);
    let paired = c.counts.len() > 1;
    if c.axes.is_some() {
        write!(out, "chrom1\tstart1\tchrom2\tstart2\t")?;
    }
    write!(
        out,
        "row\tcol\tcount_a\t{}bin",
        if paired { "count_b\t" } else { "" }
    )?;
    for (name, _) in &maps {
        write!(out, "\t{name}")?;
    }
    writeln!(out)?;
    for i in 0..c.row.len() {
        if let Some([a, b]) = &c.axes {
            write!(
                out,
                "{}\t{}\t{}\t{}\t",
                a.chrom,
                a.start + u64::from(c.row[i]) * a.step,
                b.chrom,
                b.start + u64::from(c.col[i]) * b.step
            )?;
        }
        write!(
            out,
            "{}\t{}\t{}\t",
            c.row[i], c.col[i], c.counts[0][i] as f32
        )?;
        if paired {
            write!(out, "{}\t", c.counts[1][i] as f32)?;
        }
        write!(out, "{}", s.bins.label[i])?;
        for (_, values) in &maps {
            write!(out, "\t{}", values[i] as f32)?;
        }
        writeln!(out)?;
    }
    Ok(())
}

/// A row-major `f32` matrix as a NumPy `.npy` file.
pub fn write_npy(out: &mut impl Write, data: &[f32], shape: [usize; 2]) -> Result<()> {
    let mut header = format!(
        "{{'descr': '<f4', 'fortran_order': False, 'shape': ({}, {}), }}",
        shape[0], shape[1]
    );
    header.push_str(&" ".repeat(63 - (10 + header.len()) % 64));
    header.push('\n');
    out.write_all(b"\x93NUMPY\x01\x00")?;
    out.write_all(&(header.len() as u16).to_le_bytes())?;
    out.write_all(header.as_bytes())?;
    for v in data {
        out.write_all(&v.to_le_bytes())?;
    }
    Ok(())
}

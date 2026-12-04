//! Dense matrices in NumPy `.npy` format.

use crate::Result;
use crate::contacts::Coo;

pub const MAGIC: &[u8] = b"\x93NUMPY";

fn field<'a>(header: &'a str, name: &str) -> Result<&'a str> {
    let at = header
        .find(&format!("'{name}'"))
        .ok_or_else(|| format!("npy header lacks '{name}'"))?;
    Ok(header[at + name.len() + 2..].trim_start_matches([':', ' ']))
}

pub fn read(bytes: &[u8]) -> Result<Coo> {
    let wide = bytes.get(6).copied().ok_or("truncated npy file")? >= 2;
    let (len, body) = if wide {
        (u32::from_le_bytes(bytes[8..12].try_into()?) as usize, 12)
    } else {
        (
            usize::from(u16::from_le_bytes(bytes[8..10].try_into()?)),
            10,
        )
    };
    let header = std::str::from_utf8(bytes.get(body..body + len).ok_or("truncated npy header")?)?;
    let descr = field(header, "descr")?.trim_start_matches('\'');
    let descr = &descr[..descr.find('\'').ok_or("malformed npy descr")?];
    let fortran = field(header, "fortran_order")?.starts_with("True");
    let dims = field(header, "shape")?.trim_start_matches('(');
    let dims: Vec<usize> = dims[..dims.find(')').ok_or("malformed npy shape")?]
        .split(',')
        .filter_map(|d| d.trim().parse().ok())
        .collect();
    let &[h, w] = &dims[..] else {
        return Err(format!("expected a 2-D array, found shape {dims:?}").into());
    };
    if descr.starts_with('>') {
        return Err("big-endian npy files are not supported".into());
    }
    let size: usize = descr[2..].parse()?;
    let decode: fn(&[u8]) -> f64 = match &descr[1..] {
        "f8" => |b| f64::from_le_bytes(b.try_into().unwrap()),
        "f4" => |b| f64::from(f32::from_le_bytes(b.try_into().unwrap())),
        "i8" => |b| i64::from_le_bytes(b.try_into().unwrap()) as f64,
        "u8" => |b| u64::from_le_bytes(b.try_into().unwrap()) as f64,
        "i4" => |b| f64::from(i32::from_le_bytes(b.try_into().unwrap())),
        "u4" => |b| f64::from(u32::from_le_bytes(b.try_into().unwrap())),
        "i2" => |b| f64::from(i16::from_le_bytes(b.try_into().unwrap())),
        "u2" => |b| f64::from(u16::from_le_bytes(b.try_into().unwrap())),
        "i1" => |b| f64::from(b[0] as i8),
        "u1" | "b1" => |b| f64::from(b[0]),
        other => return Err(format!("unsupported npy dtype '{other}'").into()),
    };
    let data = bytes
        .get(body + len..body + len + h * w * size)
        .ok_or("truncated npy data")?;
    let mut coo = Coo {
        shape: [h, w],
        values: vec![Vec::new()],
        ..Coo::default()
    };
    for (p, v) in data
        .chunks_exact(size)
        .map(decode)
        .enumerate()
        .filter(|&(_, v)| v > 0.0)
    {
        let (r, c) = if fortran {
            (p % h, p / h)
        } else {
            (p / w, p % w)
        };
        coo.row.push(r as u32);
        coo.col.push(c as u32);
        coo.values[0].push(v);
    }
    Ok(coo)
}

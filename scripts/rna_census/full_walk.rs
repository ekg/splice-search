//! Read-only impg adapter: compile literal uniqueness for the existing k63 dictionary once,
//! then check stored molecule walks and stream per-axis placements without re-scanning genomes.
use impg::syng::{SyncmerParams, SyngIndex};
use std::collections::{HashMap, HashSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::thread;
const K: usize = 63;
const MASK: u128 = (1u128 << 126) - 1;
const RNA: &str = "CDC001_AprFemur_FLNC#0#";
const AX: [&str; 2] = ["CHM13", "GRCh38"];
fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}
fn pack(s: &[u8], rev: bool) -> u128 {
    assert_eq!(s.len(), K);
    let mut w = 0;
    for i in 0..K {
        let b = code(s[if rev { K - 1 - i } else { i }]);
        assert!(b < 4);
        w = (w << 2) | u128::from(if rev { 3 - b } else { b })
    }
    w
}
fn hash(x: u128) -> u64 {
    let mut v = (x as u64) ^ ((x >> 64) as u64).rotate_left(29);
    v = (v ^ (v >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    v = (v ^ (v >> 27)).wrapping_mul(0x94d049bb133111eb);
    v ^ (v >> 31)
}
fn ix(p: &str) -> io::Result<SyngIndex> {
    let x = SyngIndex::load(p, SyncmerParams::default())?;
    assert_eq!(x.syncmer_length_bp(), K);
    Ok(x)
}
fn fasta(p: &str, mut visit: impl FnMut(&str, &[u8]) -> io::Result<()>) -> io::Result<()> {
    let mut f = BufReader::with_capacity(1 << 20, File::open(p)?);
    let (mut line, mut seq, mut name) = (Vec::new(), Vec::new(), String::new());
    loop {
        line.clear();
        if f.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        let s = line.strip_suffix(b"\n").unwrap_or(&line);
        let s = s.strip_suffix(b"\r").unwrap_or(s);
        if let Some(h) = s.strip_prefix(b">") {
            if !name.is_empty() {
                visit(&name, &seq)?;
            }
            name = std::str::from_utf8(h)
                .unwrap()
                .split_ascii_whitespace()
                .next()
                .unwrap()
                .to_owned();
            seq.clear()
        } else {
            assert!(!name.is_empty());
            seq.extend_from_slice(s)
        }
    }
    if !name.is_empty() {
        visit(&name, &seq)?
    }
    Ok(())
}
fn hits(seq: &[u8], start: usize, lim: usize, keys: &[u128], slots: &[i32]) -> Vec<(i32, u32)> {
    let (mut v, mut fw, mut rc, mut run) = (Vec::new(), 0u128, 0u128, 0usize);
    let mask = slots.len() - 1;
    for (j, &b) in seq[start..lim + K - 1].iter().enumerate() {
        let x = code(b);
        if x == 4 {
            fw = 0;
            rc = 0;
            run = 0;
            continue;
        }
        fw = ((fw << 2) | x as u128) & MASK;
        rc = (rc >> 2) | (((3 - x) as u128) << 124);
        run += 1;
        if run < K {
            continue;
        }
        let key = fw.min(rc);
        let mut p = hash(key) as usize & mask;
        loop {
            let id = slots[p];
            if id == 0 {
                break;
            }
            if keys[id.unsigned_abs() as usize] == key {
                v.push((if key == fw { id } else { -id }, (start + j + 1 - K) as u32));
                break;
            }
            p = (p + 1) & mask
        }
    }
    v
}
fn atlas(prefix: &str, reference: &str, out: &Path, t: usize) -> io::Result<()> {
    let x = ix(prefix)?;
    let n = x.num_syncmer_nodes();
    assert!(n > 0 && n < i32::MAX as usize);
    let reads = x
        .name_map
        .path_to_name
        .iter()
        .filter(|k| k.starts_with(RNA))
        .count();
    let lens: HashMap<_, _> = x
        .name_map
        .path_to_name
        .iter()
        .zip(&x.name_map.path_to_length)
        .filter(|(name, _)| !name.starts_with(RNA))
        .map(|(name, &l)| (name.clone(), l))
        .collect();
    let cap = (n * 3 / 2 + 8).next_power_of_two();
    eprintln!(
        "Building literal positions for {n} immutable nodes; {reads} RNA paths; two reference axes"
    );
    let mut keys = vec![0u128; n + 1];
    let mut slots = vec![0i32; cap];
    let mut f = BufWriter::with_capacity(1 << 20, File::create_new(out.join("forward.bin"))?);
    f.write_all(&0u128.to_le_bytes())?;
    for i in 1..=n {
        let s = x.syncmer_seq(i as i32);
        let a = pack(&s, false);
        let b = pack(&s, true);
        let k = a.min(b);
        keys[i] = k;
        let mut j = hash(k) as usize & (cap - 1);
        while slots[j] != 0 {
            assert_ne!(
                keys[slots[j].unsigned_abs() as usize],
                k,
                "duplicate dictionary word"
            );
            j = (j + 1) & (cap - 1)
        }
        slots[j] = if k == a { i as i32 } else { -(i as i32) };
        f.write_all(&a.to_le_bytes())?
    }
    f.flush()?;
    drop(x);
    let mut loc = [vec![0u64; n + 1], vec![0u64; n + 1]];
    let mut contigs = BufWriter::new(File::create_new(out.join("contigs.tsv"))?);
    writeln!(contigs, "id\tassembly\tpath\tbases")?;
    let mut seen = HashSet::new();
    let mut bases = [0u64; 2];
    fasta(reference, |name, s| {
        assert_eq!(lens.get(name), Some(&(s.len() as u64)));
        assert!(seen.insert(name.to_string()) && s.len() < (1usize << 31));
        let ax = AX
            .iter()
            .position(|a| name.starts_with(&format!("{a}#0#")))
            .unwrap();
        let c = seen.len() as u64;
        bases[ax] += s.len() as u64;
        writeln!(contigs, "{c}\t{}\t{name}\t{}", AX[ax], s.len())?;
        let stop = s.len().saturating_sub(K - 1);
        const CH: usize = 1 << 19;
        for begin in (0..stop).step_by(CH * t) {
            thread::scope(|scope| {
                let jobs: Vec<_> = (begin..stop.min(begin + CH * t))
                    .step_by(CH)
                    .map(|j| {
                        let (a, b) = (&keys, &slots);
                        scope.spawn(move || hits(s, j, stop.min(j + CH), a, b))
                    })
                    .collect();
                for handle in jobs {
                    for (id, p) in handle.join().unwrap() {
                        let entry = &mut loc[ax][id.unsigned_abs() as usize];
                        *entry = if *entry == 0 {
                            (c << 32) | ((p as u64) << 1) | u64::from(id < 0)
                        } else {
                            u64::MAX
                        };
                    }
                }
            });
        }
        Ok(())
    })?;
    contigs.flush()?;
    assert_eq!(seen.len(), lens.len());
    for i in 0..2 {
        let mut file = BufWriter::with_capacity(
            1 << 20,
            File::create_new(out.join(format!("{}.loc64", AX[i])))?,
        );
        for v in &loc[i] {
            file.write_all(&v.to_le_bytes())?
        }
        file.flush()?;
    }
    fs::write(
        out.join("dimensions.tsv"),
        format!("{n}\t{}\t{reads}\t{}\t{}\n", seen.len(), bases[0], bases[1]),
    )?;
    Ok(())
}
// The three binary arrays are native little-endian integers. Read directly into initialized integer arrays.
#[cfg(not(target_endian = "little"))]
compile_error!("little-endian adapter only");
fn read_array<T: Default + Copy>(path: &Path, n: usize) -> io::Result<Vec<T>> {
    let mut f = File::open(path)?;
    let mut a = vec![T::default(); n];
    let size = std::mem::size_of_val(&*a);
    assert_eq!(f.metadata()?.len(), size as u64);
    let b = unsafe { std::slice::from_raw_parts_mut(a.as_mut_ptr().cast::<u8>(), size) };
    f.read_exact(b)?;
    Ok(a)
}
fn block(
    x: &SyngIndex,
    words: &[u128],
    loc: &[Vec<u64>; 2],
    nref: usize,
    first: Option<usize>,
    input: &str,
    out: &Path,
) -> io::Result<(usize, u64, u64)> {
    let mut writer: Vec<_> = AX
        .iter()
        .map(|a| {
            File::create_new(out.join(format!("{a}.tsv")))
                .map(|f| BufWriter::with_capacity(1 << 20, f))
        })
        .collect::<Result<_, _>>()?;
    for w in &mut writer {
        writeln!(
            w,
            "path\tbases\tsteps\tunique\trepeat\tunplaced\tanchors_q_signedContig_ref0"
        )?;
    }
    let (mut n, mut bases, mut nstep) = (0, 0u64, 0u64);
    fasta(input, |name, seq| {
        assert!(name.starts_with(RNA));
        let i = x.name_map.name_to_path[name] as usize;
        if let Some(k) = first {
            assert_eq!(i, nref + k + n, "graph/source ordinal changed");
        }
        assert_eq!(x.name_map.path_to_name[i], name);
        assert_eq!(x.name_map.path_to_length[i], seq.len() as u64);
        let steps = x.walk_path_range(i, 0, seq.len() as u64)?;
        assert_eq!(
            steps.len(),
            x.name_map.path_starts[i].as_ref().unwrap().num_syncmers as usize
        );
        let mut text = [String::new(), String::new()];
        let mut u = [0usize; 2];
        let mut m = [0usize; 2];
        let mut prev = None;
        for &(id, p) in &steps {
            let a = p as usize;
            assert!(prev.is_none_or(|v| v < a) && a + K <= seq.len());
            prev = Some(a);
            let k = id.unsigned_abs() as usize;
            assert!(k != 0 && k < words.len());
            assert_eq!(
                pack(&seq[a..a + K], id < 0),
                words[k],
                "signed step/source mismatch"
            );
            for j in 0..2 {
                let v = loc[j][k];
                if v == u64::MAX {
                    m[j] += 1
                } else if v != 0 {
                    use std::fmt::Write as _;
                    let ctg = (v >> 32) as i32 * if (v & 1 != 0) ^ (id < 0) { -1 } else { 1 };
                    let pos = (v as u32) >> 1;
                    if u[j] > 0 {
                        text[j].push(',')
                    }
                    write!(text[j], "{p}:{ctg}:{pos}").unwrap();
                    u[j] += 1
                }
            }
        }
        for j in 0..2 {
            writeln!(
                writer[j],
                "{name}\t{}\t{}\t{}\t{}\t{}\t{}",
                seq.len(),
                steps.len(),
                u[j],
                m[j],
                steps.len() - u[j] - m[j],
                text[j]
            )?;
        }
        n += 1;
        bases += seq.len() as u64;
        nstep += steps.len() as u64;
        Ok(())
    })?;
    for w in &mut writer {
        w.flush()?
    }
    Ok((n, bases, nstep))
}
fn serve(prefix: &str, dir: &Path) -> io::Result<()> {
    let x = ix(prefix)?;
    let dims = fs::read_to_string(dir.join("dimensions.tsv"))?;
    let d: Vec<usize> = dims
        .trim()
        .split('\t')
        .map(|s| s.parse().unwrap())
        .collect();
    let n = x.num_syncmer_nodes();
    assert_eq!(d.len(), 5);
    assert_eq!(d[0], n);
    assert_eq!(d[1] + d[2], x.name_map.path_to_name.len());
    let words = read_array::<u128>(&dir.join("forward.bin"), n + 1)?;
    let loc = [
        read_array::<u64>(&dir.join("CHM13.loc64"), n + 1)?,
        read_array::<u64>(&dir.join("GRCh38.loc64"), n + 1)?,
    ];
    for line in io::stdin().lock().lines() {
        let line = line?;
        let t: Vec<_> = line.split('\t').collect();
        assert_eq!(t.len(), 3);
        let first = if t[0] == "sample" {
            None
        } else {
            Some(t[0].parse().unwrap())
        };
        let (a, b, c) = block(&x, &words, &loc, d[1], first, t[1], Path::new(t[2]))?;
        println!("OK\t{a}\t{b}\t{c}");
        io::stdout().flush()?;
    }
    Ok(())
}
fn main() -> io::Result<()> {
    let a: Vec<_> = std::env::args().collect();
    match a.get(1).map(String::as_str){Some("atlas") if a.len()==6=>{let t=a[5].parse().unwrap();assert!((1..=16).contains(&t));atlas(&a[2],&a[3],Path::new(&a[4]),t)},Some("serve") if a.len()==4=>serve(&a[2],Path::new(&a[3])),_=>Err(io::Error::other("atlas PREFIX REFERENCE OUT THREADS | serve PREFIX ATLAS (private block requests on stdin)"))}
}

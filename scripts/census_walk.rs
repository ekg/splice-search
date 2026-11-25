//! Pilot bridge from the pinned impg library to sparse, strand-aware reference anchors.
//! Uses *stored molecule walks*, validating repeated node spellings in the underlying FASTA.
//! Locate the sampled nodes' literal 63-mers in BOTH strands of each reference independently:
//! a negative lookup must not just mean the reference failed to select that syncmer.
use impg::syng::{SyncmerParams, SyngIndex};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::thread;

const K: usize = 63;
const MASK: u128 = (1u128 << (2 * K)) - 1;
const LOW: usize = (1 << 26) - 1; // exact suffix filter: 8 MiB
const PREFIX: &str = "CDC001_AprFemur_FLNC#0#";
const SALT: &[u8] = b"fusion-census-v1:";
fn zmw(n: &str) -> &str {
    let raw = n.strip_prefix(PREFIX).expect("unexpected read namespace");
    let (movie, suffix) = raw.split_once('/').expect("missing movie");
    let (hole, _) = suffix.split_once('/').expect("missing hole");
    assert!(!movie.is_empty() && !hole.is_empty() && hole.bytes().all(|c| c.is_ascii_digit()));
    &raw[..movie.len() + 1 + hole.len()]
}
fn bucket(z: &str, m: u64) -> u64 {
    SALT.iter()
        .chain(z.as_bytes())
        .fold(0xcbf29ce484222325u64, |h, c| {
            (h ^ (*c as u64)).wrapping_mul(1099511628211)
        })
        % m
}
fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}
fn pack(bs: &[u8], reverse: bool) -> u128 {
    assert_eq!(bs.len(), K);
    let mut w = 0u128;
    for i in 0..K {
        let c = code(bs[if reverse { K - 1 - i } else { i }]);
        assert!(c < 4);
        w = (w << 2) | u128::from(if reverse { 3 - c } else { c });
    }
    w
}
fn fasta(
    path: &str,
    mut keep: impl FnMut(&str) -> bool,
    mut visit: impl FnMut(&str, &[u8]) -> io::Result<()>,
) -> io::Result<usize> {
    let mut f = BufReader::with_capacity(1 << 20, File::open(path)?);
    let (mut name, mut seq, mut line) = (String::new(), Vec::new(), Vec::new());
    let (mut use_it, mut total) = (false, 0);
    loop {
        line.clear();
        if f.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        let b = line.strip_suffix(b"\n").unwrap_or(&line);
        let b = b.strip_suffix(b"\r").unwrap_or(b);
        if let Some(h) = b.strip_prefix(b">") {
            if use_it {
                visit(&name, &seq)?;
            }
            seq.clear();
            name.clear();
            name.push_str(
                std::str::from_utf8(h)
                    .unwrap()
                    .split_ascii_whitespace()
                    .next()
                    .unwrap(),
            );
            use_it = keep(&name);
            total += 1;
        } else if use_it {
            seq.extend_from_slice(b)
        }
    }
    if use_it {
        visit(&name, &seq)?;
    }
    Ok(total)
}
#[derive(Clone, Default)]
struct Loc {
    n: u32,
    pos: u32,
    signed_ctg: i16,
}
struct Read {
    path: usize,
    len: usize,
    steps: Vec<(i32, u32)>,
}
fn words(
    seq: &[u8],
    start: usize,
    lim: usize,
    lookup: &HashMap<u128, i32>,
    prefix: &[u64],
) -> Vec<(i32, u32)> {
    let (mut hits, mut w, mut run) = (Vec::new(), 0u128, 0usize);
    for (i, &b) in seq[start..lim + K - 1].iter().enumerate() {
        let c = code(b);
        if c == 4 {
            w = 0;
            run = 0;
            continue;
        }
        w = ((w << 2) | u128::from(c)) & MASK;
        run += 1;
        if run >= K {
            let lo = w as usize & LOW;
            if prefix[lo >> 6] & (1 << (lo & 63)) != 0 {
                if let Some(&slot) = lookup.get(&w) {
                    hits.push((slot, (start + i + 1 - K) as u32))
                }
            }
        }
    }
    hits
}
fn main() -> io::Result<()> {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(
        a.len(),
        8,
        "INDEX REFERENCES.fa READS.fa DIR MOD BUCKET THREADS"
    );
    let out = Path::new(&a[4]);
    std::fs::create_dir(out)?;
    let mo: u64 = a[5].parse().unwrap();
    let rem: u64 = a[6].parse().unwrap();
    let threads: usize = a[7].parse().unwrap();
    assert!(rem < mo && (1..=16).contains(&threads));
    let ix = SyngIndex::load(&a[1], SyncmerParams::default())?;
    assert_eq!(ix.syncmer_length_bp(), K);
    let nm = &ix.name_map;
    let sample = |n: &str| bucket(zmw(n), mo) == rem;
    let nr = nm
        .path_to_name
        .iter()
        .filter(|n| n.starts_with(PREFIX))
        .count();
    let selected: HashSet<usize> = nm
        .path_to_name
        .iter()
        .enumerate()
        .filter(|(_, n)| n.starts_with(PREFIX) && sample(n))
        .map(|(i, _)| i)
        .collect();
    assert!(
        !selected.is_empty() && selected.len() <= 350_000,
        "pilot cap is 350,000 paths; shard larger runs"
    );
    eprintln!(
        "CENSUS selected {} of {} paths; checking their stored walks",
        selected.len(),
        nr
    );
    let mut sf = BufWriter::new(File::create(out.join("sample.fa"))?);
    let (mut seen, mut reads, mut by_node, mut slots) = (
        HashSet::new(),
        Vec::new(),
        HashMap::<i32, (i32, u128)>::new(),
        Vec::<u128>::new(),
    );
    slots.push(0); // signed slot numbers are 1-based
    let raw_n = fasta(&a[3], sample, |name, seq| {
        let i = nm.name_to_path[name] as usize;
        assert!(selected.contains(&i) && seen.insert(i));
        assert_eq!(nm.path_to_length[i], seq.len() as u64);
        let walk = ix.walk_path_range(i, 0, seq.len() as u64)?;
        assert_eq!(
            walk.len(),
            nm.path_starts[i].as_ref().unwrap().num_syncmers as usize
        );
        let mut steps = Vec::with_capacity(walk.len());
        for (node, pos) in walk {
            let s = pos as usize;
            let k = pack(&seq[s..s + K], node < 0);
            let (id, original) = *by_node.entry(node.abs()).or_insert_with(|| {
                let id = slots.len() as i32;
                slots.push(k);
                (id, k)
            });
            assert_eq!(original, k, "node spelling mismatch on {} at {}", name, pos);
            steps.push((id * node.signum(), pos as u32));
        }
        writeln!(sf, ">{}", name)?;
        sf.write_all(seq)?;
        sf.write_all(b"\n")?;
        reads.push(Read {
            path: i,
            len: seq.len(),
            steps,
        });
        Ok(())
    })?;
    sf.flush()?;
    assert_eq!(raw_n, nr);
    assert_eq!(seen, selected);
    let names: Vec<_> = reads
        .iter()
        .map(|r| nm.path_to_name[r.path].clone())
        .collect();
    let rlengths: HashMap<_, _> = nm
        .path_to_name
        .iter()
        .zip(nm.path_to_length.iter())
        .filter(|(n, _)| !n.starts_with(PREFIX))
        .map(|(n, l)| (n.clone(), *l as usize))
        .collect();
    drop(ix);
    drop(by_node);
    drop(seen);
    drop(selected);
    let mut lookup = HashMap::with_capacity(2 * slots.len());
    let mut prefix = vec![0u64; (LOW + 1) / 64];
    for (id, &fw) in slots.iter().enumerate().skip(1) {
        let (mut x, mut rc) = (fw, 0u128);
        for _ in 0..K {
            rc = (rc << 2) | (3 - (x & 3));
            x >>= 2;
        }
        for (w, s) in [(fw, id as i32), (rc, -(id as i32))] {
            assert!(
                lookup.insert(w, s).is_none(),
                "different node IDs spell same word"
            );
            let lo = w as usize & LOW;
            prefix[lo >> 6] |= 1 << (lo & 63);
        }
    }
    let mut locs = [
        vec![Loc::default(); slots.len()],
        vec![Loc::default(); slots.len()],
    ];
    eprintln!(
        "CENSUS locating {} distinct sampled nodes, both strands",
        slots.len() - 1
    );
    let mut refs = BufWriter::new(File::create(out.join("contigs.tsv"))?);
    writeln!(refs, "id\tassembly\tpath\tbases")?;
    let mut ref_seen = HashSet::new();
    let mut contigs = 0i16;
    let mut bases = [0u64; 2];
    fasta(
        &a[2],
        |_| true,
        |name, seq| {
            let axis = if name.starts_with("CHM13#0#") {
                0
            } else if name.starts_with("GRCh38#0#") {
                1
            } else {
                panic!("unknown assembly {}", name)
            };
            assert!(ref_seen.insert(name.to_string()));
            assert_eq!(rlengths[name], seq.len());
            assert!(seq.len() <= u32::MAX as usize);
            bases[axis] += seq.len() as u64;
            contigs += 1;
            writeln!(
                refs,
                "{}\t{}\t{}\t{}",
                contigs,
                ["CHM13", "GRCh38"][axis],
                name,
                seq.len()
            )?;
            let stop = seq.len().saturating_sub(K - 1);
            const CHUNK: usize = 1 << 20;
            for lo in (0..stop).step_by(CHUNK * threads) {
                thread::scope(|scope| {
                    let jobs: Vec<_> = (lo..stop.min(lo + CHUNK * threads))
                        .step_by(CHUNK)
                        .map(|s| {
                            let (dict, bits) = (&lookup, &prefix);
                            scope.spawn(move || words(seq, s, stop.min(s + CHUNK), dict, bits))
                        })
                        .collect();
                    for j in jobs {
                        for (slot, pos) in j.join().unwrap() {
                            let hit = &mut locs[axis][slot.unsigned_abs() as usize];
                            if hit.n == 0 {
                                hit.signed_ctg = contigs * slot.signum() as i16;
                                hit.pos = pos;
                            }
                            hit.n += 1;
                        }
                    }
                });
            }
            Ok(())
        },
    )?;
    refs.flush()?;
    assert_eq!(ref_seen.len(), rlengths.len());
    assert!(bases.iter().all(|b| *b > 0));
    for (axis, table) in locs.iter().enumerate() {
        let mut f = BufWriter::with_capacity(
            1 << 20,
            File::create(out.join(["CHM13.tsv", "GRCh38.tsv"][axis]))?,
        );
        writeln!(
            f,
            "path\tbases\tsteps\tunique\trepeat\tunplaced\tanchors_q_signedContig_ref0"
        )?;
        for (r, name) in reads.iter().zip(&names) {
            let (mut u, mut m) = (0, 0);
            let mut anchors = String::new();
            for &(slot, q) in &r.steps {
                let h = &table[slot.unsigned_abs() as usize];
                if h.n > 1 {
                    m += 1;
                } else if h.n == 1 {
                    use std::fmt::Write as _;
                    if u > 0 {
                        anchors.push(',')
                    };
                    write!(
                        anchors,
                        "{}:{}:{}",
                        q,
                        h.signed_ctg as i32 * slot.signum(),
                        h.pos
                    )
                    .unwrap();
                    u += 1;
                }
            }
            writeln!(
                f,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                name,
                r.len,
                r.steps.len(),
                u,
                m,
                r.steps.len() - u - m,
                anchors
            )?;
        }
        f.flush()?;
    }
    let mut f = File::create(out.join("walk.json"))?;
    writeln!(f,"{{\"sampling\":\"FNV1a64(fusion-census-v1:movie/hole) modulo\",\"mod\":{},\"bucket\":{},\"input_paths\":{},\"sample_paths\":{},\"distinct_sample_nodes\":{},\"chm13_bases\":{},\"grch38_bases\":{},\"reference_paths\":{},\"threads\":{}}}",mo,rem,nr,reads.len(),slots.len()-1,bases[0],bases[1],contigs,threads)?;
    eprintln!("CENSUS anchors complete: {} reads", reads.len());
    Ok(())
}

//! Project *stored public SYNG walks*, not SAM positions, to four separate coordinate axes.
//! Query dictionary is the exact spelling of the frozen graph's nodes (both strands).
use impg::syng::{SyncmerParams, SyngIndex};
use std::{
    collections::HashMap,
    fs::{self, File},
    io::{self, Write},
    os::unix::fs::FileExt,
    path::Path,
};
#[cfg(not(target_endian = "little"))]
compile_error!("pilot binary layout requires little endian");
mod word;
fn write_bin<T: Copy>(p: &Path, v: &[T]) -> io::Result<()> {
    // Callers pass only u64 or i32; no padding or uninitialized bytes.
    let b =
        unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u8, std::mem::size_of_val(v)) };
    let mut f = File::create_new(p)?;
    f.write_all(b)?;
    f.sync_all()
}
fn dictionary(ix: &SyngIndex, out: &Path) -> io::Result<()> {
    let n = ix.num_syncmer_nodes();
    assert!(n > 0 && n < i32::MAX as usize);
    let mut words = vec![0u64; n + 1];
    let m = (n * 3 / 2 + 1).next_power_of_two();
    let mut slots = vec![0i32; m];
    for i in 1..=n {
        let seq = ix.syncmer_seq(i as i32);
        let (key, rc) = word::whole(&seq).expect("invalid stored node");
        words[i] = key;
        let mut s = word::hash(key) as usize & (m - 1);
        while slots[s] != 0 {
            assert_ne!(
                words[slots[s].unsigned_abs() as usize],
                key,
                "duplicate spelled node"
            );
            s = (s + 1) & (m - 1);
        }
        slots[s] = if rc { -(i as i32) } else { i as i32 };
    }
    write_bin(&out.join("node.u64"), &words)?;
    write_bin(&out.join("slot.i32"), &slots)?;
    eprintln!("Bound {n} distinct signed graph spellings");
    Ok(())
}
fn axis(n: &str) -> usize {
    match n.split('#').collect::<Vec<_>>()[..] {
        ["GRCh38", "0", _] => 0,
        ["CHM13", "0", _] => 1,
        ["HG00097", "1", _] => 2,
        ["HG00097", "2", _] => 3,
        _ => panic!("unbound public axis"),
    }
}
#[derive(Clone, Copy)]
struct Entry {
    len: u64,
    off: u64,
    bases: u64,
    bytes: u64,
}
fn source(f: &File, e: Entry, lo: u64, hi: u64) -> io::Result<Vec<u8>> {
    assert!(lo < hi && hi <= e.len);
    let at = |p| e.off + (p / e.bases) * e.bytes + p % e.bases;
    let mut v = vec![0; (at(hi - 1) + 1 - at(lo)) as usize];
    f.read_exact_at(&mut v, at(lo))?;
    v.retain(|&x| x != b'\n' && x != b'\r');
    assert_eq!(v.len() as u64, hi - lo);
    Ok(v)
}
fn coordinates(
    ix: &SyngIndex,
    fa: &File,
    entries: &HashMap<String, Entry>,
    out: &Path,
    ax: usize,
) -> io::Result<()> {
    let mut loc = vec![0u64; ix.num_syncmer_nodes() + 1];
    let mut tot = 0u64;
    let mut lit = 0u64;
    let mut contigs = 0;
    for (i, n) in ix
        .name_map
        .path_to_name
        .iter()
        .enumerate()
        .filter(|(_, n)| axis(n) == ax)
    {
        let e = entries[n];
        assert!(e.len < 1 << 31);
        assert_eq!(e.len, ix.name_map.path_to_length[i]);
        let mut seen = 0;
        let mut prev = None;
        for lo in (0..e.len).step_by(1 << 20) {
            let hi = (lo + (1 << 20)).min(e.len);
            let end = (hi + word::K as u64 - 1).min(e.len);
            let seq = source(fa, e, lo, end)?;
            for (node, p) in ix.walk_path_range(i, lo, hi)? {
                if p < lo || p >= hi {
                    continue;
                }
                assert!(prev.is_none_or(|x| x < p));
                prev = Some(p);
                let k = node.unsigned_abs() as usize;
                assert!(k > 0 && k < loc.len() && p + word::K as u64 <= e.len);
                // Verify all steps on small fixture paths; also the first and regularly spaced steps on each real path.
                if seen % 1024 == 0 || e.len < 100000 {
                    let s = (p - lo) as usize;
                    assert!(
                        ix.syncmer_seq(node)
                            .eq_ignore_ascii_case(&seq[s..s + word::K]),
                        "public path/dictionary spelling mismatch"
                    );
                    lit += 1;
                }
                let packed = ((i as u64 + 1) << 32) | (p << 1) | u64::from(node < 0);
                loc[k] = if loc[k] == 0 || loc[k] == packed {
                    packed
                } else {
                    u64::MAX
                };
                seen += 1;
            }
        }
        assert_eq!(
            seen,
            ix.name_map.path_starts[i].as_ref().unwrap().num_syncmers as u64
        );
        tot += seen;
        contigs += 1;
    }
    assert!(contigs > 0 && tot > 0 && lit > 0);
    write_bin(&out.join(format!("axis{ax}.u64")), &loc)?;
    let unique = loc.iter().filter(|&&v| v != 0 && v != u64::MAX).count();
    let multi = loc.iter().filter(|&&v| v == u64::MAX).count();
    fs::write(out.join(format!("axis{ax}.tsv")),format!("paths\tsteps\tliteral_checks\tunique_nodes\tmultiple_nodes\n{contigs}\t{tot}\t{lit}\t{unique}\t{multi}\n"))?;
    eprintln!("Completed coordinate axis {ax}: {tot} steps");
    Ok(())
}
fn main() -> io::Result<()> {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 4, "INDEX FASTA NEW_ATLAS_DIR");
    let out = Path::new(&a[3]);
    fs::create_dir(out)?;
    let meta = fs::read_to_string(format!("{}.syng.meta", a[1]))?;
    assert!(meta.lines().any(|x| x == "version\t2"));
    let ix = SyngIndex::load(&a[1], SyncmerParams::default())?;
    assert_eq!(ix.syncmer_length_bp(), word::K);
    let mut ents = HashMap::new();
    for s in fs::read_to_string(format!("{}.fai", a[2]))?.lines() {
        let t: Vec<_> = s.split('\t').collect();
        assert_eq!(t.len(), 5);
        let num = |i: usize| t[i].parse::<u64>().unwrap();
        assert!(ents
            .insert(
                t[0].to_string(),
                Entry {
                    len: num(1),
                    off: num(2),
                    bases: num(3),
                    bytes: num(4)
                }
            )
            .is_none());
    }
    let fa = File::open(&a[2])?;
    assert_eq!(ents.len(), ix.name_map.path_to_name.len());
    let mut f = File::create_new(out.join("paths.tsv"))?;
    for (i, n) in ix.name_map.path_to_name.iter().enumerate() {
        writeln!(f, "{i}\t{}\t{n}\t{}", axis(n), ents[n].len)?;
    }
    f.sync_all()?;
    std::thread::scope(|s| -> io::Result<()> {
        let jobs: Vec<_> = (0..4)
            .map(|ax| {
                s.spawn({
                    let (ix, fa, e) = (&ix, &fa, &ents);
                    move || coordinates(ix, fa, e, out, ax)
                })
            })
            .collect();
        dictionary(&ix, out)?;
        for j in jobs {
            j.join().unwrap()?;
        }
        Ok(())
    })?;
    fs::write(
        out.join("layout"),
        "dna-syng-atlas-v1\nk=31\nlittle-endian\n",
    )?;
    Ok(())
}

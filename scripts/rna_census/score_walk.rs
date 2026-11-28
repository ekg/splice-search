//! Membership on the *actual stored read path*. An exact raw 63-mer is a candidate, not a stored step.
//! A private request lists molecule path, source length and all candidate (query_pos,signed_node) pairs;
//! the caller has already tested the underlying bases and checked complete-source order/EOF.
use impg::syng::{SyncmerParams, SyngIndex};
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
fn main() -> io::Result<()> {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3, "score-walk PREFIX NODE_ID_CANONICAL_SEQUENCE");
    let ix = SyngIndex::load(&a[1], SyncmerParams::default())?;
    assert_eq!(ix.syncmer_length_bp(), 63);
    let mut valid = HashMap::new();
    for line in BufReader::new(File::open(&a[2])?).lines() {
        let l = line?;
        let (id, s) = l.split_once('\t').unwrap();
        let i: i32 = id.parse().unwrap();
        assert!(i != 0 && i.unsigned_abs() as usize <= ix.num_syncmer_nodes());
        assert!(
            ix.syncmer_seq(i).eq_ignore_ascii_case(s.as_bytes()),
            "incorrect signed-node sequence"
        );
        assert!(valid.insert(i.unsigned_abs(), i).is_none());
    }
    for line in io::stdin().lock().lines() {
        let l = line?;
        let (p, q) = l.split_once('\t').unwrap();
        let mut out = BufWriter::new(File::create_new(q)?);
        let (mut n, mut candidates, mut placed) = (0u64, 0u64, 0u64);
        for row in BufReader::new(File::open(p)?).lines() {
            let row = row?;
            let mut t = row.split('\t');
            let name = t.next().unwrap();
            let sz: u64 = t.next().unwrap().parse().unwrap();
            let mut wanted = HashSet::new();
            for hit in t.next().unwrap().split(',') {
                let (p, id) = hit.split_once(':').unwrap();
                let off: u64 = p.parse().unwrap();
                let k: i32 = id.parse().unwrap();
                assert!(
                    valid.contains_key(&k.unsigned_abs())
                        && off + 63 <= sz
                        && wanted.insert((off, k))
                );
            }
            assert!(t.next().is_none() && !wanted.is_empty());
            let i = ix.name_map.name_to_path[name] as usize;
            assert_eq!(ix.name_map.path_to_name[i], name);
            assert_eq!(ix.name_map.path_to_length[i], sz);
            let st = ix.walk_path_range(i, 0, sz)?;
            assert_eq!(
                st.len(),
                ix.name_map.path_starts[i].as_ref().unwrap().num_syncmers as usize
            );
            let mut yes = Vec::new();
            for (id, pos) in st {
                if wanted.contains(&(pos, id)) {
                    yes.push(format!("{pos}:{id}"));
                }
            }
            n += 1;
            candidates += wanted.len() as u64;
            placed += yes.len() as u64;
            writeln!(out, "{name}\t{}", yes.join(","))?;
        }
        out.flush()?;
        println!("OK\t{n}\t{candidates}\t{placed}");
        io::stdout().flush()?;
    }
    Ok(())
}

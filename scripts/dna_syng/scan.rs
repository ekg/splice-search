//! Stream real DNA fragments over the signed nodes and stored-walk positions of a frozen SYNG.
//! Emits PRIVATE observations, not fusions. No gene name, exon, CIGAR, SA, BAM location or RNA input.
mod word;
use memmap2::Mmap;
use rayon::prelude::*;
use std::{
    fs::{self, File},
    io::{self, BufRead, BufWriter, Write},
    path::Path,
};
use word::K;
#[cfg(not(target_endian = "little"))]
compile_error!("little-endian atlas required");
struct Map<T> {
    m: Mmap,
    _t: std::marker::PhantomData<T>,
}
impl<T> Map<T> {
    fn open(p: &Path) -> io::Result<Self> {
        let m = unsafe { Mmap::map(&File::open(p)?)? };
        assert!(
            m.len() > 0
                && m.len() % std::mem::size_of::<T>() == 0
                && (m.as_ptr() as usize) % std::mem::align_of::<T>() == 0
        );
        Ok(Self {
            m,
            _t: std::marker::PhantomData,
        })
    }
    fn a(&self) -> &[T] {
        unsafe {
            std::slice::from_raw_parts(
                self.m.as_ptr().cast(),
                self.m.len() / std::mem::size_of::<T>(),
            )
        }
    }
}
struct Atlas {
    keys: Map<u64>,
    slots: Map<i32>,
    axes: Vec<Map<u64>>,
    names: Vec<String>,
    primary: Vec<bool>,
}
struct Seed {
    q: i32,
    id: usize,
    neg: bool,
}
#[derive(Clone, Copy, Debug)]
struct Arm {
    p: usize,
    rev: bool,
    org: i64,
    lo: i32,
    hi: i32,
    n: u32,
}
impl Arm {
    fn span(self) -> i32 {
        self.hi - self.lo
    }
    fn strong(self) -> bool {
        self.n >= 2 && self.span() >= 39
    }
    fn at(self, q: i32) -> i64 {
        self.org + if self.rev { -(q as i64) } else { q as i64 }
    }
}
impl Atlas {
    fn open(p: &Path) -> io::Result<Self> {
        assert_eq!(
            fs::read_to_string(p.join("layout"))?,
            "dna-syng-atlas-v1\nk=31\nlittle-endian\n"
        );
        let keys = Map::open(&p.join("node.u64"))?;
        let slots = Map::open(&p.join("slot.i32"))?;
        assert!(slots.a().len().is_power_of_two() && slots.a().len() > keys.a().len());
        let mut axes = Vec::new();
        for j in 0..4 {
            let a = Map::open(&p.join(format!("axis{j}.u64")))?;
            assert_eq!(keys.a().len(), a.a().len());
            axes.push(a);
        }
        let (mut names, mut primary) = (vec![], vec![]);
        for s in fs::read_to_string(p.join("paths.tsv"))?.lines() {
            let t: Vec<_> = s.split('\t').collect();
            assert_eq!(t[0].parse::<usize>().unwrap(), names.len());
            let c = t[2].split('#').nth(2).unwrap();
            let primary_chr = c.strip_prefix("chr").is_some_and(|z| {
                z == "X" || z == "Y" || z.parse::<u8>().is_ok_and(|i| (1..=22).contains(&i))
            });
            primary.push(t[1] == "0" && primary_chr);
            names.push(t[2].to_string());
        }
        Ok(Self {
            keys,
            slots,
            axes,
            names,
            primary,
        })
    }
    fn seeds(&self, s: &[u8], qual: &[u8]) -> Vec<Seed> {
        assert!(s.len() == qual.len() && s.len() > 0 && s.len() <= 10000);
        let (mut fw, mut rc, mut len) = (0u64, 0u64, 0usize);
        let mut ans = Vec::new();
        let k = self.keys.a();
        let slots = self.slots.a();
        let mask = slots.len() - 1;
        for (i, (&b, &q)) in s.iter().zip(qual.iter()).enumerate() {
            assert!((33..=126).contains(&q));
            if let Some(x) = word::base(b).filter(|_| q >= 53) {
                fw = ((fw << 2) | x) & word::MASK;
                rc = (rc >> 2) | ((3 - x) << (2 * (K - 1)));
                len += 1;
            } else {
                fw = 0;
                rc = 0;
                len = 0;
                continue;
            }
            if len < K {
                continue;
            }
            let key = fw.min(rc);
            let mut pos = word::hash(key) as usize & mask;
            loop {
                let slot = slots[pos];
                if slot == 0 {
                    break;
                }
                let id = slot.unsigned_abs() as usize;
                if k[id] == key {
                    ans.push(Seed {
                        q: (i + 1 - K) as i32,
                        id,
                        neg: (rc < fw) ^ (slot < 0),
                    });
                    break;
                }
                pos = (pos + 1) & mask;
            }
        }
        ans
    }
    fn arms(&self, seeds: &[Seed], axis: usize) -> Vec<Arm> {
        let mut runs: Vec<Arm> = vec![];
        let t = self.axes[axis].a();
        for s in seeds {
            let v = t[s.id];
            if v == 0 || v == u64::MAX {
                continue;
            }
            let p = (v >> 32) as usize - 1;
            let start = ((v as u32) >> 1) as i64;
            let rev = s.neg ^ (v & 1 != 0);
            let org = if rev {
                start + K as i64 + s.q as i64
            } else {
                start - s.q as i64
            };
            if let Some(a) = runs
                .iter_mut()
                .rev()
                .find(|a| a.p == p && a.rev == rev && a.org == org && s.q <= a.hi + 18)
            {
                a.hi = s.q + K as i32;
                a.n += 1;
            } else {
                runs.push(Arm {
                    p,
                    rev,
                    org,
                    lo: s.q,
                    hi: s.q + K as i32,
                    n: 1,
                });
            }
        }
        runs
    }
    fn class(&self, a: Arm, b: Arm) -> Option<&'static str> {
        if a.p != b.p {
            return Some(if self.primary[a.p] && self.primary[b.p] {
                "trans"
            } else {
                "unplaced_or_other_path"
            });
        }
        if a.rev != b.rev {
            return Some("cis_flip");
        }
        let d = (b.org - a.org) * if a.rev { -1 } else { 1 };
        if d >= 1000 {
            Some("cis_skip")
        } else if d <= -1000 {
            Some("cis_backtrack")
        } else {
            None
        }
    }
}
const FIELDS: [&str; 18] = [
    "fragments_or_single_records",
    "mates",
    "mate_no_q20_node",
    "mate_no_unique_GRCh38_step",
    "mate_no_strong_GRCh38_arm",
    "mates_with_strong_arm",
    "mates_single_split_model",
    "mates_multiple_models",
    "split_with_ordinary_panel_alternative",
    "split_for_review",
    "complete_pairs",
    "pairs_both_well_placed",
    "inward_span_1_250",
    "inward_span_251_500",
    "inward_span_501_2000",
    "pair_discordant",
    "discordant_with_ordinary_panel_alternative",
    "discordant_for_review",
];
#[derive(Default)]
struct ResultRow {
    c: [u64; 18],
    lines: Vec<String>,
}
struct One {
    seeds: Vec<Seed>,
    runs: Vec<Arm>,
    len: i32,
}
fn major(runs: &[Arm], len: i32) -> Option<Arm> {
    let mut v = runs
        .iter()
        .copied()
        .filter(|x| x.strong() && x.span() * 3 >= len * 2);
    let a = v.next()?;
    if v.next().is_some()
        || runs.iter().any(|b| {
            b.strong() && b.span() * 3 >= len && (a.p, a.org, a.rev) != (b.p, b.org, b.rev)
        })
    {
        None
    } else {
        Some(a)
    }
}
fn span(a: Arm, b: Arm) -> Option<i64> {
    if a.p != b.p || a.rev == b.rev {
        return None;
    }
    let n = if a.rev { a.org - b.org } else { b.org - a.org };
    (1..=2000).contains(&n).then_some(n)
}
fn line(
    at: &Atlas,
    name: &str,
    m: &str,
    cls: &str,
    flag: &str,
    a: Arm,
    b: Arm,
    pair: bool,
    seq: &str,
    qual: &str,
) -> String {
    let side1 = if a.rev { 'R' } else { 'L' };
    let side2 = if pair {
        if b.rev {
            'R'
        } else {
            'L'
        }
    } else if b.rev {
        'L'
    } else {
        'R'
    };
    // Cuts on this line are inner ends of anchored arms, NOT nucleotide-resolved breakpoints.
    let x = a.at(a.hi);
    let y = b.at(if pair { b.hi } else { b.lo });
    format!("{name}\t{m}\t{cls}\t{flag}\t{}\t{side1}\t{x}\t{}\t{side2}\t{y}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{seq}\t{qual}\n",at.names[a.p],at.names[b.p],a.lo,a.hi,a.n,b.lo,b.hi,b.n,a.org,b.org)
}
fn one(at: &Atlas, name: &str, m: &str, s: &str, q: &str, r: &mut ResultRow) -> One {
    let seeds = at.seeds(s.as_bytes(), q.as_bytes());
    let runs = at.arms(&seeds, 0);
    r.c[1] += 1;
    r.c[2] += u64::from(seeds.is_empty());
    r.c[3] += u64::from(runs.is_empty());
    let strong: Vec<_> = runs.iter().copied().filter(|x| x.strong()).collect();
    r.c[4] += u64::from(strong.is_empty());
    r.c[5] += u64::from(!strong.is_empty());
    let mut models = vec![];
    for &a in &strong {
        for &b in &strong {
            let gap = b.lo - a.hi;
            if !(-8..=35).contains(&gap)
                || a.hi.min(b.lo) - a.lo < K as i32
                || b.hi - a.hi.max(b.lo) < K as i32
            {
                continue;
            }
            if let Some(cls) = at.class(a, b) {
                models.push((a, b, cls));
            }
        }
    }
    if models.len() > 1 {
        r.c[7] += 1;
    } else if let Some((a, b, cls)) = models.pop() {
        r.c[6] += 1;
        let explains = |x: &Arm| x.strong() && x.lo <= a.hi - K as i32 && x.hi >= b.lo + K as i32;
        let alt =
            runs.iter().any(explains) || (1..4).any(|ax| at.arms(&seeds, ax).iter().any(explains));
        r.c[if alt { 8 } else { 9 }] += 1;
        r.lines.push(line(
            at,
            name,
            m,
            cls,
            if alt {
                "ordinary_panel_alternative"
            } else {
                "review"
            },
            a,
            b,
            false,
            s,
            q,
        ));
    }
    One {
        seeds,
        runs,
        len: s.len() as i32,
    }
}
fn analyze(at: &Atlas, row: &str) -> ResultRow {
    let t: Vec<_> = row.trim_end_matches(['\r', '\n']).split('\t').collect();
    assert!(t.len() >= 5 && !t[1].is_empty());
    let mut r = ResultRow::default();
    r.c[0] = 1;
    match t[0] {
        "S" => {
            assert!(t.len() == 5 && (t[2] == "1" || t[2] == "2"));
            one(at, t[1], t[2], t[3], t[4], &mut r);
        }
        "P" => {
            assert!(t.len() == 6);
            r.c[10] = 1;
            let l = one(at, t[1], "1", t[2], t[3], &mut r);
            let h = one(at, t[1], "2", t[4], t[5], &mut r);
            if let (Some(a), Some(b)) = (major(&l.runs, l.len), major(&h.runs, h.len)) {
                r.c[11] = 1;
                if let Some(n) = span(a, b) {
                    r.c[if n <= 250 {
                        12
                    } else if n <= 500 {
                        13
                    } else {
                        14
                    }] = 1;
                } else {
                    r.c[15] = 1;
                    let alt = (1..4).any(|ax| {
                        let u = at.arms(&l.seeds, ax);
                        let v = at.arms(&h.seeds, ax);
                        u.iter().any(|&x| {
                            x.strong()
                                && x.span() * 3 >= l.len * 2
                                && v.iter().any(|&y| {
                                    y.strong() && y.span() * 3 >= h.len * 2 && span(x, y).is_some()
                                })
                        })
                    });
                    r.c[if alt { 16 } else { 17 }] = 1;
                    let c = if a.p != b.p {
                        if at.primary[a.p] && at.primary[b.p] {
                            "pair_trans"
                        } else {
                            "pair_other_path"
                        }
                    } else {
                        "pair_cis_discordant"
                    };
                    r.lines.push(line(
                        at,
                        t[1],
                        "pair",
                        c,
                        if alt {
                            "ordinary_panel_alternative"
                        } else {
                            "review"
                        },
                        a,
                        b,
                        true,
                        ".",
                        ".",
                    ));
                }
            }
        }
        _ => panic!("unexpected private stream format"),
    };
    r
}
fn main() -> io::Result<()> {
    let a: Vec<_> = std::env::args().collect();
    assert_eq!(a.len(), 3, "ATLAS NEW_OUTPUT_DIR < PRIVATE_STREAM");
    let at = Atlas::open(Path::new(&a[1]))?;
    let o = Path::new(&a[2]);
    fs::create_dir(o)?;
    let mut f = BufWriter::new(File::create_new(o.join("observations.tsv"))?);
    writeln!(f,"template\tmate\tclass\tstatus\tpath1\tside1\tinner1\tpath2\tside2\tinner2\tqlo1\tqhi1\tsteps1\tqlo2\tqhi2\tsteps2\tintercept1\tintercept2\tsame_mate_bases\tsame_mate_quality")?;
    let mut counts = [0u64; 18];
    let mut it = io::stdin().lock().lines();
    loop {
        let chunk: Vec<_> = it.by_ref().take(2048).collect::<io::Result<_>>()?;
        if chunk.is_empty() {
            break;
        }
        for r in chunk
            .par_iter()
            .map(|s| analyze(&at, s))
            .collect::<Vec<_>>()
        {
            for (i, n) in r.c.iter().enumerate() {
                counts[i] += n;
            }
            for s in r.lines {
                f.write_all(s.as_bytes())?;
            }
        }
    }
    f.flush()?;
    assert!(
        counts[0] > 0
            && counts[1] == counts[4] + counts[5]
            && counts[6] == counts[8] + counts[9]
            && counts[11] == counts[12..=15].iter().sum::<u64>()
            && counts[15] == counts[16] + counts[17]
    );
    let mut qc = File::create_new(o.join("counts.tsv"))?;
    for (k, v) in FIELDS.iter().zip(counts) {
        writeln!(qc, "{k}\t{v}")?;
    }
    Ok(())
}

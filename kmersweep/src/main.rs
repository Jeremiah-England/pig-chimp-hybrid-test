//! kmersweep: a fast re-implementation of the "BOOMSTICK" search from
//! McCarthy (2024): find, in each ~100 kb segment of a target genome, which of
//! a large set of 40-mer queries occur with <= 5 mismatches (no gaps).
//!
//! Instead of comparing every query against every segment (4e10 searches),
//! we use the pigeonhole principle. Split a 40-mer into blocks at offsets
//! 0, 13, 26 (13 bases each). If the whole 40-mer has <= 5 mismatches, at
//! least one block has <= 1 mismatch. So we index every query block *and all
//! its 1-substitution neighbours* in a flat table keyed by the 13-mer
//! (4^13 = 67M slots), scan each target position once, and verify only the
//! few candidates in that slot with an XOR + popcount on 2-bit-packed DNA.
//!
//! Subcommands:
//!   sample <genome.fa.gz> <step> > queries.tsv
//!   search <queries.tsv> <target.fa.gz> [max_mm=5] [seg_len=101136] > segments.tsv
//!   brute  <queries.tsv> <target.fa.gz> <chrom> <start> <len> [max_mm=5]   (for validation)

use flate2::read::MultiGzDecoder;
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

const K: usize = 40;
const B: usize = 13;
const OFFS: [usize; 3] = [0, 13, 26];
const NSLOTS: usize = 1 << (2 * B);
const MASK40: u128 = (1u128 << 80) - 1;
const EVEN40: u128 = 0x5555_5555_5555_5555_5555_5555_5555_5555 & MASK40;

fn code(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        _ => 4,
    }
}

fn is_main_chrom(name: &str) -> bool {
    match name.strip_prefix("chr") {
        // numbered autosomes, plus great-ape chr2A/chr2B (human chr2 is a fusion of these)
        Some(r) => {
            let d = r.trim_end_matches(['A', 'B']);
            r == "X" || r == "Y" || (!d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()) && r.len() - d.len() <= 1)
        }
        None => false,
    }
}

/// Stream a (gzipped) FASTA, calling f(name, codes) for each main chromosome.
fn for_each_chrom(path: &str, mut f: impl FnMut(&str, Vec<u8>)) {
    let file = File::open(path).expect("open fasta");
    let rdr: Box<dyn BufRead> = if path.ends_with(".gz") {
        Box::new(BufReader::with_capacity(1 << 22, MultiGzDecoder::new(file)))
    } else {
        Box::new(BufReader::with_capacity(1 << 22, file))
    };
    let mut name: Option<String> = None;
    let mut seq: Vec<u8> = Vec::new();
    for line in rdr.split(b'\n') {
        let line = line.expect("read");
        if line.first() == Some(&b'>') {
            if let Some(n) = name.take() {
                f(&n, std::mem::take(&mut seq));
            }
            let n = String::from_utf8_lossy(&line[1..]).split_whitespace().next().unwrap_or("").to_string();
            seq.clear();
            name = if is_main_chrom(&n) { Some(n) } else { None };
        } else if name.is_some() {
            seq.extend(line.iter().filter(|&&b| b != b'\r').map(|&b| code(b)));
        }
    }
    if let Some(n) = name.take() {
        f(&n, seq);
    }
}

fn pack(codes: &[u8]) -> Option<u128> {
    let mut v = 0u128;
    for (i, &c) in codes.iter().enumerate() {
        if c > 3 {
            return None;
        }
        v |= (c as u128) << (2 * i);
    }
    Some(v)
}

fn revcomp(q: u128) -> u128 {
    let mut r = 0u128;
    for i in 0..K {
        let c = (q >> (2 * i)) & 3;
        r |= (3 - c) << (2 * (K - 1 - i));
    }
    r
}

#[inline]
fn mismatches(a: u128, b: u128) -> u32 {
    let x = a ^ b;
    ((x | (x >> 1)) & EVEN40).count_ones()
}

/// Reject simple tandem repeats (period 1-3), as BOOMSTICK did.
fn low_complexity(c: &[u8]) -> bool {
    (1..=3).any(|p| {
        let same = (0..K - p).filter(|&i| c[i] == c[i + p]).count();
        same * 10 >= (K - p) * 8
    })
}

fn sample(path: &str, step: usize) {
    let out = std::io::stdout();
    let mut w = BufWriter::new(out.lock());
    let (mut kept, mut n_skip, mut lc_skip) = (0usize, 0usize, 0usize);
    for_each_chrom(path, |name, seq| {
        let mut pos = 0;
        while pos + K <= seq.len() {
            let s = &seq[pos..pos + K];
            if s.iter().any(|&c| c > 3) {
                n_skip += 1;
            } else if low_complexity(s) {
                lc_skip += 1;
            } else {
                let txt: String = s.iter().map(|&c| b"ACGT"[c as usize] as char).collect();
                writeln!(w, "{name}\t{pos}\t{txt}").unwrap();
                kept += 1;
            }
            pos += step;
        }
    });
    eprintln!("kept {kept}, skipped {n_skip} with N, {lc_skip} low-complexity");
}

fn load_queries(path: &str) -> Vec<u128> {
    let rdr = BufReader::new(File::open(path).expect("open queries"));
    rdr.lines()
        .map(|l| {
            let l = l.unwrap();
            let s = l.rsplit('\t').next().unwrap();
            let c: Vec<u8> = s.bytes().map(code).collect();
            assert_eq!(c.len(), K);
            pack(&c).expect("query has N")
        })
        .collect()
}

/// Flat CSR index: slot (13-mer) -> list of (oriented query id << 2 | block).
/// Oriented query id = query * 2 + strand (0 = as given, 1 = reverse complement).
struct Index {
    starts: Vec<u32>,
    entries: Vec<u32>,
    oriented: Vec<u128>,
}

fn build_index(queries: &[u128]) -> Index {
    let oriented: Vec<u128> = queries.iter().flat_map(|&q| [q, revcomp(q)]).collect();
    assert!(oriented.len() < (1 << 30));
    let keys = |q: u128, blk: usize, mut f: Box<dyn FnMut(usize) + '_>| {
        let key = ((q >> (2 * OFFS[blk])) as usize) & (NSLOTS - 1);
        f(key);
        for i in 0..B {
            let orig = (key >> (2 * i)) & 3;
            for alt in 0..4 {
                if alt != orig {
                    f(key ^ ((orig ^ alt) << (2 * i)));
                }
            }
        }
    };
    let mut counts = vec![0u32; NSLOTS + 1];
    for &q in &oriented {
        for blk in 0..3 {
            keys(q, blk, Box::new(|k| counts[k + 1] += 1));
        }
    }
    for i in 0..NSLOTS {
        counts[i + 1] += counts[i];
    }
    let total = counts[NSLOTS] as usize;
    let mut fill = counts.clone();
    let mut entries = vec![0u32; total];
    for (qi, &q) in oriented.iter().enumerate() {
        for blk in 0..3 {
            let val = ((qi as u32) << 2) | blk as u32;
            keys(q, blk, Box::new(|k| {
                entries[fill[k] as usize] = val;
                fill[k] += 1;
            }));
        }
    }
    eprintln!("index: {} oriented queries, {} entries", oriented.len(), total);
    Index { starts: counts, entries, oriented }
}

/// Search one segment; return all hits as (oriented query id, start, mismatches),
/// sorted and deduplicated.
fn search_segment(seg: &[u8], idx: &Index, max_mm: u32) -> Vec<(u32, u32, u8)> {
    let n = seg.len();
    if n < K {
        return vec![];
    }
    // packed 40-mer starting at each position, and whether it contains N
    let nwin = n - K + 1;
    let mut win = vec![0u128; nwin];
    let mut win_ok = vec![false; nwin];
    let mut cur = 0u128;
    let mut last_n: isize = -1;
    for (i, &c) in seg.iter().enumerate() {
        if c > 3 {
            last_n = i as isize;
        }
        cur = (cur >> 2) | (((c & 3) as u128) << (2 * (K - 1)));
        if i + 1 >= K {
            let s = i + 1 - K;
            win[s] = cur;
            win_ok[s] = last_n < s as isize;
        }
    }
    let mut hits: Vec<(u32, u32, u8)> = Vec::new();
    let mut key = 0usize;
    last_n = -1;
    for (p, &c) in seg.iter().enumerate() {
        if c > 3 {
            last_n = p as isize;
        }
        key = (key >> 2) | (((c & 3) as usize) << (2 * (B - 1)));
        if p + 1 < B || last_n > (p + 1 - B) as isize - 1 {
            continue;
        }
        let kstart = p + 1 - B; // block starts here
        let (a, b) = (idx.starts[key] as usize, idx.starts[key + 1] as usize);
        for &e in &idx.entries[a..b] {
            let blk = (e & 3) as usize;
            let qi = (e >> 2) as usize;
            let off = OFFS[blk];
            if kstart < off {
                continue;
            }
            let s = kstart - off;
            if s >= nwin || !win_ok[s] {
                continue;
            }
            let mm = mismatches(win[s], idx.oriented[qi]);
            if mm <= max_mm {
                hits.push((qi as u32, s as u32, mm as u8));
            }
        }
    }
    hits.sort_unstable();
    hits.dedup();
    hits
}

/// Per-segment tallies.
/// any/fwd: number of distinct queries with >= 1 hit (either strand / as given).
/// greedy_*: BOOMSTICK's rule as described in the paper: queries are taken in
/// file order, each claims its first not-yet-claimed hit location, and a
/// location claimed by one query cannot count for a later one.
/// hist_*: greedy matches by number of mismatches (0..=5).
#[derive(Default)]
struct Tally {
    any: Vec<u32>,
    fwd: Vec<u32>,
    greedy_any: usize,
    greedy_fwd: usize,
    hist_any: [usize; 6],
    hist_fwd: [usize; 6],
}

fn tally(hits: &[(u32, u32, u8)]) -> Tally {
    let mut t = Tally::default();
    // hits are sorted by oriented id = q*2 + strand, then start
    let mut by_q: Vec<(u32, u32, u8, bool)> = hits.iter().map(|&(qi, s, mm)| (qi >> 1, s, mm, qi & 1 == 0)).collect();
    by_q.sort_unstable_by_key(|h| (h.0, h.1));
    t.any = by_q.iter().map(|h| h.0).collect();
    t.any.dedup();
    t.fwd = by_q.iter().filter(|h| h.3).map(|h| h.0).collect();
    t.fwd.dedup();
    for fwd_only in [false, true] {
        let mut used = std::collections::HashSet::new();
        let mut i = 0;
        while i < by_q.len() {
            let q = by_q[i].0;
            let mut j = i;
            let mut claimed = false;
            while j < by_q.len() && by_q[j].0 == q {
                let (_, s, mm, f) = by_q[j];
                if !claimed && (f || !fwd_only) && used.insert(s) {
                    claimed = true;
                    if fwd_only {
                        t.greedy_fwd += 1;
                        t.hist_fwd[mm as usize] += 1;
                    } else {
                        t.greedy_any += 1;
                        t.hist_any[mm as usize] += 1;
                    }
                }
                j += 1;
            }
            i = j;
        }
    }
    t
}

fn search(qpath: &str, tpath: &str, max_mm: u32, seg_len: usize) {
    let queries = load_queries(qpath);
    let idx = build_index(&queries);
    let out = std::io::stdout();
    let mut w = BufWriter::new(out.lock());
    writeln!(w, "chrom\tseg\tlen\tn_count\thits_any\thits_fwd\tgreedy_any\tgreedy_fwd\thist_any\thist_fwd").unwrap();
    let t0 = std::time::Instant::now();
    for_each_chrom(tpath, |name, seq| {
        let segs: Vec<&[u8]> = seq.chunks(seg_len).collect();
        let res: Vec<(usize, usize, Tally)> = segs
            .par_iter()
            .map(|s| (s.len(), s.iter().filter(|&&c| c > 3).count(), tally(&search_segment(s, &idx, max_mm))))
            .collect();
        let j = |h: &[usize; 6]| h.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",");
        for (i, (len, nc, t)) in res.into_iter().enumerate() {
            writeln!(
                w,
                "{name}\t{i}\t{len}\t{nc}\t{}\t{}\t{}\t{}\t{}\t{}",
                t.any.len(),
                t.fwd.len(),
                t.greedy_any,
                t.greedy_fwd,
                j(&t.hist_any),
                j(&t.hist_fwd)
            )
            .unwrap();
        }
        eprintln!("{name}: {} segments, {:.0}s", segs.len(), t0.elapsed().as_secs_f64());
    });
}

/// Brute force over one region, for validating `search`.
fn brute(qpath: &str, tpath: &str, chrom: &str, start: usize, len: usize, max_mm: u32) {
    let queries = load_queries(qpath);
    let mut region = None;
    for_each_chrom(tpath, |name, seq| {
        if name == chrom {
            region = Some(seq[start..(start + len).min(seq.len())].to_vec());
        }
    });
    let seg = region.expect("chrom not found");
    let idx = build_index(&queries);
    let t = tally(&search_segment(&seg, &idx, max_mm));
    let (fast_any, fast_fwd) = (t.any, t.fwd);
    let t0 = std::time::Instant::now();
    let wins: Vec<Option<u128>> = (0..=seg.len() - K).map(|s| pack(&seg[s..s + K])).collect();
    let flags: Vec<(bool, bool)> = queries
        .par_iter()
        .map(|&q| {
            let rc = revcomp(q);
            let (mut hf, mut hr) = (false, false);
            for w in wins.iter().flatten() {
                hf |= mismatches(*w, q) <= max_mm;
                hr |= mismatches(*w, rc) <= max_mm;
            }
            (hf, hr)
        })
        .collect();
    let any: Vec<u32> = (0..queries.len() as u32).filter(|&i| flags[i as usize].0 || flags[i as usize].1).collect();
    let fwd: Vec<u32> = (0..queries.len() as u32).filter(|&i| flags[i as usize].0).collect();
    eprintln!("brute force took {:.1}s", t0.elapsed().as_secs_f64());
    println!("brute: any={} fwd={}", any.len(), fwd.len());
    println!("fast:  any={} fwd={}", fast_any.len(), fast_fwd.len());
    println!("identical: {}", any == fast_any && fwd == fast_fwd);
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let arg = |i: usize, d: &str| a.get(i).cloned().unwrap_or_else(|| d.to_string());
    match a.get(1).map(String::as_str) {
        Some("sample") => sample(&a[2], arg(3, "3000").parse().unwrap()),
        Some("search") => search(&a[2], &a[3], arg(4, "5").parse().unwrap(), arg(5, "101136").parse().unwrap()),
        Some("brute") => brute(
            &a[2],
            &a[3],
            &a[4],
            a[5].parse().unwrap(),
            a[6].parse().unwrap(),
            arg(7, "5").parse().unwrap(),
        ),
        _ => eprintln!("usage: kmersweep sample|search|brute ..."),
    }
}

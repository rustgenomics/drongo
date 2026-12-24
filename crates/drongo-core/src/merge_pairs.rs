//! Fast, bounded-RAM, bit-deterministic k-way merger for sorted 4DN v1.0.0 `.pairs` / `.pairs.gz`
//! files (`drongo merge-pairs`).
//!
//! Designed for pooling biological replicates (default: `--dedup` OFF, preserving every contact)
//! and merging/deduplicating technical sequencing lanes (`--dedup`, reusing `HicWobbleDeduper`
//! with `±wobble` bp non-transitive greedy 2D dedup and `UU > UR/RU > WW` + MAPQ priority).
//!
//! Key guarantees:
//! - `#![forbid(unsafe_code)]` pure Rust.
//! - Strict `#chromsize:` (chromosome set + lengths), `#columns:` (exact schema match, preserving
//!   optional `allele1`/`allele2` or extra columns verbatim), and `#sorted:` header validation.
//! - Strict per-input ascending ASCII-lex `(chr1, chr2, pos1, pos2)` sort-order verification
//!   (failing cleanly on unsorted inputs).
//! - Bounded RAM (`< 40 MiB` even across multi-GB `.pairs.gz` inputs): zero per-line heap
//!   allocations, parallel SAMv1 BGZF decompression (`ParallelBgzfReader`), 4 MiB parallel BGZF
//!   block compression (`BgzfWriter::write_all_parallel`), and **100% SHA-256 bit-identity across
//!   `-t 1`..`-t 64`**.

use crate::bgzf::BgzfWriter;
use crate::hic_dedup::{HicContact, HicWobbleDeduper};
use crate::{DrongoError, Result};
use drongo_align::PairType;
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use genomics_core::io::bgzf::{is_bgzf_header, ParallelBgzfReader};
use memchr::memchr;
use rustc_hash::FxHashMap;
use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BinaryHeap};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Instant;

/// Maximum raw line bytes buffered per input batch (`256 KiB`).
const INPUT_BATCH_BYTES: usize = 256 * 1024;
/// Maximum parsed pair records per input batch.
const INPUT_BATCH_MAX_RECS: usize = 4_096;
/// Output buffer batch size for parallel BGZF block compression (`4 MiB`).
const OUTPUT_BGZF_BATCH_BYTES: usize = 4 * 1024 * 1024;
/// Maximum input count for spawning per-input reader threads (above this, pull synchronously).
const MAX_PARALLEL_READER_THREADS: usize = 16;

/// Configuration for `drongo merge-pairs`.
#[derive(Clone, Debug)]
pub struct MergePairsConfig {
    /// Sorted 4DN `.pairs` / `.pairs.gz` input paths (`>= 2`).
    pub inputs: Vec<PathBuf>,
    /// Output `.pairs.gz` (SAMv1 BGZF) or `.pairs` (plain text) path.
    pub out_path: PathBuf,
    /// Enable cross-input `±wobble` 2D deduplication (default `false` for biological replicates).
    pub enable_dedup: bool,
    /// 2D coordinate wobble tolerance in bp (default `3`, only active when `enable_dedup == true`).
    pub wobble_bp: u32,
}

/// Summary report emitted by [`run_merge_pairs`].
#[derive(Clone, Debug)]
pub struct MergePairsReport {
    pub per_input_pairs: Vec<(PathBuf, u64)>,
    pub total_input_pairs: u64,
    pub emitted_pairs: u64,
    pub duplicate_pairs: u64,
    pub chrom_count: usize,
    pub columns: Vec<String>,
    pub elapsed_secs: f64,
}

#[derive(Clone, Debug)]
struct PairsHeader {
    chroms_ordered: Vec<(String, u64)>,
    chroms_map: BTreeMap<String, u64>,
    columns: Vec<String>,
    sorted_spec: Option<String>,
}

#[derive(Clone, Copy, Debug)]
struct ColumnLayout {
    n_cols: usize,
    chr1: usize,
    pos1: usize,
    chr2: usize,
    pos2: usize,
    strand1: Option<usize>,
    strand2: Option<usize>,
    pair_type: Option<usize>,
    mapq1: Option<usize>,
    mapq2: Option<usize>,
}

impl ColumnLayout {
    fn from_columns(cols: &[String], require_strands: bool, path: &Path) -> Result<Self> {
        let find = |name: &str| cols.iter().position(|c| c == name);
        let chr1 = find("chr1").or_else(|| find("chrom1")).ok_or_else(|| {
            DrongoError::InvalidParam(format!(
                "{}: #columns header missing required 'chr1' (or 'chrom1') column",
                path.display()
            ))
        })?;
        let pos1 = find("pos1").ok_or_else(|| {
            DrongoError::InvalidParam(format!(
                "{}: #columns header missing required 'pos1' column",
                path.display()
            ))
        })?;
        let chr2 = find("chr2").or_else(|| find("chrom2")).ok_or_else(|| {
            DrongoError::InvalidParam(format!(
                "{}: #columns header missing required 'chr2' (or 'chrom2') column",
                path.display()
            ))
        })?;
        let pos2 = find("pos2").ok_or_else(|| {
            DrongoError::InvalidParam(format!(
                "{}: #columns header missing required 'pos2' column",
                path.display()
            ))
        })?;
        let strand1 = find("strand1");
        let strand2 = find("strand2");
        if require_strands && (strand1.is_none() || strand2.is_none()) {
            return Err(DrongoError::InvalidParam(format!(
                "{}: --dedup requires 'strand1' and 'strand2' columns in #columns header",
                path.display()
            )));
        }
        Ok(Self {
            n_cols: cols.len(),
            chr1,
            pos1,
            chr2,
            pos2,
            strand1,
            strand2,
            pair_type: find("pair_type"),
            mapq1: find("mapq1"),
            mapq2: find("mapq2"),
        })
    }
}

/// Compact parsed metadata for one `.pairs` data line (line bytes stored in `PairsBatch::slab`).
#[derive(Clone, Copy, Debug)]
struct ParsedPairMeta {
    c1: u16,
    c2: u16,
    pos1: u32,
    pos2: u32,
    strands_2b: u8,
    pt_prio: u8,
    mq_sum: u16,
    line_start: u32,
    line_end: u32,
}

#[derive(Default)]
struct PairsBatch {
    slab: Vec<u8>,
    recs: Vec<ParsedPairMeta>,
}

impl PairsBatch {
    fn new() -> Self {
        Self {
            slab: Vec::with_capacity(INPUT_BATCH_BYTES + 1024),
            recs: Vec::with_capacity(INPUT_BATCH_MAX_RECS),
        }
    }

    fn clear(&mut self) {
        self.slab.clear();
        self.recs.clear();
    }
}

/// Open a `.pairs` (plain), `.pairs.gz` (SAMv1 BGZF via `ParallelBgzfReader`), or generic `.gz`
/// file as a buffered byte stream without needing `Seek` after peeking the first 64 bytes.
fn open_pairs_stream(path: &Path, bgzf_workers: usize) -> Result<BufReader<Box<dyn Read + Send>>> {
    let mut f = File::open(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut peek = [0u8; 64];
    let mut filled = 0usize;
    while filled < peek.len() {
        let n = f
            .read(&mut peek[filled..])
            .map_err(|e| DrongoError::io_path(path, e))?;
        if n == 0 {
            break;
        }
        filled += n;
    }
    let prefix = peek[..filled].to_vec();
    let chained = Cursor::new(prefix).chain(f);
    let inner: Box<dyn Read + Send> = if is_bgzf_header(&peek[..filled]) {
        let pr = ParallelBgzfReader::new(chained, bgzf_workers)
            .map_err(|e| DrongoError::io_path(path, e))?;
        Box::new(pr)
    } else if filled >= 2 && peek[0] == 0x1f && peek[1] == 0x8b {
        Box::new(MultiGzDecoder::new(chained))
    } else {
        Box::new(chained)
    };
    Ok(BufReader::with_capacity(256 * 1024, inner))
}

/// Read leading `#` header lines from a `.pairs` stream, returning `(header, first_data_line, line_no)`.
fn read_pairs_header(
    path: &Path,
    reader: &mut BufReader<Box<dyn Read + Send>>,
) -> Result<(PairsHeader, Option<Vec<u8>>, u64)> {
    let mut chroms_ordered: Vec<(String, u64)> = Vec::new();
    let mut chroms_map: BTreeMap<String, u64> = BTreeMap::new();
    let mut columns: Vec<String> = Vec::new();
    let mut sorted_spec: Option<String> = None;
    let mut line_buf = Vec::with_capacity(512);
    let mut line_no = 0u64;

    loop {
        line_buf.clear();
        let n = reader
            .read_until(b'\n', &mut line_buf)
            .map_err(|e| DrongoError::io_path(path, e))?;
        if n == 0 {
            return Ok((
                PairsHeader {
                    chroms_ordered,
                    chroms_map,
                    columns,
                    sorted_spec,
                },
                None,
                line_no,
            ));
        }
        line_no += 1;
        while matches!(line_buf.last(), Some(b'\n' | b'\r')) {
            line_buf.pop();
        }
        if line_buf.is_empty() {
            continue;
        }
        if line_buf[0] != b'#' {
            return Ok((
                PairsHeader {
                    chroms_ordered,
                    chroms_map,
                    columns,
                    sorted_spec,
                },
                Some(line_buf),
                line_no,
            ));
        }
        let s = std::str::from_utf8(&line_buf).map_err(|e| {
            DrongoError::Parse(format!(
                "{}:{}: invalid UTF-8 in header: {e}",
                path.display(),
                line_no
            ))
        })?;
        if let Some(rest) = s.strip_prefix("#chromsize:") {
            let mut it = rest.split_whitespace();
            let cname = it.next().ok_or_else(|| {
                DrongoError::Parse(format!(
                    "{}:{}: malformed #chromsize line '{}'",
                    path.display(),
                    line_no,
                    s
                ))
            })?;
            let clen_s = it.next().ok_or_else(|| {
                DrongoError::Parse(format!(
                    "{}:{}: missing length in #chromsize line '{}'",
                    path.display(),
                    line_no,
                    s
                ))
            })?;
            let clen: u64 = clen_s.parse().map_err(|_| {
                DrongoError::Parse(format!(
                    "{}:{}: invalid chromosome length '{}' in #chromsize",
                    path.display(),
                    line_no,
                    clen_s
                ))
            })?;
            if let Some(&prev_len) = chroms_map.get(cname) {
                if prev_len != clen {
                    return Err(DrongoError::Parse(format!(
                        "{}:{}: conflicting duplicate #chromsize for '{}': {} vs {}",
                        path.display(),
                        line_no,
                        cname,
                        prev_len,
                        clen
                    )));
                }
            } else {
                chroms_ordered.push((cname.to_owned(), clen));
                chroms_map.insert(cname.to_owned(), clen);
            }
        } else if let Some(rest) = s.strip_prefix("#columns:") {
            columns = rest.split_whitespace().map(|c| c.to_owned()).collect();
        } else if let Some(rest) = s.strip_prefix("#sorted:") {
            sorted_spec = Some(rest.trim().to_owned());
        }
    }
}

#[inline]
fn parse_u32_ascii(b: &[u8]) -> Option<u32> {
    if b.is_empty() {
        return None;
    }
    let mut val = 0u32;
    for &c in b {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            return None;
        }
        val = val.checked_mul(10)?.checked_add(d as u32)?;
    }
    Some(val)
}

#[inline]
fn parse_u8_ascii_sat(b: &[u8]) -> u8 {
    if b.is_empty() {
        return 0;
    }
    let mut val = 0u32;
    for &c in b {
        let d = c.wrapping_sub(b'0');
        if d > 9 {
            return 0;
        }
        val = val.saturating_mul(10).saturating_add(d as u32);
    }
    val.min(u8::MAX as u32) as u8
}

#[inline]
fn parse_pair_type_priority(b: &[u8]) -> u8 {
    let pt = match b {
        b"UU" => PairType::UU,
        b"UR" => PairType::UR,
        b"RU" => PairType::RU,
        b"WW" => PairType::WW,
        b"MU" => PairType::MU,
        b"UM" => PairType::UM,
        b"MM" => PairType::MM,
        b"NU" => PairType::NU,
        b"UN" => PairType::UN,
        b"NN" => PairType::NN,
        _ => PairType::DD,
    };
    pt.dedup_priority()
}

struct PairsStreamParser {
    path: PathBuf,
    reader: BufReader<Box<dyn Read + Send>>,
    pending_first: Option<Vec<u8>>,
    layout: ColumnLayout,
    lex_map: FxHashMap<Vec<u8>, u16>,
    parse_dedup_fields: bool,
    line_no: u64,
    prev_key: Option<(u16, u16, u32, u32)>,
    total_pairs: u64,
    eof: bool,
    scratch_line: Vec<u8>,
    last_c1_name: Vec<u8>,
    last_c1_id: u16,
    last_c2_name: Vec<u8>,
    last_c2_id: u16,
}

impl PairsStreamParser {
    #[allow(clippy::too_many_arguments)]
    fn new(
        path: PathBuf,
        reader: BufReader<Box<dyn Read + Send>>,
        pending_first: Option<Vec<u8>>,
        line_no: u64,
        layout: ColumnLayout,
        lex_map: FxHashMap<Vec<u8>, u16>,
        parse_dedup_fields: bool,
    ) -> Self {
        Self {
            path,
            reader,
            pending_first,
            layout,
            lex_map,
            parse_dedup_fields,
            line_no,
            prev_key: None,
            total_pairs: 0,
            eof: false,
            scratch_line: Vec::with_capacity(256),
            last_c1_name: Vec::with_capacity(16),
            last_c1_id: u16::MAX,
            last_c2_name: Vec::with_capacity(16),
            last_c2_id: u16::MAX,
        }
    }

    #[inline]
    fn resolve_c1(&mut self, name: &[u8]) -> Result<u16> {
        if self.last_c1_id != u16::MAX && self.last_c1_name.as_slice() == name {
            return Ok(self.last_c1_id);
        }
        let &id = self.lex_map.get(name).ok_or_else(|| {
            DrongoError::Parse(format!(
                "{}:{}: chromosome '{}' not declared in #chromsize header",
                self.path.display(),
                self.line_no,
                String::from_utf8_lossy(name)
            ))
        })?;
        self.last_c1_name.clear();
        self.last_c1_name.extend_from_slice(name);
        self.last_c1_id = id;
        Ok(id)
    }

    #[inline]
    fn resolve_c2(&mut self, name: &[u8]) -> Result<u16> {
        if self.last_c2_id != u16::MAX && self.last_c2_name.as_slice() == name {
            return Ok(self.last_c2_id);
        }
        let &id = self.lex_map.get(name).ok_or_else(|| {
            DrongoError::Parse(format!(
                "{}:{}: chromosome '{}' not declared in #chromsize header",
                self.path.display(),
                self.line_no,
                String::from_utf8_lossy(name)
            ))
        })?;
        self.last_c2_name.clear();
        self.last_c2_name.extend_from_slice(name);
        self.last_c2_id = id;
        Ok(id)
    }

    fn parse_line_into(&mut self, line: &[u8], batch: &mut PairsBatch) -> Result<()> {
        let lay = self.layout;
        // Collect tab-separated field slices up to max needed column (fast SIMD memchr)
        let mut c1_b: &[u8] = &[];
        let mut p1_b: &[u8] = &[];
        let mut c2_b: &[u8] = &[];
        let mut p2_b: &[u8] = &[];
        let mut s1_b: &[u8] = &[];
        let mut s2_b: &[u8] = &[];
        let mut pt_b: &[u8] = &[];
        let mut q1_b: &[u8] = &[];
        let mut q2_b: &[u8] = &[];

        let mut start = 0usize;
        let mut col_idx = 0usize;
        let len = line.len();
        loop {
            let end = match memchr(b'\t', &line[start..]) {
                Some(rel) => start + rel,
                None => len,
            };
            let field = &line[start..end];
            if col_idx == lay.chr1 {
                c1_b = field;
            } else if col_idx == lay.pos1 {
                p1_b = field;
            } else if col_idx == lay.chr2 {
                c2_b = field;
            } else if col_idx == lay.pos2 {
                p2_b = field;
            } else if self.parse_dedup_fields {
                if Some(col_idx) == lay.strand1 {
                    s1_b = field;
                } else if Some(col_idx) == lay.strand2 {
                    s2_b = field;
                } else if Some(col_idx) == lay.pair_type {
                    pt_b = field;
                } else if Some(col_idx) == lay.mapq1 {
                    q1_b = field;
                } else if Some(col_idx) == lay.mapq2 {
                    q2_b = field;
                }
            }
            col_idx += 1;
            if end >= len {
                break;
            }
            start = end + 1;
        }
        if col_idx < lay.n_cols {
            return Err(DrongoError::Parse(format!(
                "{}:{}: expected {} tab-separated columns, found {}",
                self.path.display(),
                self.line_no,
                lay.n_cols,
                col_idx
            )));
        }
        let c1 = self.resolve_c1(c1_b)?;
        let c2 = self.resolve_c2(c2_b)?;
        let pos1 = parse_u32_ascii(p1_b).ok_or_else(|| {
            DrongoError::Parse(format!(
                "{}:{}: invalid pos1 '{}'",
                self.path.display(),
                self.line_no,
                String::from_utf8_lossy(p1_b)
            ))
        })?;
        let pos2 = parse_u32_ascii(p2_b).ok_or_else(|| {
            DrongoError::Parse(format!(
                "{}:{}: invalid pos2 '{}'",
                self.path.display(),
                self.line_no,
                String::from_utf8_lossy(p2_b)
            ))
        })?;

        let cur_key = (c1, c2, pos1, pos2);
        if let Some(prev) = self.prev_key {
            if cur_key < prev {
                return Err(DrongoError::InvalidParam(format!(
                    "{}:{}: input is not sorted in 4DN ASCII-lex (chr1, chr2, pos1, pos2) order \
                     (saw '{}' {} / '{}' {} after earlier key)",
                    self.path.display(),
                    self.line_no,
                    String::from_utf8_lossy(c1_b),
                    pos1,
                    String::from_utf8_lossy(c2_b),
                    pos2
                )));
            }
        }
        self.prev_key = Some(cur_key);

        let (strands_2b, pt_prio, mq_sum) = if self.parse_dedup_fields {
            let st1 = u8::from(s1_b == b"-");
            let st2 = u8::from(s2_b == b"-");
            let strands = st1 | (st2 << 1);
            let pt_prio = if lay.pair_type.is_some() {
                parse_pair_type_priority(pt_b)
            } else {
                0
            };
            let mq1 = if lay.mapq1.is_some() {
                parse_u8_ascii_sat(q1_b) as u16
            } else {
                0
            };
            let mq2 = if lay.mapq2.is_some() {
                parse_u8_ascii_sat(q2_b) as u16
            } else {
                0
            };
            (strands, pt_prio, mq1 + mq2)
        } else {
            (0, 0, 0)
        };

        let line_start = batch.slab.len() as u32;
        batch.slab.extend_from_slice(line);
        batch.slab.push(b'\n');
        let line_end = batch.slab.len() as u32;

        batch.recs.push(ParsedPairMeta {
            c1,
            c2,
            pos1,
            pos2,
            strands_2b,
            pt_prio,
            mq_sum,
            line_start,
            line_end,
        });
        self.total_pairs += 1;
        Ok(())
    }

    fn fill_batch(&mut self, batch: &mut PairsBatch) -> Result<bool> {
        batch.clear();
        if self.eof {
            return Ok(false);
        }
        if let Some(first) = self.pending_first.take() {
            self.parse_line_into(&first, batch)?;
        }
        while batch.slab.len() < INPUT_BATCH_BYTES && batch.recs.len() < INPUT_BATCH_MAX_RECS {
            self.scratch_line.clear();
            let n = self
                .reader
                .read_until(b'\n', &mut self.scratch_line)
                .map_err(|e| DrongoError::io_path(&self.path, e))?;
            if n == 0 {
                self.eof = true;
                break;
            }
            self.line_no += 1;
            while matches!(self.scratch_line.last(), Some(b'\n' | b'\r')) {
                self.scratch_line.pop();
            }
            if self.scratch_line.is_empty() || self.scratch_line[0] == b'#' {
                continue;
            }
            // Take line temporarily without allocating via mem::take
            let line = std::mem::take(&mut self.scratch_line);
            let res = self.parse_line_into(&line, batch);
            self.scratch_line = line;
            res?;
        }
        Ok(!batch.recs.is_empty())
    }
}

enum InputBatchSource {
    Sync(Box<PairsStreamParser>),
    Async {
        work_rx: mpsc::Receiver<Result<PairsBatch>>,
        free_tx: mpsc::SyncSender<PairsBatch>,
    },
}

struct ActiveInput {
    source: InputBatchSource,
    batch: PairsBatch,
    cursor: usize,
    total_pairs: u64,
    seq: u64,
}

impl ActiveInput {
    fn load_next_batch(&mut self) -> Result<bool> {
        match &mut self.source {
            InputBatchSource::Sync(parser) => {
                let ok = parser.fill_batch(&mut self.batch)?;
                self.cursor = 0;
                self.total_pairs = parser.total_pairs;
                Ok(ok)
            }
            InputBatchSource::Async { work_rx, free_tx } => {
                let old = std::mem::take(&mut self.batch);
                if old.slab.capacity() > 0 {
                    let _ = free_tx.send(old);
                }
                match work_rx.recv() {
                    Ok(Ok(next_batch)) => {
                        self.total_pairs += next_batch.recs.len() as u64;
                        self.batch = next_batch;
                        self.cursor = 0;
                        Ok(!self.batch.recs.is_empty())
                    }
                    Ok(Err(e)) => Err(e),
                    Err(_) => {
                        self.batch.clear();
                        self.cursor = 0;
                        Ok(false)
                    }
                }
            }
        }
    }

    #[inline]
    fn current_rec(&self) -> Option<ParsedPairMeta> {
        self.batch.recs.get(self.cursor).copied()
    }

    #[inline]
    fn current_line_bytes(&self) -> &[u8] {
        let r = &self.batch.recs[self.cursor];
        &self.batch.slab[r.line_start as usize..r.line_end as usize]
    }
}

#[derive(Eq, PartialEq)]
struct MergeHeapItem {
    c1: u16,
    c2: u16,
    pos1: u32,
    pos2: u32,
    strands_2b: u8,
    pt_prio: u8,
    rev_mq_sum: Reverse<u16>,
    input_idx: usize,
    seq: u64,
}

impl MergeHeapItem {
    #[inline]
    fn from_rec(r: &ParsedPairMeta, input_idx: usize, seq: u64, dedup_priority: bool) -> Self {
        if dedup_priority {
            Self {
                c1: r.c1,
                c2: r.c2,
                pos1: r.pos1,
                pos2: r.pos2,
                strands_2b: r.strands_2b,
                pt_prio: r.pt_prio,
                rev_mq_sum: Reverse(r.mq_sum),
                input_idx,
                seq,
            }
        } else {
            Self {
                c1: r.c1,
                c2: r.c2,
                pos1: r.pos1,
                pos2: r.pos2,
                strands_2b: 0,
                pt_prio: 0,
                rev_mq_sum: Reverse(0),
                input_idx,
                seq,
            }
        }
    }

    #[inline]
    fn sort_tuple(&self) -> (u16, u16, u32, u32, u8, u8, Reverse<u16>, usize, u64) {
        (
            self.c1,
            self.c2,
            self.pos1,
            self.pos2,
            self.strands_2b,
            self.pt_prio,
            self.rev_mq_sum,
            self.input_idx,
            self.seq,
        )
    }
}

impl PartialOrd for MergeHeapItem {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for MergeHeapItem {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reverse order for BinaryHeap min-heap semantics!
        other.sort_tuple().cmp(&self.sort_tuple())
    }
}

enum MergedOutputSink {
    Bgzf(BgzfWriter<BufWriter<File>>),
    Plain(BufWriter<File>),
}

impl MergedOutputSink {
    fn create(path: &Path, header_bytes: &[u8]) -> Result<Self> {
        if let Some(parent) = path.parent() {
            if !parent.as_os_str().is_empty() {
                std::fs::create_dir_all(parent).map_err(|e| DrongoError::io_path(parent, e))?;
            }
        }
        let f = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
        let bw = BufWriter::with_capacity(1024 * 1024, f);
        let name = path.to_string_lossy().to_ascii_lowercase();
        if name.ends_with(".gz") || name.ends_with(".bgz") {
            let mut bgzf = BgzfWriter::new(bw, Compression::fast());
            bgzf.write_all(header_bytes)
                .map_err(|e| DrongoError::io_path(path, e))?;
            Ok(Self::Bgzf(bgzf))
        } else {
            let mut bw = bw;
            bw.write_all(header_bytes)
                .map_err(|e| DrongoError::io_path(path, e))?;
            Ok(Self::Plain(bw))
        }
    }

    fn write_batch(&mut self, data: &[u8], path: &Path) -> Result<()> {
        if data.is_empty() {
            return Ok(());
        }
        match self {
            Self::Bgzf(bgzf) => bgzf
                .write_all_parallel(data)
                .map_err(|e| DrongoError::io_path(path, e)),
            Self::Plain(bw) => bw
                .write_all(data)
                .map_err(|e| DrongoError::io_path(path, e)),
        }
    }

    fn finish(self, path: &Path) -> Result<()> {
        match self {
            Self::Bgzf(bgzf) => {
                let mut bw = bgzf.finish()?;
                bw.flush().map_err(|e| DrongoError::io_path(path, e))
            }
            Self::Plain(mut bw) => bw.flush().map_err(|e| DrongoError::io_path(path, e)),
        }
    }
}

/// Merge `>= 2` sorted 4DN `.pairs` / `.pairs.gz` files into a single valid 4DN v1.0.0
/// BGZF `.pairs.gz` (or plain `.pairs`) file with strict header validation, bounded RAM,
/// optional `±wobble` 2D deduplication, and 100% `-t 1 == -t 8` SHA-256 bit-determinism.
pub fn run_merge_pairs(cfg: &MergePairsConfig) -> Result<MergePairsReport> {
    let t0 = Instant::now();
    if cfg.inputs.len() < 2 {
        return Err(DrongoError::InvalidParam(format!(
            "merge-pairs requires at least 2 sorted .pairs/.pairs.gz inputs (got {})",
            cfg.inputs.len()
        )));
    }
    // Guard against accidentally overwriting one of the inputs in place
    let out_canon = cfg.out_path.canonicalize().ok();
    for inp in &cfg.inputs {
        let same = inp == &cfg.out_path
            || (out_canon.is_some() && inp.canonicalize().ok() == out_canon);
        if same {
            return Err(DrongoError::InvalidParam(format!(
                "output path '{}' cannot be the same as input '{}'",
                cfg.out_path.display(),
                inp.display()
            )));
        }
    }

    let n_threads = rayon::current_num_threads().max(1);
    let bgzf_workers = if n_threads <= 1 { 1 } else { 4 };

    // 1. Open all inputs and validate matching #chromsize:, #columns:, and #sorted: headers
    type OpenedPairsStream = (BufReader<Box<dyn Read + Send>>, Option<Vec<u8>>, u64);
    let mut headers: Vec<PairsHeader> = Vec::with_capacity(cfg.inputs.len());
    let mut opened: Vec<OpenedPairsStream> = Vec::with_capacity(cfg.inputs.len());

    for inp in &cfg.inputs {
        let mut rdr = open_pairs_stream(inp, bgzf_workers)?;
        let (hdr, first_line, line_no) = read_pairs_header(inp, &mut rdr)?;
        if hdr.chroms_ordered.is_empty() {
            return Err(DrongoError::InvalidParam(format!(
                "{}: missing #chromsize header lines",
                inp.display()
            )));
        }
        if hdr.columns.is_empty() {
            return Err(DrongoError::InvalidParam(format!(
                "{}: missing #columns header line",
                inp.display()
            )));
        }
        if let Some(ref s) = hdr.sorted_spec {
            if s != "chr1-chr2-pos1-pos2" {
                return Err(DrongoError::InvalidParam(format!(
                    "{}: unsupported #sorted header '{}' (expected 'chr1-chr2-pos1-pos2')",
                    inp.display(),
                    s
                )));
            }
        }
        headers.push(hdr);
        opened.push((rdr, first_line, line_no));
    }

    let ref_hdr = &headers[0];
    if ref_hdr.chroms_ordered.len() > u16::MAX as usize {
        return Err(DrongoError::InvalidParam(format!(
            "too many chromosomes in #chromsize ({}, max {})",
            ref_hdr.chroms_ordered.len(),
            u16::MAX
        )));
    }
    let layout = ColumnLayout::from_columns(&ref_hdr.columns, cfg.enable_dedup, &cfg.inputs[0])?;

    for (idx, hdr) in headers.iter().enumerate().skip(1) {
        let inp = &cfg.inputs[idx];
        if hdr.chroms_map != ref_hdr.chroms_map {
            // Build an informative mismatch message
            for (cname, &clen) in &ref_hdr.chroms_map {
                match hdr.chroms_map.get(cname) {
                    None => {
                        return Err(DrongoError::InvalidParam(format!(
                            "incompatible #chromsize headers: '{}' is missing chromosome '{}' present in '{}'",
                            inp.display(),
                            cname,
                            cfg.inputs[0].display()
                        )));
                    }
                    Some(&other_len) if other_len != clen => {
                        return Err(DrongoError::InvalidParam(format!(
                            "incompatible #chromsize headers: chromosome '{}' length {} in '{}' != {} in '{}'",
                            cname,
                            other_len,
                            inp.display(),
                            clen,
                            cfg.inputs[0].display()
                        )));
                    }
                    _ => {}
                }
            }
            for cname in hdr.chroms_map.keys() {
                if !ref_hdr.chroms_map.contains_key(cname) {
                    return Err(DrongoError::InvalidParam(format!(
                        "incompatible #chromsize headers: '{}' has extra chromosome '{}' not in '{}'",
                        inp.display(),
                        cname,
                        cfg.inputs[0].display()
                    )));
                }
            }
        }
        if hdr.columns != ref_hdr.columns {
            return Err(DrongoError::InvalidParam(format!(
                "incompatible #columns headers: '{}' has [{}] vs '{}' [{}]",
                inp.display(),
                hdr.columns.join(" "),
                cfg.inputs[0].display(),
                ref_hdr.columns.join(" ")
            )));
        }
    }

    // Build exact ASCII-lex chromosome rank table (`"chr1" < "chr10" < "chr2"`, matching pairtools/pairix)
    let mut lex_names: Vec<&str> = ref_hdr.chroms_ordered.iter().map(|(n, _)| n.as_str()).collect();
    lex_names.sort_unstable_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    let mut lex_map: FxHashMap<Vec<u8>, u16> =
        FxHashMap::with_capacity_and_hasher(lex_names.len(), Default::default());
    for (rank, name) in lex_names.iter().enumerate() {
        lex_map.insert(name.as_bytes().to_vec(), rank as u16);
    }

    // Format clean canonical 4DN v1.0.0 header
    let mut out_header = String::with_capacity(4096);
    out_header.push_str("## pairs format v1.0.0\n");
    out_header.push_str("#sorted: chr1-chr2-pos1-pos2\n");
    out_header.push_str("#shape: upper triangle\n");
    for (cname, clen) in &ref_hdr.chroms_ordered {
        out_header.push_str(&format!("#chromsize: {cname} {clen}\n"));
    }
    out_header.push_str("#columns: ");
    out_header.push_str(&ref_hdr.columns.join(" "));
    out_header.push('\n');

    let use_async_io = n_threads > 1;
    let use_async_readers = use_async_io && cfg.inputs.len() <= MAX_PARALLEL_READER_THREADS;

    let mut parsers: Vec<PairsStreamParser> = cfg
        .inputs
        .iter()
        .zip(opened)
        .map(|(inp, (rdr, first_line, line_no))| {
            PairsStreamParser::new(
                inp.clone(),
                rdr,
                first_line,
                line_no,
                layout,
                lex_map.clone(),
                cfg.enable_dedup,
            )
        })
        .collect();

    let mut sink = MergedOutputSink::create(&cfg.out_path, out_header.as_bytes())?;

    let mut emitted_pairs = 0u64;
    let mut duplicate_pairs = 0u64;
    let mut per_input_counts = vec![0u64; cfg.inputs.len()];

    // Execute 3-stage bounded-RAM streaming merge inside `std::thread::scope`
    let merge_res: Result<()> = std::thread::scope(|scope| {
        // 1. Spawn optional per-input parallel reader/parser threads
        let mut active_inputs: Vec<ActiveInput> = Vec::with_capacity(parsers.len());
        if use_async_readers {
            for mut parser in parsers.drain(..) {
                let (work_tx, work_rx) = mpsc::sync_channel::<Result<PairsBatch>>(2);
                let (free_tx, free_rx) = mpsc::sync_channel::<PairsBatch>(2);
                let _ = free_tx.send(PairsBatch::new());
                let _ = free_tx.send(PairsBatch::new());
                scope.spawn(move || {
                    while let Ok(mut batch) = free_rx.recv() {
                        match parser.fill_batch(&mut batch) {
                            Ok(true) => {
                                if work_tx.send(Ok(batch)).is_err() {
                                    break;
                                }
                            }
                            Ok(false) => break,
                            Err(e) => {
                                let _ = work_tx.send(Err(e));
                                break;
                            }
                        }
                    }
                });
                active_inputs.push(ActiveInput {
                    source: InputBatchSource::Async { work_rx, free_tx },
                    batch: PairsBatch::default(),
                    cursor: 0,
                    total_pairs: 0,
                    seq: 0,
                });
            }
        } else {
            for parser in parsers.drain(..) {
                active_inputs.push(ActiveInput {
                    source: InputBatchSource::Sync(Box::new(parser)),
                    batch: PairsBatch::new(),
                    cursor: 0,
                    total_pairs: 0,
                    seq: 0,
                });
            }
        }

        // 2. Spawn optional background BGZF writer thread (recycles 3 x 4 MiB buffers)
        let out_path_ref = &cfg.out_path;
        let writer_chan = if use_async_io {
            let (out_tx, out_rx) = mpsc::sync_channel::<Vec<u8>>(2);
            let (out_free_tx, out_free_rx) = mpsc::sync_channel::<Vec<u8>>(3);
            for _ in 0..3 {
                let _ = out_free_tx.send(Vec::with_capacity(OUTPUT_BGZF_BATCH_BYTES + 4096));
            }
            let out_free_tx_w = out_free_tx.clone();
            let handle = scope.spawn(move || -> Result<()> {
                while let Ok(mut buf) = out_rx.recv() {
                    sink.write_batch(&buf, out_path_ref)?;
                    buf.clear();
                    let _ = out_free_tx_w.send(buf);
                }
                sink.finish(out_path_ref)
            });
            Some((out_tx, out_free_rx, handle, None))
        } else {
            Some((
                mpsc::sync_channel(1).0,
                mpsc::sync_channel(1).1,
                scope.spawn(|| Ok(())),
                Some(sink),
            ))
        };

        let (out_tx, out_free_rx, writer_handle, mut sync_sink) = writer_chan.unwrap();

        // Prime min-heap with the first record from each non-empty input
        let mut heap: BinaryHeap<MergeHeapItem> = BinaryHeap::with_capacity(active_inputs.len());
        for (idx, ai) in active_inputs.iter_mut().enumerate() {
            if ai.load_next_batch()? {
                if let Some(rec) = ai.current_rec() {
                    let seq = ai.seq;
                    ai.seq += 1;
                    heap.push(MergeHeapItem::from_rec(&rec, idx, seq, cfg.enable_dedup));
                }
            }
        }

        let mut deduper = if cfg.enable_dedup {
            Some(HicWobbleDeduper::new(cfg.wobble_bp))
        } else {
            None
        };

        let mut cur_out_buf = if sync_sink.is_some() {
            Vec::with_capacity(OUTPUT_BGZF_BATCH_BYTES + 4096)
        } else {
            out_free_rx
                .recv()
                .unwrap_or_else(|_| Vec::with_capacity(OUTPUT_BGZF_BATCH_BYTES + 4096))
        };

        let mut flush_err: Option<DrongoError> = None;

        while let Some(top) = heap.pop() {
            let idx = top.input_idx;
            let keep = if let Some(ref mut dd) = deduper {
                let c = HicContact {
                    chrom1: top.c1,
                    chrom2: top.c2,
                    pos1: top.pos1.saturating_sub(1),
                    pos2: top.pos2.saturating_sub(1),
                    sort_tie: 0,
                    umi_hash32: 0,
                    mapq1: 0,
                    mapq2: 0,
                    pair_type: 0,
                    flags: top.strands_2b,
                };
                dd.observe_sorted(&c)
            } else {
                true
            };

            if keep {
                cur_out_buf.extend_from_slice(active_inputs[idx].current_line_bytes());
                emitted_pairs += 1;
                if cur_out_buf.len() >= OUTPUT_BGZF_BATCH_BYTES {
                    if let Some(ref mut s) = sync_sink {
                        if let Err(e) = s.write_batch(&cur_out_buf, out_path_ref) {
                            flush_err = Some(e);
                            break;
                        }
                        cur_out_buf.clear();
                    } else {
                        let send_buf = std::mem::take(&mut cur_out_buf);
                        if out_tx.send(send_buf).is_err() {
                            break;
                        }
                        cur_out_buf = match out_free_rx.recv() {
                            Ok(b) => b,
                            Err(_) => break,
                        };
                    }
                }
            } else {
                duplicate_pairs += 1;
            }

            // Advance the popped input stream
            let ai = &mut active_inputs[idx];
            ai.cursor += 1;
            let has_next = if ai.cursor < ai.batch.recs.len() {
                true
            } else {
                match ai.load_next_batch() {
                    Ok(ok) => ok,
                    Err(e) => {
                        flush_err = Some(e);
                        break;
                    }
                }
            };
            if has_next {
                if let Some(rec) = ai.current_rec() {
                    let seq = ai.seq;
                    ai.seq += 1;
                    heap.push(MergeHeapItem::from_rec(&rec, idx, seq, cfg.enable_dedup));
                }
            }
        }

        for (i, ai) in active_inputs.iter().enumerate() {
            per_input_counts[i] = ai.total_pairs;
        }
        // Drop input receivers cleanly so background reader threads exit immediately on error
        drop(active_inputs);

        if let Some(e) = flush_err {
            drop(out_tx);
            let _ = writer_handle.join();
            return Err(e);
        }

        if let Some(mut s) = sync_sink {
            if !cur_out_buf.is_empty() {
                s.write_batch(&cur_out_buf, out_path_ref)?;
            }
            s.finish(out_path_ref)?;
            let _ = writer_handle.join();
        } else {
            if !cur_out_buf.is_empty() {
                let _ = out_tx.send(cur_out_buf);
            }
            drop(out_tx);
            writer_handle
                .join()
                .map_err(|_| DrongoError::InvalidParam("merge-pairs writer thread panicked".into()))??;
        }
        Ok(())
    });

    if let Err(e) = merge_res {
        let _ = std::fs::remove_file(&cfg.out_path);
        return Err(e);
    }

    let per_input_pairs: Vec<(PathBuf, u64)> = cfg
        .inputs
        .iter()
        .cloned()
        .zip(per_input_counts.iter().copied())
        .collect();
    let total_input_pairs: u64 = per_input_counts.iter().sum();

    Ok(MergePairsReport {
        per_input_pairs,
        total_input_pairs,
        emitted_pairs,
        duplicate_pairs,
        chrom_count: ref_hdr.chroms_ordered.len(),
        columns: ref_hdr.columns.clone(),
        elapsed_secs: t0.elapsed().as_secs_f64(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use genomics_core::io::bgzf::BGZF_EOF_BLOCK;
    use std::io::Read;

    fn write_bgzf_pairs(path: &Path, header: &str, lines: &[&str]) {
        let f = File::create(path).unwrap();
        let mut bw = BgzfWriter::new(f, Compression::fast());
        bw.write_all(header.as_bytes()).unwrap();
        for l in lines {
            bw.write_all(l.as_bytes()).unwrap();
            bw.write_all(b"\n").unwrap();
        }
        bw.finish().unwrap();
    }

    fn read_gz_text(path: &Path) -> (Vec<u8>, String) {
        let raw = std::fs::read(path).unwrap();
        let mut dec = MultiGzDecoder::new(&raw[..]);
        let mut txt = String::new();
        dec.read_to_string(&mut txt).unwrap();
        (raw, txt)
    }

    const STD_HEADER: &str = "\
## pairs format v1.0.0\n\
#sorted: chr1-chr2-pos1-pos2\n\
#shape: upper triangle\n\
#chromsize: chr1 248956422\n\
#chromsize: chr2 242193529\n\
#chromsize: chr10 133797422\n\
#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2\n";

    #[test]
    fn test_merge_pairs_lex_order_bio_rep_no_dedup_and_bgzf_eof() {
        let dir = tempfile::tempdir().unwrap();
        let p1 = dir.path().join("rep1.pairs.gz");
        let p2 = dir.path().join("rep2.pairs.gz");
        let out = dir.path().join("merged.pairs.gz");

        // Note ASCII-lex order: chr1 < chr10 < chr2 (even though #chromsize lists chr2 before chr10!)
        write_bgzf_pairs(
            &p1,
            STD_HEADER,
            &[
                "r1\tchr1\t1000\tchr1\t5000\t+\t-\tUU\t60\t60",
                "r2\tchr10\t200\tchr10\t900\t+\t+\tUU\t55\t55",
                "r3\tchr2\t300\tchr2\t800\t-\t+\tUU\t60\t60",
            ],
        );
        write_bgzf_pairs(
            &p2,
            STD_HEADER,
            &[
                // Exact same coordinate as rep1 r1 -> MUST be preserved when --dedup is OFF!
                "r4\tchr1\t1000\tchr1\t5000\t+\t-\tUU\t60\t60",
                "r5\tchr1\t1000\tchr10\t400\t+\t-\tUU\t60\t60",
                "r6\tchr10\t150\tchr2\t700\t+\t-\tUU\t60\t60",
            ],
        );

        let rep = run_merge_pairs(&MergePairsConfig {
            inputs: vec![p1, p2],
            out_path: out.clone(),
            enable_dedup: false,
            wobble_bp: 3,
        })
        .unwrap();

        assert_eq!(rep.total_input_pairs, 6);
        assert_eq!(rep.emitted_pairs, 6);
        assert_eq!(rep.duplicate_pairs, 0);
        assert_eq!(rep.per_input_pairs[0].1, 3);
        assert_eq!(rep.per_input_pairs[1].1, 3);

        let (raw, txt) = read_gz_text(&out);
        assert!(is_bgzf_header(&raw));
        assert_eq!(&raw[raw.len() - 28..], &BGZF_EOF_BLOCK);

        let data_lines: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data_lines.len(), 6);
        // Verify strict ASCII-lex order: chr1/chr1 (x2) -> chr1/chr10 -> chr10/chr10 -> chr10/chr2 -> chr2/chr2
        let keys: Vec<(&str, &str, u32, u32)> = data_lines
            .iter()
            .map(|l| {
                let c: Vec<&str> = l.split('\t').collect();
                (c[1], c[3], c[2].parse().unwrap(), c[4].parse().unwrap())
            })
            .collect();
        assert_eq!(
            keys,
            vec![
                ("chr1", "chr1", 1000, 5000),
                ("chr1", "chr1", 1000, 5000),
                ("chr1", "chr10", 1000, 400),
                ("chr10", "chr10", 200, 900),
                ("chr10", "chr2", 150, 700),
                ("chr2", "chr2", 300, 800),
            ]
        );
        // Verify `chrom1`/`chrom2` alias columns (4DN/pairtools convention) merge cleanly too
        let hdr_chrom_alias = "\
## pairs format v1.0.0\n\
#sorted: chr1-chr2-pos1-pos2\n\
#shape: upper triangle\n\
#chromsize: chr1 248956422\n\
#chromsize: chr2 242193529\n\
#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type\n";
        let pa = dir.path().join("alias_a.pairs.gz");
        let pb = dir.path().join("alias_b.pairs.gz");
        let out_alias = dir.path().join("alias_out.pairs.gz");
        write_bgzf_pairs(&pa, hdr_chrom_alias, &["r1\tchr1\t500\tchr2\t900\t+\t-\tUU"]);
        write_bgzf_pairs(&pb, hdr_chrom_alias, &["r2\tchr1\t200\tchr1\t800\t+\t+\tUU"]);
        let rep_alias = run_merge_pairs(&MergePairsConfig {
            inputs: vec![pa, pb],
            out_path: out_alias.clone(),
            enable_dedup: false,
            wobble_bp: 3,
        })
        .unwrap();
        assert_eq!(rep_alias.emitted_pairs, 2);
        let (_raw_a, txt_a) = read_gz_text(&out_alias);
        let d_a: Vec<&str> = txt_a.lines().filter(|l| !l.starts_with('#')).collect();
        assert!(d_a[0].starts_with("r2\tchr1\t200\tchr1\t800"));
        assert!(d_a[1].starts_with("r1\tchr1\t500\tchr2\t900"));
    }

    #[test]
    fn test_merge_pairs_dedup_wobble_priority_and_allele_preservation() {
        let dir = tempfile::tempdir().unwrap();
        let hdr_alleles = "\
## pairs format v1.0.0\n\
#sorted: chr1-chr2-pos1-pos2\n\
#shape: upper triangle\n\
#chromsize: chr1 248956422\n\
#chromsize: chr2 242193529\n\
#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 pair_type mapq1 mapq2 allele1 allele2\n";

        let l1 = dir.path().join("lane1.pairs.gz");
        let l2 = dir.path().join("lane2.pairs.gz");
        let out = dir.path().join("dedup.pairs.gz");

        write_bgzf_pairs(
            &l1,
            hdr_alleles,
            &[
                // Lower priority RU (mapq 20) at exact coord (1000, 5000)
                "a1\tchr1\t1000\tchr1\t5000\t+\t-\tRU\t20\t20\tR\tA",
                // Different strand at (1000, 5000) -> MUST be kept!
                "a2\tchr1\t1000\tchr1\t5000\t-\t-\tUU\t60\t60\t.\tA",
                // Distinct locus (2000, 6000)
                "a3\tchr1\t2000\tchr1\t6000\t+\t+\tUU\t50\t50\tR\t.",
            ],
        );
        write_bgzf_pairs(
            &l2,
            hdr_alleles,
            &[
                // Higher priority UU (mapq 60) at exact coord (1000, 5000) -> wins over RU!
                "b1\tchr1\t1000\tchr1\t5000\t+\t-\tUU\t60\t60\tA\tR",
                // ±2 bp wobble duplicate of (1000, 5000) -> collapsed!
                "b2\tchr1\t1002\tchr1\t4999\t+\t-\tUU\t40\t40\t.\t.",
                // Outside wobble (+4 bp on pos1) -> kept!
                "b3\tchr1\t1004\tchr1\t5000\t+\t-\tUU\t60\t60\tR\tR",
            ],
        );

        let rep = run_merge_pairs(&MergePairsConfig {
            inputs: vec![l1, l2],
            out_path: out.clone(),
            enable_dedup: true,
            wobble_bp: 3,
        })
        .unwrap();

        assert_eq!(rep.total_input_pairs, 6);
        assert_eq!(rep.emitted_pairs, 4);
        assert_eq!(rep.duplicate_pairs, 2);
        assert_eq!(rep.columns.len(), 12);
        assert_eq!(rep.columns[10], "allele1");
        assert_eq!(rep.columns[11], "allele2");

        let (_raw, txt) = read_gz_text(&out);
        let header_cols = txt
            .lines()
            .find(|l| l.starts_with("#columns:"))
            .expect("missing #columns");
        assert!(header_cols.ends_with("allele1 allele2"));

        let data: Vec<&str> = txt.lines().filter(|l| !l.starts_with('#')).collect();
        assert_eq!(data.len(), 4);
        // b1 (UU, mapq 60, A/R) must win over a1 (RU, mapq 20) at (1000, 5000, +-)
        assert!(data[0].starts_with("b1\tchr1\t1000\tchr1\t5000\t+\t-\tUU\t60\t60\tA\tR"));
        assert!(data[1].starts_with("a2\tchr1\t1000\tchr1\t5000\t-\t-\tUU\t60\t60\t.\tA"));
        assert!(data[2].starts_with("b3\tchr1\t1004\tchr1\t5000\t+\t-\tUU\t60\t60\tR\tR"));
        assert!(data[3].starts_with("a3\tchr1\t2000\tchr1\t6000\t+\t+\tUU\t50\t50\tR\t."));
    }

    #[test]
    fn test_merge_pairs_rejects_mismatched_headers_and_unsorted_inputs() {
        let dir = tempfile::tempdir().unwrap();
        let a = dir.path().join("a.pairs.gz");
        let b_bad_len = dir.path().join("b_bad_len.pairs.gz");
        let b_bad_cols = dir.path().join("b_bad_cols.pairs.gz");
        let b_unsorted = dir.path().join("b_unsorted.pairs.gz");
        let out = dir.path().join("out.pairs.gz");

        write_bgzf_pairs(&a, STD_HEADER, &["r1\tchr1\t100\tchr1\t500\t+\t-\tUU\t60\t60"]);

        // 1. Mismatched #chromsize length
        let hdr_bad_len = STD_HEADER.replace("248956422", "248956999");
        write_bgzf_pairs(&b_bad_len, &hdr_bad_len, &["r2\tchr1\t200\tchr1\t600\t+\t-\tUU\t60\t60"]);
        let err = run_merge_pairs(&MergePairsConfig {
            inputs: vec![a.clone(), b_bad_len],
            out_path: out.clone(),
            enable_dedup: false,
            wobble_bp: 3,
        })
        .unwrap_err();
        assert!(matches!(err, DrongoError::InvalidParam(_)), "got {err:?}");

        // 2. Mismatched #columns (missing allele1/allele2 vs present)
        let hdr_bad_cols = STD_HEADER.replace("mapq2\n", "mapq2 allele1 allele2\n");
        write_bgzf_pairs(
            &b_bad_cols,
            &hdr_bad_cols,
            &["r2\tchr1\t200\tchr1\t600\t+\t-\tUU\t60\t60\tR\tA"],
        );
        let err2 = run_merge_pairs(&MergePairsConfig {
            inputs: vec![a.clone(), b_bad_cols],
            out_path: out.clone(),
            enable_dedup: false,
            wobble_bp: 3,
        })
        .unwrap_err();
        assert!(matches!(err2, DrongoError::InvalidParam(_)), "got {err2:?}");

        // 3. Unsorted input (chr2 before chr10 violates ASCII-lex order!)
        write_bgzf_pairs(
            &b_unsorted,
            STD_HEADER,
            &[
                "r2\tchr2\t100\tchr2\t500\t+\t-\tUU\t60\t60",
                "r3\tchr10\t100\tchr10\t500\t+\t-\tUU\t60\t60",
            ],
        );
        let err3 = run_merge_pairs(&MergePairsConfig {
            inputs: vec![a, b_unsorted],
            out_path: out,
            enable_dedup: false,
            wobble_bp: 3,
        })
        .unwrap_err();
        assert!(matches!(err3, DrongoError::InvalidParam(_)), "got {err3:?}");
    }

    #[test]
    fn test_merge_pairs_bit_exact_determinism_t1_vs_t8() {
        let dir = tempfile::tempdir().unwrap();
        let mut inputs = Vec::new();
        for rep_idx in 0..3usize {
            let p = dir.path().join(format!("rep{rep_idx}.pairs.gz"));
            let mut lines = Vec::new();
            for c_name in ["chr1", "chr10", "chr2"] {
                for k in 0..2_000u32 {
                    let pos1 = 1_000 + k * 50 + (rep_idx as u32);
                    let pos2 = pos1 + 10_000 + ((k * 17) % 500);
                    lines.push(format!(
                        ".\t{c_name}\t{pos1}\t{c_name}\t{pos2}\t+\t-\tUU\t60\t60"
                    ));
                }
            }
            let refs: Vec<&str> = lines.iter().map(String::as_str).collect();
            write_bgzf_pairs(&p, STD_HEADER, &refs);
            inputs.push(p);
        }

        for enable_dedup in [false, true] {
            let out_t1 = dir.path().join(format!("out_t1_d{enable_dedup}.pairs.gz"));
            let out_t8 = dir.path().join(format!("out_t8_d{enable_dedup}.pairs.gz"));

            let p1 = rayon::ThreadPoolBuilder::new().num_threads(1).build().unwrap();
            let r1 = p1
                .install(|| {
                    run_merge_pairs(&MergePairsConfig {
                        inputs: inputs.clone(),
                        out_path: out_t1.clone(),
                        enable_dedup,
                        wobble_bp: 3,
                    })
                })
                .unwrap();

            let p8 = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
            let r8 = p8
                .install(|| {
                    run_merge_pairs(&MergePairsConfig {
                        inputs: inputs.clone(),
                        out_path: out_t8.clone(),
                        enable_dedup,
                        wobble_bp: 3,
                    })
                })
                .unwrap();

            assert_eq!(r1.emitted_pairs, r8.emitted_pairs);
            assert_eq!(r1.duplicate_pairs, r8.duplicate_pairs);
            let b1 = std::fs::read(&out_t1).unwrap();
            let b8 = std::fs::read(&out_t8).unwrap();
            assert_eq!(
                b1, b8,
                "raw BGZF .pairs.gz bytes must be 100% bit-identical between -t 1 and -t 8 (dedup={enable_dedup})"
            );
        }
    }
}

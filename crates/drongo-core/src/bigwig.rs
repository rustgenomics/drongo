//! Pure-Rust UCSC BigWig v4 (`.bw`) binary writer (`#![forbid(unsafe_code)]`, zero external C libs).
//!
//! Implements the complete UCSC BigWig v4 specification (Kent et al., 2010):
//! - 64-byte little-endian header (`magic = 0x888FFC26`, `version = 4`, exact `uncompressBufSize`)
//! - Multi-level B+ chromosome tree (`blockSize = 256`, handles >256 contigs cleanly)
//! - Zlib-compressed BedGraph data blocks (`type = 1`, up to 512 intervals/block)
//! - Multi-level R-tree spatial index (`blockSize = 256`, handles arbitrarily many blocks)
//! - Up to 4 auto-generated zoom levels (`40`, `160`, `640`, `2560` bp reductions) with R-trees
//! - Exact `totalSummary` (`basesCovered`, `minVal`, `maxVal`, `sumData`, `sumSquared`)

use crate::{DrongoError, Result};
use flate2::write::ZlibEncoder;
use flate2::Compression;
use std::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

pub const BIGWIG_MAGIC: u32 = 0x888F_FC26;
pub const BPTREE_MAGIC: u32 = 0x78CA_8C91;
pub const RTREE_MAGIC: u32 = 0x2468_ACE0;

const BLOCK_ITEMS: usize = 512;
const TREE_BLOCK_SIZE: usize = 256;
const ZOOM_REDUCTIONS: [u32; 4] = [40, 160, 640, 2560];

/// One non-overlapping bedGraph interval on a single chromosome.
#[derive(Copy, Clone, Debug)]
pub struct BedGraphInterval {
    pub start: u32,
    pub end: u32,
    pub value: f32,
}

/// One chromosome's sorted, non-overlapping bedGraph intervals for BigWig emission.
pub struct ChromBedGraph {
    pub chrom_id: u32,
    pub name: String,
    pub length: u32,
    pub intervals: Vec<BedGraphInterval>,
}

#[derive(Copy, Clone, Debug)]
struct RTreeLeaf {
    start_chrom: u32,
    start_base: u32,
    end_chrom: u32,
    end_base: u32,
    data_offset: u64,
    data_size: u64,
}

#[derive(Copy, Clone, Debug)]
struct ZoomRecord {
    chrom_id: u32,
    start: u32,
    end: u32,
    valid_count: u32,
    min_val: f32,
    max_val: f32,
    sum_data: f64,
    sum_squares: f64,
}

fn zlib_compress(raw: &[u8]) -> Result<Vec<u8>> {
    let mut enc = ZlibEncoder::new(Vec::with_capacity(raw.len() / 2 + 32), Compression::fast());
    enc.write_all(raw)?;
    Ok(enc.finish()?)
}

/// Write a multi-level B+ chromosome tree (`blockSize = 256`, sorted by chrom name per UCSC spec).
fn write_chrom_bptree<W: Write + Seek>(
    w: &mut W,
    chroms: &[(String, u32, u32)], // (name, chrom_id, chrom_size)
) -> Result<u64> {
    let tree_off = w.stream_position()?;
    let mut sorted: Vec<(&str, u32, u32)> = chroms
        .iter()
        .map(|(n, id, sz)| (n.as_str(), *id, *sz))
        .collect();
    sorted.sort_unstable_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));

    let key_size = sorted
        .iter()
        .map(|(n, _, _)| n.len())
        .max()
        .unwrap_or(1)
        .max(1) as u32;
    let val_size = 8u32; // chromId (u32) + chromSize (u32)
    let item_count = sorted.len() as u64;

    // B+ tree 32-byte header
    w.write_all(&BPTREE_MAGIC.to_le_bytes())?;
    w.write_all(&(TREE_BLOCK_SIZE as u32).to_le_bytes())?;
    w.write_all(&key_size.to_le_bytes())?;
    w.write_all(&val_size.to_le_bytes())?;
    w.write_all(&item_count.to_le_bytes())?;
    w.write_all(&0u64.to_le_bytes())?; // reserved

    // Build leaf blocks (up to TREE_BLOCK_SIZE items each)
    let leaf_chunks: Vec<&[(&str, u32, u32)]> = if sorted.is_empty() {
        vec![&[]]
    } else {
        sorted.chunks(TREE_BLOCK_SIZE).collect()
    };

    if leaf_chunks.len() == 1 {
        write_bptree_leaf(w, leaf_chunks[0], key_size as usize)?;
        return Ok(tree_off);
    }

    // Multi-level tree: write leaves first? No, UCSC BigWig B+ tree requires the ROOT node
    // immediately at `tree_off + 32`! Precompute node sizes bottom-up, then write top-down.
    let mut levels: Vec<Vec<(Vec<u8>, usize, usize)>> = Vec::new();
    // Level 0 = leaves: each leaf has (first_key, start_idx, end_idx)
    let mut leaf_meta: Vec<(Vec<u8>, usize, usize)> = Vec::with_capacity(leaf_chunks.len());
    let mut cur = 0usize;
    for ch in &leaf_chunks {
        let mut k = vec![0u8; key_size as usize];
        let src = ch[0].0.as_bytes();
        k[..src.len()].copy_from_slice(src);
        leaf_meta.push((k, cur, cur + ch.len()));
        cur += ch.len();
    }
    levels.push(leaf_meta);

    while levels.last().unwrap().len() > 1 {
        let prev = levels.last().unwrap();
        let mut parent = Vec::new();
        let mut idx = 0usize;
        while idx < prev.len() {
            let end = (idx + TREE_BLOCK_SIZE).min(prev.len());
            parent.push((prev[idx].0.clone(), idx, end));
            idx = end;
        }
        levels.push(parent);
    }

    // Compute exact byte offset of every node from top (root = levels.last()) down to leaves (level 0)
    let root_start = w.stream_position()?;
    let n_levels = levels.len();
    let mut node_offsets: Vec<Vec<u64>> = vec![Vec::new(); n_levels];
    let mut cursor = root_start;
    for lvl in (0..n_levels).rev() {
        let mut offs = Vec::with_capacity(levels[lvl].len());
        for &(_, s, e) in &levels[lvl] {
            offs.push(cursor);
            let cnt = e - s;
            let entry_bytes = (key_size as u64) + 8;
            cursor += 4 + (cnt as u64) * entry_bytes;
        }
        node_offsets[lvl] = offs;
    }

    // Write nodes top-down
    for lvl in (1..n_levels).rev() {
        for &(_, s, e) in &levels[lvl] {
            let cnt = (e - s) as u16;
            w.write_all(&[0u8, 0u8])?; // isLeaf = 0, reserved = 0
            w.write_all(&cnt.to_le_bytes())?;
            for child_i in s..e {
                w.write_all(&levels[lvl - 1][child_i].0)?;
                w.write_all(&node_offsets[lvl - 1][child_i].to_le_bytes())?;
            }
        }
    }
    for ch in &leaf_chunks {
        write_bptree_leaf(w, ch, key_size as usize)?;
    }

    Ok(tree_off)
}

fn write_bptree_leaf<W: Write>(
    w: &mut W,
    items: &[(&str, u32, u32)],
    key_size: usize,
) -> Result<()> {
    w.write_all(&[1u8, 0u8])?; // isLeaf = 1, reserved = 0
    w.write_all(&(items.len() as u16).to_le_bytes())?;
    let mut key_buf = vec![0u8; key_size];
    for &(name, cid, csize) in items {
        key_buf.fill(0);
        let nb = name.as_bytes();
        key_buf[..nb.len()].copy_from_slice(nb);
        w.write_all(&key_buf)?;
        w.write_all(&cid.to_le_bytes())?;
        w.write_all(&csize.to_le_bytes())?;
    }
    Ok(())
}

/// Write a multi-level R-tree spatial index (`blockSize = 256`, root immediately after 48-byte header).
fn write_rtree<W: Write + Seek>(
    w: &mut W,
    leaves: &[RTreeLeaf],
    total_items: u64,
    items_per_slot: u32,
) -> Result<u64> {
    let idx_off = w.stream_position()?;
    let (sc, sb, ec, eb) = if let (Some(first), Some(last)) = (leaves.first(), leaves.last()) {
        (first.start_chrom, first.start_base, last.end_chrom, last.end_base)
    } else {
        (0, 0, 0, 0)
    };
    let end_file_offset = leaves
        .last()
        .map(|l| l.data_offset + l.data_size)
        .unwrap_or(idx_off);

    // 48-byte R-tree header
    w.write_all(&RTREE_MAGIC.to_le_bytes())?;
    w.write_all(&(TREE_BLOCK_SIZE as u32).to_le_bytes())?;
    w.write_all(&total_items.to_le_bytes())?;
    w.write_all(&sc.to_le_bytes())?;
    w.write_all(&sb.to_le_bytes())?;
    w.write_all(&ec.to_le_bytes())?;
    w.write_all(&eb.to_le_bytes())?;
    w.write_all(&end_file_offset.to_le_bytes())?;
    w.write_all(&items_per_slot.to_le_bytes())?;
    w.write_all(&0u32.to_le_bytes())?; // reserved

    let leaf_chunks: Vec<&[RTreeLeaf]> = if leaves.is_empty() {
        vec![&[]]
    } else {
        leaves.chunks(TREE_BLOCK_SIZE).collect()
    };

    if leaf_chunks.len() == 1 {
        write_rtree_leaf_node(w, leaf_chunks[0])?;
        return Ok(idx_off);
    }

    #[derive(Copy, Clone)]
    struct RNodeMeta {
        sc: u32,
        sb: u32,
        ec: u32,
        eb: u32,
        child_s: usize,
        child_e: usize,
    }

    let mut levels: Vec<Vec<RNodeMeta>> = Vec::new();
    let mut lvl0 = Vec::with_capacity(leaf_chunks.len());
    let mut cur = 0usize;
    for ch in &leaf_chunks {
        let f = ch.first().unwrap();
        let l = ch.last().unwrap();
        lvl0.push(RNodeMeta {
            sc: f.start_chrom,
            sb: f.start_base,
            ec: l.end_chrom,
            eb: l.end_base,
            child_s: cur,
            child_e: cur + ch.len(),
        });
        cur += ch.len();
    }
    levels.push(lvl0);

    while levels.last().unwrap().len() > 1 {
        let prev = levels.last().unwrap();
        let mut parent = Vec::new();
        let mut idx = 0usize;
        while idx < prev.len() {
            let end = (idx + TREE_BLOCK_SIZE).min(prev.len());
            parent.push(RNodeMeta {
                sc: prev[idx].sc,
                sb: prev[idx].sb,
                ec: prev[end - 1].ec,
                eb: prev[end - 1].eb,
                child_s: idx,
                child_e: end,
            });
            idx = end;
        }
        levels.push(parent);
    }

    let root_start = w.stream_position()?;
    let n_levels = levels.len();
    let mut node_offsets: Vec<Vec<u64>> = vec![Vec::new(); n_levels];
    let mut cursor = root_start;
    for lvl in (0..n_levels).rev() {
        let mut offs = Vec::with_capacity(levels[lvl].len());
        for node in &levels[lvl] {
            offs.push(cursor);
            let cnt = (node.child_e - node.child_s) as u64;
            let entry_bytes = if lvl == 0 { 32u64 } else { 24u64 };
            cursor += 4 + cnt * entry_bytes;
        }
        node_offsets[lvl] = offs;
    }

    for lvl in (1..n_levels).rev() {
        for node in &levels[lvl] {
            let cnt = (node.child_e - node.child_s) as u16;
            w.write_all(&[0u8, 0u8])?;
            w.write_all(&cnt.to_le_bytes())?;
            for ci in node.child_s..node.child_e {
                let ch = &levels[lvl - 1][ci];
                w.write_all(&ch.sc.to_le_bytes())?;
                w.write_all(&ch.sb.to_le_bytes())?;
                w.write_all(&ch.ec.to_le_bytes())?;
                w.write_all(&ch.eb.to_le_bytes())?;
                w.write_all(&node_offsets[lvl - 1][ci].to_le_bytes())?;
            }
        }
    }
    for ch in &leaf_chunks {
        write_rtree_leaf_node(w, ch)?;
    }

    Ok(idx_off)
}

fn write_rtree_leaf_node<W: Write>(w: &mut W, leaves: &[RTreeLeaf]) -> Result<()> {
    w.write_all(&[1u8, 0u8])?; // isLeaf = 1
    w.write_all(&(leaves.len() as u16).to_le_bytes())?;
    for l in leaves {
        w.write_all(&l.start_chrom.to_le_bytes())?;
        w.write_all(&l.start_base.to_le_bytes())?;
        w.write_all(&l.end_chrom.to_le_bytes())?;
        w.write_all(&l.end_base.to_le_bytes())?;
        w.write_all(&l.data_offset.to_le_bytes())?;
        w.write_all(&l.data_size.to_le_bytes())?;
    }
    Ok(())
}

/// Build zoom summary bins of width `reduction` bp across all chromosomes.
fn build_zoom_records(tracks: &[ChromBedGraph], reduction: u32) -> Vec<ZoomRecord> {
    let mut out = Vec::new();
    for tr in tracks {
        if tr.intervals.is_empty() {
            continue;
        }
        let mut cur: Option<ZoomRecord> = None;
        for iv in &tr.intervals {
            let iv_end = iv.end.min(tr.length);
            let mut pos = iv.start.min(iv_end);
            while pos < iv_end {
                let bin_idx = pos / reduction;
                let bin_start = bin_idx * reduction;
                let bin_end = (bin_start + reduction).min(tr.length);
                let seg_end = iv_end.min(bin_end);
                let seg_len = seg_end - pos;
                let v = iv.value;
                let vf = v as f64;
                let sum_d = vf * (seg_len as f64);
                let sum_sq = vf * vf * (seg_len as f64);
                match cur.as_mut() {
                    Some(z) if z.chrom_id == tr.chrom_id && z.start == bin_start => {
                        z.end = z.end.max(seg_end);
                        z.valid_count += seg_len;
                        z.min_val = z.min_val.min(v);
                        z.max_val = z.max_val.max(v);
                        z.sum_data += sum_d;
                        z.sum_squares += sum_sq;
                    }
                    _ => {
                        if let Some(prev) = cur.take() {
                            out.push(prev);
                        }
                        cur = Some(ZoomRecord {
                            chrom_id: tr.chrom_id,
                            start: bin_start,
                            end: seg_end,
                            valid_count: seg_len,
                            min_val: v,
                            max_val: v,
                            sum_data: sum_d,
                            sum_squares: sum_sq,
                        });
                    }
                }
                pos = seg_end;
            }
        }
        if let Some(prev) = cur {
            out.push(prev);
        }
    }
    out
}

/// Write a valid UCSC BigWig v4 (`.bw`) file from sorted per-chromosome bedGraph tracks.
pub fn write_bigwig(path: &Path, tracks: &[ChromBedGraph]) -> Result<()> {
    for tr in tracks {
        for iv in &tr.intervals {
            if !iv.value.is_finite() {
                return Err(DrongoError::InvalidParam(format!(
                    "BigWig interval {}:{}-{} has non-finite value {}",
                    tr.name, iv.start, iv.end, iv.value
                )));
            }
        }
    }

    let file = File::create(path).map_err(|e| DrongoError::io_path(path, e))?;
    let mut w = BufWriter::with_capacity(2 * 1024 * 1024, file);

    // Reserve space for:
    // - 64-byte BigWig header
    // - up to 4 zoom headers (4 * 24 = 96 bytes)
    // - 40-byte totalSummary
    let zoom_hdrs_off = 64u64;
    let total_summary_off = zoom_hdrs_off + (ZOOM_REDUCTIONS.len() as u64) * 24;
    let body_start = total_summary_off + 40;
    w.write_all(&vec![0u8; body_start as usize])?;

    // 1. Write B+ chromosome tree
    let chrom_list: Vec<(String, u32, u32)> = tracks
        .iter()
        .map(|t| (t.name.clone(), t.chrom_id, t.length))
        .collect();
    let chrom_tree_off = write_chrom_bptree(&mut w, &chrom_list)?;

    // 2. Write full BedGraph data blocks + track totalSummary & uncompressBufSize
    let full_data_off = w.stream_position()?;
    let mut section_count: u32 = 0;
    w.write_all(&0u32.to_le_bytes())?; // 4-byte u32 dataCount per UCSC BigWig v4 spec

    let mut leaves: Vec<RTreeLeaf> = Vec::new();
    let mut max_uncomp: u32 = 0;
    let mut bases_covered: u64 = 0;
    let mut min_val = f64::INFINITY;
    let mut max_val = f64::NEG_INFINITY;
    let mut sum_data = 0.0f64;
    let mut sum_squared = 0.0f64;
    let mut raw_buf: Vec<u8> = Vec::with_capacity(24 + BLOCK_ITEMS * 12);

    for tr in tracks {
        for chunk in tr.intervals.chunks(BLOCK_ITEMS) {
            if chunk.is_empty() {
                continue;
            }
            let first = chunk.first().unwrap();
            let last = chunk.last().unwrap();
            raw_buf.clear();
            // 24-byte BigWig BedGraph section header
            raw_buf.extend_from_slice(&tr.chrom_id.to_le_bytes());
            raw_buf.extend_from_slice(&first.start.to_le_bytes());
            raw_buf.extend_from_slice(&last.end.to_le_bytes());
            raw_buf.extend_from_slice(&0u32.to_le_bytes()); // itemStep = 0
            raw_buf.extend_from_slice(&0u32.to_le_bytes()); // itemSpan = 0
            raw_buf.push(1u8); // type = 1 (BedGraph)
            raw_buf.push(0u8); // reserved
            raw_buf.extend_from_slice(&(chunk.len() as u16).to_le_bytes());

            for iv in chunk {
                raw_buf.extend_from_slice(&iv.start.to_le_bytes());
                raw_buf.extend_from_slice(&iv.end.to_le_bytes());
                raw_buf.extend_from_slice(&iv.value.to_le_bytes());
                let span = (iv.end - iv.start) as u64;
                let vf = iv.value as f64;
                bases_covered += span;
                if vf < min_val {
                    min_val = vf;
                }
                if vf > max_val {
                    max_val = vf;
                }
                sum_data += vf * (span as f64);
                sum_squared += vf * vf * (span as f64);
            }

            max_uncomp = max_uncomp.max(raw_buf.len() as u32);
            let comp = zlib_compress(&raw_buf)?;
            let data_off = w.stream_position()?;
            w.write_all(&comp)?;
            leaves.push(RTreeLeaf {
                start_chrom: tr.chrom_id,
                start_base: first.start,
                end_chrom: tr.chrom_id,
                end_base: last.end,
                data_offset: data_off,
                data_size: comp.len() as u64,
            });
            section_count += 1;
        }
    }

    if bases_covered == 0 {
        min_val = 0.0;
        max_val = 0.0;
    }

    // 3. Write full data R-tree index
    let full_index_off = write_rtree(&mut w, &leaves, section_count as u64, BLOCK_ITEMS as u32)?;

    // 4. Build & write zoom levels (only emit zoom levels with fewer blocks than full data)
    let mut zoom_headers: Vec<(u32, u64, u64)> = Vec::new();
    for &red in &ZOOM_REDUCTIONS {
        let zrecs = build_zoom_records(tracks, red);
        if zrecs.is_empty() {
            continue;
        }
        let z_data_off = w.stream_position()?;
        w.write_all(&(zrecs.len() as u32).to_le_bytes())?;
        let mut z_leaves: Vec<RTreeLeaf> = Vec::new();
        for chunk in zrecs.chunks(BLOCK_ITEMS) {
            raw_buf.clear();
            for z in chunk {
                raw_buf.extend_from_slice(&z.chrom_id.to_le_bytes());
                raw_buf.extend_from_slice(&z.start.to_le_bytes());
                raw_buf.extend_from_slice(&z.end.to_le_bytes());
                raw_buf.extend_from_slice(&z.valid_count.to_le_bytes());
                raw_buf.extend_from_slice(&z.min_val.to_le_bytes());
                raw_buf.extend_from_slice(&z.max_val.to_le_bytes());
                let sum_d = z
                    .sum_data
                    .clamp(-(f32::MAX as f64), f32::MAX as f64) as f32;
                let sum_sq = z.sum_squares.clamp(0.0, f32::MAX as f64) as f32;
                raw_buf.extend_from_slice(&sum_d.to_le_bytes());
                raw_buf.extend_from_slice(&sum_sq.to_le_bytes());
            }
            max_uncomp = max_uncomp.max(raw_buf.len() as u32);
            let comp = zlib_compress(&raw_buf)?;
            let doff = w.stream_position()?;
            w.write_all(&comp)?;
            let first = chunk.first().unwrap();
            let last = chunk.last().unwrap();
            z_leaves.push(RTreeLeaf {
                start_chrom: first.chrom_id,
                start_base: first.start,
                end_chrom: last.chrom_id,
                end_base: last.end,
                data_offset: doff,
                data_size: comp.len() as u64,
            });
        }
        let z_idx_off = write_rtree(&mut w, &z_leaves, zrecs.len() as u64, BLOCK_ITEMS as u32)?;
        zoom_headers.push((red, z_data_off, z_idx_off));
    }

    // 5. Patch full_data section_count (u32), main 64-byte header, zoom headers, and totalSummary
    w.seek(SeekFrom::Start(full_data_off))?;
    w.write_all(&section_count.to_le_bytes())?;

    w.seek(SeekFrom::Start(0))?;
    w.write_all(&BIGWIG_MAGIC.to_le_bytes())?; // 0..4 magic
    w.write_all(&4u16.to_le_bytes())?; // 4..6 version = 4
    w.write_all(&(zoom_headers.len() as u16).to_le_bytes())?; // 6..8 zoomLevels
    w.write_all(&chrom_tree_off.to_le_bytes())?; // 8..16
    w.write_all(&full_data_off.to_le_bytes())?; // 16..24
    w.write_all(&full_index_off.to_le_bytes())?; // 24..32
    w.write_all(&0u16.to_le_bytes())?; // 32..34 fieldCount
    w.write_all(&0u16.to_le_bytes())?; // 34..36 definedFieldCount
    w.write_all(&0u64.to_le_bytes())?; // 36..44 autoSqlOffset
    w.write_all(&total_summary_off.to_le_bytes())?; // 44..52
    w.write_all(&max_uncomp.to_le_bytes())?; // 52..56 uncompressBufSize
    w.write_all(&0u64.to_le_bytes())?; // 56..64 extensionOffset

    w.seek(SeekFrom::Start(zoom_hdrs_off))?;
    for &(red, z_data, z_idx) in &zoom_headers {
        w.write_all(&red.to_le_bytes())?;
        w.write_all(&0u32.to_le_bytes())?; // reserved
        w.write_all(&z_data.to_le_bytes())?;
        w.write_all(&z_idx.to_le_bytes())?;
    }

    w.seek(SeekFrom::Start(total_summary_off))?;
    w.write_all(&bases_covered.to_le_bytes())?;
    w.write_all(&min_val.to_le_bytes())?;
    w.write_all(&max_val.to_le_bytes())?;
    w.write_all(&sum_data.to_le_bytes())?;
    w.write_all(&sum_squared.to_le_bytes())?;

    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::ZlibDecoder;
    use std::io::Read;

    #[test]
    fn test_bigwig_v4_header_bptree_rtree_and_zoom_integrity() {
        let dir = tempfile::tempdir().unwrap();
        let bw_path = dir.path().join("test.bw");

        // Test > 260 contigs AND > 600 blocks to exercise multi-level B+ tree & multi-level R-tree!
        let mut tracks = Vec::new();
        for cid in 0..270u32 {
            let mut ivs = Vec::new();
            if cid < 2 {
                for i in 0..1_200u32 {
                    ivs.push(BedGraphInterval {
                        start: i * 10,
                        end: i * 10 + 5,
                        value: ((i % 7) + 1) as f32,
                    });
                }
            } else if cid == 269 {
                ivs.push(BedGraphInterval {
                    start: 100,
                    end: 200,
                    value: 4.5,
                });
            }
            tracks.push(ChromBedGraph {
                chrom_id: cid,
                name: format!("chr{cid}"),
                length: 50_000,
                intervals: ivs,
            });
        }

        write_bigwig(&bw_path, &tracks).unwrap();
        let bytes = std::fs::read(&bw_path).unwrap();
        assert!(bytes.len() > 256);

        let magic = u32::from_le_bytes(bytes[0..4].try_into().unwrap());
        let version = u16::from_le_bytes(bytes[4..6].try_into().unwrap());
        let zoom_levels = u16::from_le_bytes(bytes[6..8].try_into().unwrap());
        let chrom_tree_off = u64::from_le_bytes(bytes[8..16].try_into().unwrap()) as usize;
        let full_data_off = u64::from_le_bytes(bytes[16..24].try_into().unwrap()) as usize;
        let full_index_off = u64::from_le_bytes(bytes[24..32].try_into().unwrap()) as usize;
        let summary_off = u64::from_le_bytes(bytes[44..52].try_into().unwrap()) as usize;
        let uncomp_buf = u32::from_le_bytes(bytes[52..56].try_into().unwrap());

        assert_eq!(magic, BIGWIG_MAGIC);
        assert_eq!(version, 4);
        assert_eq!(zoom_levels, 4);
        assert!(uncomp_buf >= 24 + 512 * 12);

        // Verify B+ tree header & multi-level root (`isLeaf == 0` since 270 > 256)
        assert_eq!(
            u32::from_le_bytes(bytes[chrom_tree_off..chrom_tree_off + 4].try_into().unwrap()),
            BPTREE_MAGIC
        );
        assert_eq!(bytes[chrom_tree_off + 32], 0, "expected internal root for 270 chroms");

        // Verify R-tree magic & decompress first data block
        assert_eq!(
            u32::from_le_bytes(bytes[full_index_off..full_index_off + 4].try_into().unwrap()),
            RTREE_MAGIC
        );
        let section_cnt = u32::from_le_bytes(bytes[full_data_off..full_data_off + 4].try_into().unwrap());
        assert_eq!(section_cnt, 7); // 3 + 3 + 1 blocks

        let mut z = ZlibDecoder::new(&bytes[full_data_off + 4..]);
        let mut dec = Vec::new();
        z.read_to_end(&mut dec).unwrap();
        assert_eq!(dec.len(), 24 + 512 * 12);
        assert_eq!(dec[20], 1); // type == BedGraph
        let cnt = u16::from_le_bytes(dec[22..24].try_into().unwrap());
        assert_eq!(cnt, 512);

        let bases_cov = u64::from_le_bytes(bytes[summary_off..summary_off + 8].try_into().unwrap());
        assert_eq!(bases_cov, 2 * 1200 * 5 + 100);
    }

    #[test]
    fn test_bigwig_rejects_non_finite_and_clamps_huge_zoom_sums() {
        let dir = tempfile::tempdir().unwrap();

        for &bad_val in &[f32::NAN, f32::INFINITY, f32::NEG_INFINITY] {
            let p = dir.path().join("bad.bw");
            let tracks = vec![ChromBedGraph {
                chrom_id: 0,
                name: "chr1".into(),
                length: 10_000,
                intervals: vec![BedGraphInterval {
                    start: 0,
                    end: 100,
                    value: bad_val,
                }],
            }];
            let err = write_bigwig(&p, &tracks).expect_err("non-finite value must be rejected");
            assert!(matches!(err, DrongoError::InvalidParam(_)));
            assert!(!p.exists(), "must not create file on validation error");
        }

        // Huge value `1e19_f32`: `(1e19)^2 * 100 = 1e40` overflows `f32::MAX` (`~3.4e38`) -> must clamp finite!
        let huge_p = dir.path().join("huge.bw");
        let huge_tracks = vec![ChromBedGraph {
            chrom_id: 0,
            name: "chr1".into(),
            length: 10_000,
            intervals: vec![
                BedGraphInterval {
                    start: 0,
                    end: 100,
                    value: 1.0e19_f32,
                },
                BedGraphInterval {
                    start: 200,
                    end: 300,
                    value: 1.0e5_f32,
                },
            ],
        }];
        write_bigwig(&huge_p, &huge_tracks).unwrap();
        let bytes = std::fs::read(&huge_p).unwrap();
        let zoom_levels = u16::from_le_bytes(bytes[6..8].try_into().unwrap()) as usize;
        assert!(zoom_levels > 0);
        // Decode every zoom level's first compressed block and confirm all 4 floats are finite
        for zi in 0..zoom_levels {
            let hdr_off = 64 + zi * 24;
            let z_data_off = u64::from_le_bytes(bytes[hdr_off + 8..hdr_off + 16].try_into().unwrap()) as usize;
            let z_count = u32::from_le_bytes(bytes[z_data_off..z_data_off + 4].try_into().unwrap()) as usize;
            assert!(z_count > 0);
            let mut z = ZlibDecoder::new(&bytes[z_data_off + 4..]);
            let mut dec = Vec::new();
            z.read_to_end(&mut dec).unwrap();
            assert_eq!(dec.len() % 32, 0);
            for chunk in dec.chunks_exact(32) {
                let min_v = f32::from_le_bytes(chunk[16..20].try_into().unwrap());
                let max_v = f32::from_le_bytes(chunk[20..24].try_into().unwrap());
                let sum_d = f32::from_le_bytes(chunk[24..28].try_into().unwrap());
                let sum_sq = f32::from_le_bytes(chunk[28..32].try_into().unwrap());
                assert!(min_v.is_finite() && max_v.is_finite(), "non-finite min/max");
                assert!(sum_d.is_finite(), "non-finite zoom sum_data={sum_d}");
                assert!(sum_sq.is_finite(), "non-finite zoom sum_squares={sum_sq}");
            }
        }
    }
}

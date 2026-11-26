"""Full-resolution BigWig reader; uncovered bases remain NaN.

Format: https://github.com/ucscGenomeBrowser/kent/blob/master/src/inc/bbiFile.h
"""

from __future__ import annotations

from collections import OrderedDict
import operator
from pathlib import Path
import struct
import zlib

import numpy as np


class BigWigFormatError(ValueError):
    """Unsupported or malformed BigWig input; do not continue with guesses."""


class ExactLocalBigWig:
    """Read chromosome lengths, recorded intervals and per-base values."""

    BIGWIG_SIGNATURE = 0x888FFC26
    BPT_SIGNATURE = 0x78CA8C91
    RTREE_SIGNATURE = 0x2468ACE0
    _HEADER = struct.Struct("<IHHQQQHHQQIQ")
    _SECTION = struct.Struct("<IIIIIBBH")

    def __init__(self, path, max_cached_chromosomes=2):
        self.path = Path(path)
        self._max_cached = operator.index(max_cached_chromosomes)
        if self._max_cached < 0:
            raise ValueError("max_cached_chromosomes must be nonnegative")
        self._blob = self.path.read_bytes()
        self._dense = OrderedDict()
        self._records = {}
        self._closed = False
        self._read_header()
        self._read_chromosome_tree()
        self._read_full_index()

    def _fail(self, reason):
        raise BigWigFormatError(f"{self.path.name}: {reason}")

    def _take(self, offset, length):
        if offset < 0 or length < 0 or offset + length > len(self._blob):
            self._fail(f"file read outside bounds at {offset}+{length}")
        return self._blob[offset:offset + length]

    def _unpack(self, fmt, offset):
        layout = struct.Struct(fmt)
        return layout.unpack(self._take(offset, layout.size))

    def _ensure_open(self):
        if self._closed:
            raise ValueError("BigWig reader is closed")

    def _read_header(self):
        values = self._HEADER.unpack(self._take(0, self._HEADER.size))
        (magic, self.version, self.zoom_levels, self.chrom_tree_offset,
         self.full_data_offset, self.full_index_offset, fields, defined_fields,
         auto_sql_offset, summary_offset, self.uncompress_buffer_size,
         extension_offset) = values
        if magic != self.BIGWIG_SIGNATURE:
            self._fail("expected little-endian BigWig signature (not bigBed)")
        if self.version not in (2, 3, 4):
            self._fail(f"unsupported version {self.version}; expected 2, 3, or 4")
        if fields or defined_fields or auto_sql_offset:
            self._fail("unexpected bigBed/AutoSQL fields in BigWig header")
        if not (64 + 24 * self.zoom_levels <= self.chrom_tree_offset
                < self.full_data_offset < self.full_index_offset < len(self._blob)):
            self._fail("inconsistent chromosome/data/index offsets")
        if self.version < 3 and self.uncompress_buffer_size:
            self._fail("compressed data in pre-compression format version")
        for offset in (summary_offset, extension_offset):
            if offset and not 0 <= offset < len(self._blob):
                self._fail("header points outside file")
        if self.version >= 4:
            if self._unpack("<I", len(self._blob) - 4)[0] != magic:
                self._fail("missing final BigWig signature")
        self.section_count = self._unpack("<Q", self.full_data_offset)[0]

    def _read_chromosome_tree(self):
        base = self.chrom_tree_offset
        magic, block_size, key_size, value_size, item_count, r0, r1 = self._unpack(
            "<IIIIQII", base)
        if magic != self.BPT_SIGNATURE or value_size != 8:
            self._fail("invalid chromosome B+ tree signature or value size")
        if not block_size or not 0 < key_size <= 65536 or r0 or r1:
            self._fail("unsupported chromosome B+ tree header")
        self._chroms = {}
        self._id_to_chrom = {}
        visited = set()
        stack = [base + 32]
        while stack:
            offset = stack.pop()
            if offset in visited or not base + 32 <= offset < self.full_data_offset:
                self._fail("cycle/repeated child/out-of-range chromosome tree node")
            visited.add(offset)
            leaf, reserved, count = self._unpack("<BBH", offset)
            if leaf not in (0, 1) or reserved or count > block_size:
                self._fail("invalid chromosome tree node header")
            cursor = offset + 4
            for _ in range(count):
                raw_name = self._take(cursor, key_size).split(b"\x00", 1)[0]
                cursor += key_size
                if leaf:
                    chrom_id, size = self._unpack("<II", cursor)
                    try:
                        name = raw_name.decode("utf-8")
                    except UnicodeDecodeError:
                        self._fail("invalid chromosome name encoding")
                    if not name or size <= 0 or name in self._chroms or chrom_id in self._id_to_chrom:
                        self._fail("duplicate/empty chromosome name or invalid chromosome size/id")
                    self._chroms[name] = size
                    self._id_to_chrom[chrom_id] = name
                else:
                    stack.append(self._unpack("<Q", cursor)[0])
                cursor += 8
            if cursor > self.full_data_offset:
                self._fail("chromosome tree node overlaps full-resolution data")
        if len(self._chroms) != item_count:
            self._fail("chromosome B+ tree item count mismatch")

    def _read_full_index(self):
        base = self.full_index_offset
        (magic, block_size, item_count, sc, sb, ec, eb,
         data_end_offset, items_per_slot, reserved) = self._unpack("<IIQIIIIQII", base)
        if magic != self.RTREE_SIGNATURE or not block_size or not items_per_slot or reserved:
            self._fail("invalid full-resolution R-tree header")
        if item_count != self.section_count:
            self._fail("full-resolution section counts disagree")
        if data_end_offset > self.full_index_offset:
            self._fail("R-tree data end exceeds full-resolution index offset")
        self._blocks = []
        visited = set()
        stack = [base + 48] if item_count else []
        while stack:
            offset = stack.pop()
            if offset in visited or not base + 48 <= offset < len(self._blob):
                self._fail("cycle/repeated child/out-of-range R-tree node")
            visited.add(offset)
            leaf, reserved, count = self._unpack("<BBH", offset)
            if leaf not in (0, 1) or reserved or count > block_size:
                self._fail("invalid R-tree node header")
            cursor = offset + 4
            for _ in range(count):
                sc, sb, ec, eb = self._unpack("<IIII", cursor)
                if sc not in self._id_to_chrom or ec not in self._id_to_chrom or (sc, sb) >= (ec, eb):
                    self._fail("invalid R-tree genomic range")
                if sb >= self._chroms[self._id_to_chrom[sc]] or eb > self._chroms[self._id_to_chrom[ec]]:
                    self._fail("R-tree range outside chromosome")
                if leaf:
                    block_offset, block_size_bytes = self._unpack("<QQ", cursor + 16)
                    if not (self.full_data_offset + 8 <= block_offset
                            < block_offset + block_size_bytes <= self.full_index_offset):
                        self._fail("R-tree block pointer outside full-resolution data")
                    self._blocks.append((sc, sb, ec, eb, block_offset, block_size_bytes))
                    cursor += 32
                else:
                    stack.append(self._unpack("<Q", cursor + 16)[0])
                    cursor += 24
        # Every compressed block must have its own index-derived exact extent.
        blocks = sorted(self._blocks, key=lambda item: item[4])
        for previous, current in zip(blocks, blocks[1:]):
            if previous[4] + previous[5] > current[4]:
                self._fail("duplicate or overlapping compressed block pointers")
        self._blocks = blocks

    def chroms(self, chrom=None):
        """Return chromosome sizes, or one size when a name is supplied."""
        self._ensure_open()
        if chrom is None:
            return dict(self._chroms)
        return self._chroms.get(chrom)

    def _decode_block(self, block):
        sc, sb, ec, eb, offset, size = block
        raw = self._take(offset, size)
        if self.uncompress_buffer_size:
            try:
                decoder = zlib.decompressobj()
                raw = decoder.decompress(raw, self.uncompress_buffer_size + 1)
            except zlib.error as exc:
                self._fail(f"invalid zlib block at {offset}: {exc}")
            if (len(raw) > self.uncompress_buffer_size or not decoder.eof
                    or decoder.unused_data or decoder.unconsumed_tail):
                self._fail("compressed block length/termination is inconsistent with header")
        if len(raw) < self._SECTION.size:
            self._fail("truncated full-resolution section")
        chrom_id, start, end, step, span, kind, reserved, count = self._SECTION.unpack_from(raw)
        if chrom_id not in self._id_to_chrom or reserved or kind not in (1, 2, 3):
            self._fail("unknown or malformed full-resolution section header")
        chrom_size = self._chroms[self._id_to_chrom[chrom_id]]
        if not 0 <= start < end <= chrom_size or not count:
            self._fail("empty/out-of-range full-resolution section")
        if not (sc, sb) <= (chrom_id, start) < (chrom_id, end) <= (ec, eb):
            self._fail("data section is not contained in its R-tree genomic bounds")
        record_size = {1: 12, 2: 8, 3: 4}[kind]
        if len(raw) != 24 + count * record_size:
            self._fail("full-resolution block size does not match section item count")
        if kind == 1:
            items = np.frombuffer(raw, dtype=[("start", "<u4"), ("end", "<u4"), ("value", "<f4")],
                                  count=count, offset=24)
            starts = items["start"].astype(np.int64)
            ends = items["end"].astype(np.int64)
            vals = items["value"].astype(np.float64)
        elif kind == 2:
            if not span:
                self._fail("zero variableStep span")
            items = np.frombuffer(raw, dtype=[("start", "<u4"), ("value", "<f4")],
                                  count=count, offset=24)
            starts = items["start"].astype(np.int64)
            ends = starts + span
            vals = items["value"].astype(np.float64)
        else:
            if not span or not step:
                self._fail("zero fixedStep span/step")
            starts = start + np.arange(count, dtype=np.int64) * step
            ends = starts + span
            vals = np.frombuffer(raw, dtype="<f4", count=count, offset=24).astype(np.float64)
        if (np.any(starts < start) or np.any(ends > end) or np.any(starts >= ends)
                or np.any(starts[1:] < ends[:-1]) or not np.all(np.isfinite(vals))):
            self._fail("overlapping, nonfinite, or out-of-range section records")
        return chrom_id, starts, ends, vals

    def records(self, chrom):
        """Read-only (starts, ends, float64 values) for exact recorded intervals."""
        self._ensure_open()
        if chrom not in self._chroms:
            raise KeyError(f"Unknown chromosome {chrom!r} in {self.path.name}")
        if chrom not in self._records:
            chrom_id = next(key for key, name in self._id_to_chrom.items() if name == chrom)
            chunks = []
            for block in self._blocks:
                if block[0] <= chrom_id <= block[2]:
                    decoded_id, starts, ends, vals = self._decode_block(block)
                    if decoded_id == chrom_id:
                        chunks.append((starts, ends, vals))
            if chunks:
                starts, ends, vals = (np.concatenate([item[i] for item in chunks]) for i in range(3))
                order = np.argsort(starts, kind="stable")
                starts, ends, vals = starts[order], ends[order], vals[order]
                if np.any(starts[1:] < ends[:-1]):
                    self._fail(f"recorded intervals overlap across data blocks on {chrom}")
            else:
                starts = np.empty(0, dtype=np.int64)
                ends = np.empty(0, dtype=np.int64)
                vals = np.empty(0, dtype=np.float64)
            for array in (starts, ends, vals):
                array.flags.writeable = False
            self._records[chrom] = starts, ends, vals
        return self._records[chrom]

    def values(self, chrom, start, end):
        """Exact per-base float64 array for [start,end), with uncovered bases NaN."""
        self._ensure_open()
        start, end = operator.index(start), operator.index(end)
        if chrom not in self._chroms:
            raise KeyError(f"Unknown chromosome {chrom!r} in {self.path.name}")
        if not 0 <= start <= end <= self._chroms[chrom]:
            raise ValueError(f"Out-of-range query {chrom}:{start}-{end} in {self.path.name}")
        if chrom not in self._dense:
            starts, ends, vals = self.records(chrom)
            if not self._max_cached:
                result = np.full(end - start, np.nan, dtype=np.float64)
                selected = np.flatnonzero((ends > start) & (starts < end))
                for i in selected:
                    result[max(start, int(starts[i])) - start:min(end, int(ends[i])) - start] = vals[i]
                return result
            dense = np.full(self._chroms[chrom], np.nan, dtype=np.float64)
            for a, b, val in zip(starts, ends, vals):
                dense[int(a):int(b)] = val
            dense.flags.writeable = False
            self._dense[chrom] = dense
            while len(self._dense) > self._max_cached:
                self._dense.popitem(last=False)
        self._dense.move_to_end(chrom)
        return self._dense[chrom][start:end].copy()

    def close(self):
        self._dense.clear()
        self._records.clear()
        self._blob = b""
        self._closed = True

    def __enter__(self):
        self._ensure_open()
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self.close()


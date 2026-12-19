from __future__ import annotations

__all__ = ["SamEntry"]

import re
from bisect import bisect_right
from collections.abc import Sequence

from .models import Qual

# Compiled once at module load — reused across every SamEntry instance.
_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
_AMPLICON_RE = re.compile(r"(Amp_[0-9]+)")

# Sentinel returned by the CIGAR lookup for reference positions that the read
# does not span. A read index of -1 means the reference base is deleted/skipped.
_MISSING = None


class SamEntry:
    """Wraps a SAM record with convenience helpers used during variant aggregation.

    The CIGAR is represented as a small list of reference/query blocks instead
    of a ``{reference_position: read_position}`` dictionary. The dictionary
    version cost ~100 KB per 1 kb read, which made whole-SAM loading impractical
    for real sample sizes. Blocks are indexed with ``bisect`` and use O(number
    of CIGAR ops) memory per read.
    """

    def __init__(self, line: str, collapsed_read_counts: bool = False) -> None:
        """Parse a single SAM line and cache derived attributes that the pipeline needs."""
        self.raw = line.strip()
        self.fields = self.raw.split("\t")
        self.identifier = self.fields[0]
        self.flag = int(self.fields[1])
        self.reference = self.fields[2]
        self.coordinate = int(self.fields[3])
        self.map_quality = int(self.fields[4])
        self.cigar = self.fields[5]
        self.sequence = self.fields[9]
        self.quality_string = self.fields[10]
        self.options = self.fields[11:]
        self.orientation = self._determine_orientation()
        self.collapsed_read_counts = collapsed_read_counts
        self.occurences = self._parse_occurences()

        cigar_ops = _CIGAR_RE.findall(self.cigar)
        self._reference_covered_length = self._compute_reference_covered_length(cigar_ops)
        self._reference_end = (
            self.coordinate + self._reference_covered_length - 1
            if self._reference_covered_length
            else self.coordinate - 1
        )
        self._cigar_blocks, self._block_starts = self._build_cigar_blocks(cigar_ops)

        # Quality decoding is only needed when --min-baseq is enabled. Keep the
        # raw string (already part of ``fields``) and build the numeric array lazily.
        self._quality_cache: Qual | None = None
        self.amplicon = self._parse_amplicon()

    @property
    def reference_end(self) -> int:
        """Last reference position spanned by the CIGAR (inclusive)."""
        return self._reference_end

    @property
    def _quality(self) -> Qual:
        """Lazily decode the SAM quality string on first use."""
        if self._quality_cache is None:
            self._quality_cache = Qual(self.quality_string, "sanger")
        return self._quality_cache

    def _determine_orientation(self) -> str:
        """Return whether the read is mapped to the forward or reverse strand."""
        if self.flag & 16:
            return "R"
        return "F"

    def _parse_occurences(self) -> int:
        """Return how many observations this SAM row represents.

        By default each row counts once. With ``collapsed_read_counts``, a
        read name ending in ``_<digits>`` is treated as that many duplicates.
        """
        if not self.collapsed_read_counts:
            return 1
        parts = self.identifier.split("_")
        tail = parts[-1]
        if tail.isdigit():
            return max(1, int(tail))
        return 1

    @staticmethod
    def _compute_reference_covered_length(cigar_ops: list[tuple[str, str]]) -> int:
        """Sum the CIGAR operations that consume reference bases to get coverage."""
        total = 0
        for length, op in cigar_ops:
            if op in "MDN=X":
                total += int(length)
        return total

    def _build_cigar_blocks(
        self, cigar_ops: list[tuple[str, str]]
    ) -> tuple[list[tuple[int, int, int, bool]], list[int]]:
        """Build compact (ref_start, ref_end, read_start, is_gap) query blocks.

        The previous implementation stored one dict entry per reference base.
        Blocks keep exactly the same lookup semantics with much less memory:
        reference positions outside every block are absent, positions inside a
        D/N block map to a gap, and M/=/X positions map linearly to the query.
        """
        blocks: list[tuple[int, int, int, bool]] = []
        starts: list[int] = []
        ref_pos = self.coordinate
        read_pos = 0
        for length_str, op in cigar_ops:
            length = int(length_str)
            if op in "M=X":
                blocks.append((ref_pos, ref_pos + length, read_pos, False))
                starts.append(ref_pos)
                ref_pos += length
                read_pos += length
            elif op == "I":
                # I consumes the query only; D/N consume the reference only.
                read_pos += length
            elif op in "DN":
                blocks.append((ref_pos, ref_pos + length, -1, True))
                starts.append(ref_pos)
                ref_pos += length
            elif op == "S":
                read_pos += length
            # H and P consume neither
        return blocks, starts

    def _block_index(self, reference_position: int) -> int | None:
        """Return the CIGAR block covering ``reference_position``, or None."""
        index = bisect_right(self._block_starts, reference_position) - 1
        if index < 0:
            return _MISSING
        if reference_position >= self._cigar_blocks[index][1]:
            return _MISSING
        return index

    def _read_index(self, reference_position: int) -> int | None:
        """Map a reference position to a query index, -1 for a gap, or None.

        ``None`` means the position is outside the aligned reference span.
        """
        index = self._block_index(reference_position)
        if index is None:
            return _MISSING
        ref_start, _ref_end, read_start, is_gap = self._cigar_blocks[index]
        if is_gap:
            return -1
        return read_start + (reference_position - ref_start)

    def _parse_amplicon(self) -> str:
        """Extract the amplicon tag embedded in the read identifier, if present."""
        match = _AMPLICON_RE.search(self.identifier)
        if match:
            return match.group(1)
        return "Amp_NONE"

    def covers(self, position: int) -> bool:
        """Check whether this read spans the requested reference position."""
        return self.coordinate <= position <= self._reference_end

    def _codon_ref_positions(
        self, position: int, positions: Sequence[int] | None = None
    ) -> tuple[int, int, int]:
        """Resolve the three reference bases of a codon.

        ``positions`` is the actual part coordinates (needed when a codon
        crosses a multi-interval junction). Consecutive ``position..+2`` is
        used only when the caller does not supply them.
        """
        if positions is not None:
            coords = tuple(int(p) for p in positions)
            if len(coords) != 3:
                raise ValueError("codon positions must contain exactly three coordinates")
            return coords[0], coords[1], coords[2]
        return position, position + 1, position + 2

    def codon_at(self, position: int, positions: Sequence[int] | None = None) -> str | None:
        """Return the codon at the given reference coordinates using the CIGAR-aware mapping."""
        coords = self._codon_ref_positions(position, positions)

        # Fast path: the common consecutive codon fully inside one M/=/X block.
        if coords[1] == coords[0] + 1 and coords[2] == coords[0] + 2:
            block = self._block_index(coords[0])
            if block is not None:
                ref_start, ref_end, read_start, is_gap = self._cigar_blocks[block]
                if not is_gap and coords[2] < ref_end:
                    start = read_start + (coords[0] - ref_start)
                    return self.sequence[start : start + 3]

        bases = []
        for ref_pos in coords:
            read_idx = self._read_index(ref_pos)
            if read_idx is None:
                return None
            bases.append("-" if read_idx < 0 else self.sequence[read_idx])
        return "".join(bases)

    def codon_qualities_at(
        self, position: int, positions: Sequence[int] | None = None
    ) -> list[float] | None:
        """Return Phred-like qualities for the three codon bases, or None if any is missing/gapped."""
        quals: list[float] = []
        for ref_pos in self._codon_ref_positions(position, positions):
            read_idx = self._read_index(ref_pos)
            if read_idx is None or read_idx < 0:
                return None
            quals.append(self._quality.return_quality_by_pos(read_idx))
        return quals

    def is_mapped(self) -> bool:
        """True when the read is not flagged as unmapped."""
        return not (self.flag & 4)

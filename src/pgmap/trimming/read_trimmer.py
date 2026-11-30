from collections.abc import Iterable

from pgmap.io.fastx_reader import read_fastq
from pgmap.model.paired_read import PairedRead
from pgmap.model.trim_strategy import (
    DEFAULT_THREE_READ_TRIM_STRATEGY,
    DEFAULT_TWO_READ_TRIM_STRATEGY,
    TrimStrategy,
)


def two_read_trim(R1_path: str, I1_path: str, ) -> Iterable[PairedRead]:
    """
    Trim raw fastqs into PairedReads using a hardcoded two read strategy. Streams from a file and uses O(1) memory.

    Attributes:
        fastq_paths (list[str]): A list of paths to raw fastq files to trim from.
        trim_strategy (TrimStrategy): A TrimStrategy object describing how to trim the raw reads.

    Yields:
        candidates (PairedRead): Trimmed paired reads.
    """
    # TODO include some kind of citation or link to the two read sequencing strategy?
    yield from trim([R1_path, I1_path], DEFAULT_TWO_READ_TRIM_STRATEGY)


def three_read_trim(R1_path: str, R2_path: str, I1_path: str) -> Iterable[PairedRead]:
    """
    Trim raw fastqs into PairedReads using a hardcoded three read strategy. Streams from a file and uses O(1) memory.

    Attributes:
        fastq_paths (list[str]): A list of paths to raw fastq files to trim from.
        trim_strategy (TrimStrategy): A TrimStrategy object describing how to trim the raw reads.

    Yields:
        candidates (PairedRead): Trimmed paired reads.
    """
    # TODO include some kind of citation or link to the three read sequencing strategy?
    yield from trim([R1_path, R2_path, I1_path], DEFAULT_THREE_READ_TRIM_STRATEGY)


def trim(fastq_paths: list[str], trim_strategy: TrimStrategy) -> Iterable[PairedRead]:
    """
    Trim raw fastqs into PairedReads. Uses O(1) memory. Streams from a file and uses O(1) memory.

    Attributes:
        fastq_paths (list[str]): A list of paths to raw fastq files to trim from.
        trim_strategy (TrimStrategy): A TrimStrategy object describing how to trim the raw reads.

    Yields:
        candidates (PairedRead): Trimmed paired reads.
    """
    yield from trim_from_iterables(list(map(read_fastq, fastq_paths)), trim_strategy)


def trim_from_iterables(sequence_iterables: list[Iterable[str]], trim_strategy: TrimStrategy) -> Iterable[PairedRead]:
    """
    Trim sequence iterables into PairedReads. Uses O(1) memory. Streams from iterables and uses O(1) memory.

    Attributes:
        sequence_iterables (list[Iterable[str]]): A list sequence iterables to trim from.
        trim_strategy (TrimStrategy): A TrimStrategy object describing how to trim the raw reads.

    Yields:
        candidates (PairedRead): Trimmed paired reads.
    """
    for raw in zip(*list(sequence_iterables)):
        candidate = PairedRead(gRNA1_candidate=raw[trim_strategy.gRNA1.file_index][trim_strategy.gRNA1.start:trim_strategy.gRNA1.end],
                               gRNA2_candidate=raw[trim_strategy.gRNA2.file_index][trim_strategy.gRNA2.start:trim_strategy.gRNA2.end],
                               barcode_candidate=raw[trim_strategy.barcode.file_index][trim_strategy.barcode.start:trim_strategy.barcode.end])

        yield candidate

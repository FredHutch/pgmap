def revcomp(sequence: str) -> str:
    """
    Reverse complement a genomic sequence.

    Args:
        sequence (str): The raw sequence.

    Returns:
        revcomp_sequence (str): The reverse complement sequence.

    Raises:
        ValueError: if sequence is not composed of only ATCG
    """
    builder = []

    for base in reversed(sequence):
        if base == 'A':
            builder.append('T')
        elif base == 'T':
            builder.append('A')
        elif base == 'C':
            builder.append('G')
        elif base == 'G':
            builder.append('C')
        else:
            raise ValueError(f"Attempted to reverse complement sequence {sequence} with unknown base: {base}")

    return "".join(builder)

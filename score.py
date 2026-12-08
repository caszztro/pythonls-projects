#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import sys, math #, re, os

#what to improve:
#besides writing the location of the sliding window, also write the sequence (e.g: 10 - 21 (ATGGCGCTAGAC): 5.91975107932112)
#fix OS errors (filenotfound) -> use with (...) as


def matrixparsing(filename: str) -> dict:
    """Computation of position matrix from a TRANSFAC file.

    Args:
        filename: Name or path of TRANSFAC format file.

    Returns:
        Dictionary mapping base counts in A-C-G-T order for all 
        positions in the matrix

    Raises:
        ValueError: If file is not TRANSFAC or has been corrupted.
    """
    try:
        infile = open(filename, "r")

    except FileNotFoundError:
        print("Error in file: There is at least one entry without valid ID")
        sys.exit(1)

    #setting the vars
    inMatrix = False
    matrix = dict()
    i = 0

    for line in infile:
        #starting line
        if line.startswith("PO"):
            inMatrix = True
        #ending line
        elif line.startswith("XX"):
            inMatrix = False
        elif inMatrix:
            vals = line.strip().split()
            #adds only the numbers in float format
            matrix[i] = [int(val) for val in vals[1:5] if val.strip() != ""]
            i += 1

    infile.close()

    if len(matrix) == 0:
        raise ValueError("Error in the file: Not a TRANSFAC file or has been corrupted.")

    return matrix

def logmatrix(matrix: dict, prior: float = 0.25, pseudo: bool = False, normalized: bool = False) -> None:
    """Construct a log matrix from a position count matrix in place.

    Args:
        matrix: Dictionary mapping positions to base count lists (A, C, G, T).
        prior: Pseudocount prior for base 'A' as a float strictly between 0
            and 0.5. Defaults to 0.25.
        pseudo: If True, stop after adding pseudocounts without normalizing
            or taking logs.
        normalized: If True, stop after normalizing rows without taking logs.

    Raises:
        ValueError: If the prior is not in the range.
    """
    if prior <= 0 or prior >= 0.5:
        raise ValueError(f"Error in the prior {prior}: The prior must be between 0 and 0.5 (not included)")

    #for A C G T
    priorlist = [prior, 0.5 - prior, 0.5 - prior, prior]

    rowsums = list()
    rowsum = 0

    #for the pseudocount matrix, sums are as preparation for the normalized matrix
    for position in matrix.values():
        for j in range(len(priorlist)):
            position[j] += priorlist[j]
            rowsum += position[j]
        rowsums.append(rowsum)
        rowsum = 0

    #if only pseudocounts matrix is needed
    if pseudo:
        return 

    #building the normalized matrix
    #loops both the matrix and the row sums list
    for position, i in zip(matrix.values(), range(len(rowsums))):
        #loops through the row
        for j in range(len(priorlist)):
            #makes the % of each position (position/rowsum)
            position[j] /= rowsums[i]    

    #if only the normalized matrix is needed
    if normalized:
        return

    #building the log matrix
    for position in matrix.values():
        for j in range(len(priorlist)):
            position[j] = math.log2(position[j]/priorlist[j])

def fastaread(filename: str) -> tuple[list, list]:
    """Reads a fasta file by given filename and returns a list with headers and a list with sequences.
    
    Args:
        filename: Name or path of FASTA format file.

    Returns:
        List of all headers and list of all sequences

    Raises:
        FileNotFoundError: If ``filename`` cannot be found.
        ValueError: If the length of the sequence and header lists don't match.
    """
    headers = []
    sequences = []

    try:
        with open(filename, "r") as infile:
            for line in infile:    
                if line.startswith('>'):
                    headers.append(line.rstrip())
                    sequences.append('')

                elif len(sequences) == 0:
                    continue        # ignore leading non header in file

                else:
                    sequences[-1] += ''.join(line.split())

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filename}") from err    
    
    if len(headers) != len(sequences):
        raise ValueError("Error in the file: Number of headers and sequences don't match")

    return headers, sequences


def seqlikelihood(matrix: dict, sequence: str, threshold: float) -> dict:
    """Score sliding windows of a sequence against a position matrix and
    return window ranges exceeding a threshold.

    Args:
        matrix: Dictionary mapping position keys to 4-element score lists
            ordered by bases A, C, G, and T.
        sequence: Nucleotide sequence to scan with a window of length
            equal to or larger than len(matrix).
        threshold: Minimum window score required to include the window in
            the returned dictionary.

    Returns:
        Dictionary mapping "start - end" window ranges to their summed
        scores for windows where score > threshold.

    Raises:
        ValueError: If sequence is shorter than len(matrix) or contains
            any character outside A, C, G, and T.
    """

    if len(sequence) < len(matrix):
        raise ValueError("Error in the sequence: Must be at least of the same length as the matrix's height")

    bases = {"A": 0,
             "C": 1,
             "G": 2,
             "T": 3}

    #the sliding window can't go over the end - last position covers all the final bases
    maxpositions = len(sequence) - len(matrix) + 1
    likely = dict()

    s = 0
    while s < maxpositions:
        #sliding window 
        windowscore = 0
        substring = ""
        for position, j in zip(matrix.keys(), range(s, s + len(matrix))):
            if sequence[j].upper() not in bases:
                raise ValueError("Error in the file: Unknown base has been found.")

            windowscore += matrix[position][bases[sequence[j]]]
            substring += sequence[j]

        if windowscore > threshold:
            likely[f"{s+1} - {s+len(matrix)}"] = [substring, windowscore]

        s += 1

    return likely


def filelikelihood(matrixfilename: str, 
                   sequencefilename: str, 
                   filenameout: str,  
                   threshold: float, 
                   prior: float = 0.25,
                   pseudo: bool = False, 
                   normalized : bool = False,
                ) -> None:
    """Compute sliding-window sequence scores from a matrix and FASTA file
    and write the results to an output file.

    Args:
        matrixfilename: Path to the input position matrix file.
        sequencefilename: Path to the input FASTA sequence file.
        filenameout: Path to the output file where results are written.
        prior: Pseudocount prior for base 'A' as a float strictly between 0
            and 0.5.
        threshold: Minimum window score required to report a sequence window.
        pseudo: If True, write the pseudocount matrix instead of scoring
            sequences.
        normalized: If True, write the normalized probability matrix instead
            of scoring sequences.

    Raises:
        ValueError: Propagated from matrix/sequence validation when priors,
            sequence lengths, or bases are invalid.
        OSError: Propagated if an input or output file cannot be opened or
            written.
    """

    headers, sequences = fastaread(sequencefilename)
    matrix = matrixparsing(matrixfilename)
    logmatrix(matrix, prior=prior, pseudo=pseudo, normalized=normalized)

    outfile = open(filenameout, "w")

    if pseudo or normalized:
        outfile.write("A    C   G   T\n")
        for position in matrix.values():
            line = "\t".join(str(val) for val in position)
            outfile.write(f"{line}\n")
        outfile.close()
        return    

    for i in range(len(sequences)):
        likely = seqlikelihood(matrix, sequences[i], threshold)
        outfile.write(f"{headers[i]}\n")
        for window in likely.keys():
            outfile.write(f"{window} ({likely[window][0]}): {likely[window][1]}\n")
        outfile.write("\n")

    outfile.close()


filelikelihood("data/transfac_M00302.txt", "data/transfac.fsa", "scoretest.txt", 5, 0.31)
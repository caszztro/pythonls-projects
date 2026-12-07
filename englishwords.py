#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
#import re , math, sys, os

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

def wordlooking(fastafile: str, wordfile: str, filenameout: str, threshold: int = 5, minLen: int = 3, maxLen: int = 10) -> None:
    """Search FASTA protein sequences for words and write matching entries to a file.

    Args:
        fastafile: Path to the input FASTA file containing protein sequences.
        wordfile: Path to the cleaned word list file (one word per line).
        filenameout: Path to the output file where matching entries are written.
        threshold: Minimum amount of total letters in a sequence for it to be considered
        minLen: Minimum length of the words to look for. Defaults to 3.
        maxLen: Minimum length of the words to look for. Defaults to 4.
    
    Raises:
        FileNotFoundError: If ``fastafile`` or ``wordfile`` cannot be found.
    """
    #loading words
    wordsSet = set()
    try:
        with open(wordfile, "r") as infile:
            for line in infile:
                word = line.strip().upper()
                if minLen <= len(word) <= maxLen:
                    wordsSet.add(word)
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {wordfile}") from err    
    
    #loading sequnces
    headers, sequences = fastaread(fastafile)

    with open(filenameout, "w") as outfile:
        for i in range(len(sequences)):
            #safeguard for sequences that aren't uppercase
            seq = sequences[i].upper()
            foundWords = []

            # we go from the start of the sequene and look for words in "substrings" -> much faster
            for start in range(len(seq)):
                # checks all poss lengths from max length (10 for example) to min length (3, but 2 in the range as it's non inclusive)
                for length in range(maxLen, minLen-1, -1):
                    end = start + length
                    #skips index errors
                    if end <= len(seq):
                        piece = seq[start:end]
                        if piece in wordsSet:
                            foundWords.append(piece)
                            # stops at the longest match
                            break

            # adds total letters
            totalLetters = 0
            for w in foundWords:
                totalLetters += len(w)

            if totalLetters >= threshold:
                outfile.write(f"{headers[i]}\t" + ", ".join(foundWords) + "\n")

                # writing sequence
                for pos in range(0, len(seq), 60):
                    outfile.write(seq[pos:pos + 60] + "\n")
                outfile.write("\n")

#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

#cleaning the word file

def cleanwordfile(filenamein: str, filenameout: str, minVal : int = 3, maxVal: int = 10) -> None:
    """Filter a word list file for candidate amino-acid words and write them sorted.

    Args:
        filenamein: Path to the raw input word list file.
        filenameout: Path to the cleaned output word list file.
        min: Minimum allowed word length, inclusive. Defaults to 3.
        max: Maximum allowed word length, inclusive. Defaults to 10.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
    """
    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            wordsSet = set()

            for line in infile:
                skip = False
                line = line.strip().upper()

                #we want 3-10 letters long words
                if len(line) < minVal or len(line) > maxVal:
                    skip = True
                #protein sequences don't contain ', -, _, () or any of these letters
                elif re.search(r"[BJOUXZ()_'.\-]", line):
                    skip = True
                #sequences can't contain digits
                elif re.search(r"\d", line):
                    skip = True

                if not skip:
                    wordsSet.add(line)

            sortedWords = sorted(wordsSet)

            for word in sortedWords:
                outfile.write(word)
                outfile.write("\n")

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err      

def uniprottofasta(filenamein: str, filenameout: str) -> None:
    """Converts a UNIPROT file into a plain ID/sequence FASTA file.

    Args:
        filenamein: Path to the input UniProt file.
        filenameout: Path to the output FASTA file to write.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If an entry lacks a valid ``ID`` token or its parsed sequence
            length does not match the count declared on the ``SQ`` line.
    """
    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            for line in infile:

                #always the first line of a new entry, so we save regardless
                if line.startswith("ID"):
                    inSeq = False
                    sequence = ""
                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entryID = match.group(1) 
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                #if we reach the sequence part and we don't want to skip
                elif line.startswith("SQ "):
                    inSeq = True
                    #gets the expected number of aminoacids
                    words = line.split()
                    numAa = int(words[2])       

                elif line.startswith("//"):
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entryID}: got {len(sequence)} aa, expected {numAa} aa")

                    outfile.write(f">{entryID}\n")

                    #writing in chunks of 60 bases
                    while sequence != "":
                        outfile.write(sequence[:60] + "\n")                 
                        sequence = sequence[60:]   
                    outfile.write("\n")                   

                elif inSeq :
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err      

uniprottofasta("uniprot_sprot.dat", "uniprot.fsa")
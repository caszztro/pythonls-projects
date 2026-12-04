#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

#what to improve:
#make a fasta writing func to avoid repeating the same code
#adjust with pH (this might be tough)
#filter with metadata (e.g, top 100 most positive human proteins)
#max protein length filter

def sortbycharge(filenamein: str, filenameout: str, amount: int = 1000, negative: bool = False) -> None:
    """Rank UniProt entries by positive net charge and write the top sequences to a FASTA file.

    Args:
        filenamein: Path to the input UniProt file.
        filenameout: Path to the output FASTA file to write.
        amount: Maximum number of highest-charge entries to write. Defaults to 1000.
        negative: Sorts by negative charge. Defaults to false.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If amount is non-positive, if an ``ID`` line is malformed or a parsed sequence length
            does not match the expected count from its ``SQ`` header line.
    """
    if amount < 0:
        raise ValueError(f"Error in the amount {amount}: must be positive")

    try:
        with open(filenamein, "r") as infile:

            inSeq = False
            masterdict = dict()

            for line in infile:

                if line.startswith("ID"):

                    #the ID is surrounded by whitespaces and is composed of wordchars
                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entry_id = match.group(1) 
                        masterdict[entry_id] = list()
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                elif line.startswith("SQ "):
                    sequence = str()
                    inSeq = True
                    words = line.split()
                    numAa = int(words[2])       #gets the expected number of aminoacids


                elif line.startswith("//"):
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entry_id}: got {len(sequence)} aa, expected {numAa} aa")

                    posCount = sum(sequence.count(aa) for aa in "KRH")
                    negCount = sum(sequence.count(aa) for aa in "DE")
                    charge = posCount - negCount

                    masterdict[entry_id].extend([charge, sequence])


                elif inSeq:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence
                    

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Error in filename: Input file not found: {filenamein}") from err


    #sorts the ids by charge
    if negative:
        #in ascending order, if we want the most negative
        sortedIDS = sorted(masterdict.keys(), key=lambda k: masterdict[k][0])
    else:
        #in descending order, if we want the most positive
        sortedIDS = sorted(masterdict.keys(), key=lambda k: masterdict[k][0], reverse=True)

    if amount < len(sortedIDS):
        print("Non-fatal error in the amount: There are less entries than the amount input - writing all sequences")

    with open(filenameout, "w") as outfile:
        for i in range(amount):
            #gets the id and writes the header in the right format
            desiredID = sortedIDS[i]
            outfile.write(f">{desiredID}\tCharge:{masterdict[desiredID][0]}\n")

            #writes the sequence in the right format
            sequence = masterdict[desiredID][1]
            while sequence != "":
                outfile.write(sequence[:60] + "\n")                 
                sequence = sequence[60:]   
            outfile.write("\n")     



def sortbychargenorm(filenamein: str, filenameout: str, amount: int = 1000, negative: bool = False) -> None:
    """Rank UniProt entries by positive net charge per molecular weight and write top matches to FASTA.

    Args:
        filenamein: Path to the input UniProt flat file.
        filenameout: Path to the output FASTA file to write.
        amount: Maximum number of highest-ratio entries to write. Defaults to 1000.
        negative: Sorts by negative charge. Defaults to false.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If ``amount`` is negative, an ``ID`` line is malformed, or a
            parsed sequence length does not match the expected amino acid count on
            its ``SQ`` header line.
    """

    if amount < 0:
        raise ValueError(f"Error in the amount {amount}: must be positive")

    try:
        with open(filenamein, "r") as infile:

            inSeq = False
            masterdict = dict()

            for line in infile:

                if line.startswith("ID"):

                    #the ID is surrounded by whitespaces and is composed of wordchars
                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entry_id = match.group(1) 
                        masterdict[entry_id] = list()
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                elif line.startswith("SQ "):
                    sequence = str()
                    inSeq = True

                    words = line.split()
                    numAa = int(words[2])       #gets the expected number of aminoacids
                    mw = int(words[4])          #gets the molecular weight


                elif line.startswith("//"):
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entry_id}: got {len(sequence)} aa, expected {numAa} aa")

                    posCount = sum(sequence.count(aa) for aa in "KRH")
                    negCount = sum(sequence.count(aa) for aa in "DE")
                    charge = posCount - negCount

                    masterdict[entry_id].extend([charge, sequence, mw])


                elif inSeq:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence
                    

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err


    #sorts the ids by net charge by mw (descending and ascending order respectively)
    if negative:
        sortedIDS = sorted(masterdict.keys(), key=lambda k: (masterdict[k][0]/masterdict[k][2]))
    else:
        sortedIDS = sorted(masterdict.keys(), key=lambda k: (masterdict[k][0]/masterdict[k][2]), reverse=True)

    if len(sortedIDS) < amount:
        print("Non-fatal error in the amount: There are less entries than the amount input - writing all sequences")

    with open(filenameout, "w") as outfile:
        for i in range(amount):
            #gets the id and writes the header in the right format
            desiredID = sortedIDS[i]
            outfile.write(f">{desiredID}\tMW:{masterdict[desiredID][2]}\tCharge:{masterdict[desiredID][0]}\n")

            #writes sequence in the right format
            sequence = masterdict[desiredID][1]
            while sequence != "":
                outfile.write(sequence[:60] + "\n")                 
                sequence = sequence[60:]   
            outfile.write("\n")     

#sortbychargenorm("uniprot_sprot.dat", "postest4.txt", 100, True)

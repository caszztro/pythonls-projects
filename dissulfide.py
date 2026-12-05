#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

def dissulfidefinder(filenamein: str, filenameout: str, domain: str, maxlength: int = 150, minlength: int = 1) -> None:
    """Filter UniProt entries by taxonomic domain and intrachain disulfide bridges to FASTA.

    Args:
        filenamein: Path to the input UniProt flat file.
        filenameout: Path to the output FASTA file to write.
        domain: Target taxonomic domain or lineage label to match on ``OC`` lines.
        maxlength: Maximum allowed sequence length in amino acids. Defaults to 150 amino acids.
        minlength: Minimum allowed sequence length in amino acids. Defaults to 1 amino acid.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If ``domain`` is not supported, an ``ID`` line is
            malformed, or a parsed sequence length does not match its ``SQ``
            header count.
    """

    possibleDomains = ["Archaea", "Eukarya", "Eukaryota", "Viruses", "other sequences", "unclassified sequences"]

    if domain not in possibleDomains:
        raise ValueError(f"Error in domain: {domain} is not a valid domain!")

    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            for line in infile:

                if line.startswith("ID"):

                    #new entry, we reset the vars
                    inSeq, correctDomain, intrachain, invalidSeq = False, False, False, False
                    cystPositions = set()

                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entry_id = match.group(1) 
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")
                    
                elif line.startswith("OC"):
                    #searches for a match of the desired species in the OS line
                    if re.search(domain, line):
                        #if it's our species
                        correctDomain = True  

                elif line.startswith("FT   DISULFID") and correctDomain:
                    vals = line.split()
                    #saves the positions of the dissulfid to check later if they're "C"
                    n1, n2 = int(vals[2]), int(vals[3])
                    cystPositions.update([n1, n2])

                    #if there's no interchain and both numbers are different, it's intrachain -> saves
                    if not re.search(r"[Ii]nterchain", line) and n1 != n2:
                        intrachain = True

                elif line.startswith("SQ ") and correctDomain and intrachain:
                    inSeq = True
                    sequence = str()

                    words = line.split()
                    numAa = int(words[2])       #gets the expected number of aminoacids

                #if we reach the end of the entry and we DON'T want to skip this entry
                elif line.startswith("//") and correctDomain and intrachain:
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entry_id}: got {len(sequence)} aa, expected {numAa} aa")

                    #length checking
                    if len(sequence) < minlength or len(sequence) > maxlength:
                        invalidSeq = True

                    #cysteine checking
                    for position in cystPositions:
                        if sequence[position - 1] != "C":
                            invalidSeq = True

                    if not invalidSeq:
                        outfile.write(f">{entry_id}\t{len(sequence)} aa\n")
                        #writing in chunks of 60 bases
                        while sequence != "":
                            outfile.write(sequence[:60] + "\n")                 
                            sequence = sequence[60:]   
                        outfile.write("\n")                   
                        #resets for next sequence
                        sequence = str()

                elif inSeq and correctDomain and intrachain:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Error in filename: Input file not found: {filenamein}") from err


#dissulfidefinder("uniprot_sprot.dat", "distest2.fsa", "Viruses")
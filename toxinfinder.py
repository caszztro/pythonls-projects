#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

#what to improve:
#not all animals produce venom in "venom glands", adjust tissue specificity

def toxinfinder(filenamein: str, filenameout: str, taxa: str)-> None:
    """Extract toxin sequences for a target taxon from a UniProt/Swiss-Prot file to FASTA.

    Args:
        filenamein: Path to the input UniProt/Swiss-Prot ``.dat`` file.
        filenameout: Path to the output FASTA file to write.
        species: Taxonomic string or pattern searched for on ``OC`` lines (for
            example, ``"Araneae"``).

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If an entry lacks a valid ``ID`` token or its sequence
            length does not match the count declared on the ``SQ`` line.
    """
    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            for line in infile:

                #always the first line of a new entry, so we save regardless
                if line.startswith("ID"):
                    #resets all vars
                    inSeq, inFunc, inTS, inSim = False, False, False, False
                    skip = True
                    sequence = ""
                    counter = 0
                    if re.search(r"\s+(\w+)\s+", line):
                        entryID = re.search(r"\s+(\w+)\s+", line).group(1) 
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                elif line.startswith("OC"):
                    #will skip unless we find our taxa
                    if re.search(taxa, line):
                        skip = False

                elif line.startswith("CC   -!- FUNCTION:") and not skip:
                    inFunc = True
                    inTS, inSim = False, False
                    if re.search("toxin", line, re.IGNORECASE):
                        counter += 1
                        #we only want it to count ONCE per section
                        inFunc = False

                elif line.startswith("CC   -!- TISSUE SPECIFICITY:") and not skip:
                    inTS = True
                    inFunc, inSim = False, False
                    if re.search("venom gland", line, re.IGNORECASE):
                        counter += 1
                        inTS = False

                elif line.startswith("CC   -!- SIMILARITY:") and not skip:
                    inSim = True
                    inFunc, inTS = False, False
                    if re.search("toxin", line, re.IGNORECASE):
                        counter += 1
                        inSim = False

                elif line.startswith("CC   -!-") and not skip:
                    inFunc, inTS, inSim = False, False, False

                elif line.startswith("SQ ") and not skip:
                    inFunc, inTS, inSim = False, False, False
                    if counter >= 2:
                        inSeq = True
                        #gets the expected number of aminoacids
                        words = line.split()
                        numAa = int(words[2])
                    else:
                        skip = True 

                elif line.startswith("//") and not skip:
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entryID}: got {len(sequence)} aa, expected {numAa} aa")

                    outfile.write(f">{entryID}\n")

                    #writing in chunks of 60 bases
                    for pos in range(0, len(sequence), 60):
                        outfile.write(sequence[pos:pos + 60] + "\n")
                    outfile.write("\n")      

                elif inFunc and not skip:
                    if re.search("toxin", line, re.IGNORECASE):
                        counter += 1
                        #we only want it to count ONCE per section
                        inFunc = False        

                elif inTS and not skip:
                    if re.search("venom gland", line, re.IGNORECASE):
                        counter += 1
                        inTS = False

                elif inSim and not skip:
                    if re.search("toxin", line, re.IGNORECASE):
                        counter += 1
                        inSim = False

                elif inSeq and not skip:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence
    
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err

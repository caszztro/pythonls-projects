#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

#what to improve
#fix variable naming
#add cell locations 
#add more information to the header

def multiregions(filenamein: str, filenameout: str, species: str)-> None:
    """Filter a UniProt file writing in FASTA format only the entries of the desired species
    and with sufficient experimental evidence.

    Note: Experimental evidence code ``ECO:0000269`` within the
    ``SUBCELLULAR LOCATION`` comment section.

    Args:
        filenamein: Path to the input UniProt flat file.
        filenameout: Path to the output FASTA file to write.
        species: Species name or regex pattern to match against ``OS`` lines.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If an entry does not have a valid ID or if a retained entry's parsed sequence length does not match
            the expected amino acid count on its ``SQ`` header line.
    """

    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            expConf = "ECO:0000269"

            for line in infile:

                #always the first line of a new entry, so we save regardless
                if line.startswith("ID"):

                    #sets/resets all flags and list
                    skip = False
                    inCC = False
                    inSeq = False
                    countList = []
                    #the ID is surrounded by whitespaces and is composed of wordchars
                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entry_id = match.group(1) 
                    else:
                        infile.close()
                        outfile.close()
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                elif line.startswith("OS"):
                    #searches for a match of the desired species in the OS line
                    if not re.search(species, line):
                        #if it's not our species, we will skip this entry
                        skip = True  

                #we're in the cc lines, we need to look for the experimentally confirmed entries, we need at least 2
                elif line.startswith("CC   -!- SUBCELLULAR LOCATION:") and not skip:
                    inCC = True

                    #looks for matches and adds them to a list, we'll compute the len of the list at the end
                    #and if len > 1, all good, else we skip
                    lineFindings = re.findall(expConf, line)
                    if lineFindings is not None:
                        countList.extend(lineFindings)

                #marks the end of the desired cc lines
                #if the line is another CC -!- line, if it's just not a CC line or has the "Note =" part basically
                elif not skip and inCC and (line.startswith("CC   -!- ") or not line.startswith("CC   ") or re.search("Note=",line)):

                    inCC = False
                    if len(countList) <= 1:
                        #if there's 0 or 1 items in the list, it's not enough, so we skip this entry
                        skip = True

                #if we reach the sequence part and we don't want to skip
                elif line.startswith("SQ ") and not skip:
                    inSeq = True
                    sequence = str()

                    words = line.split()
                    numAa = int(words[2])       #gets the expected number of aminoacids

                #if we reach the end of the entry and we DON'T want to skip this entry
                elif line.startswith("//") and not skip:
                    inSeq = False
                    if len(sequence) != numAa:
                        infile.close()
                        outfile.close()
                        raise ValueError(f"Error in {entry_id}: got {len(sequence)} aa, expected {numAa} aa")

                    outfile.write(f">{entry_id}\n")
                    #writing in chunks of 60 bases
                    while sequence != "":
                        outfile.write(sequence[:60] + "\n")                 
                        sequence = sequence[60:]   
                    outfile.write("\n")                   
                    #resets for next sequence
                    sequence = str()
                    skip = False

                #if we're in the middle of the desired cc lines and we're not skipping
                elif inCC and not skip:

                    #same as before
                    lineFindings = re.findall(expConf, line)
                    if lineFindings is not None:
                        countList.extend(lineFindings)

                #if we're in the mid of the sequence and we're not skipping
                elif inSeq and not skip:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence
                
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err

#multiregions("uniprot_sprot.dat", "megatest2.txt", "Mus musculus")
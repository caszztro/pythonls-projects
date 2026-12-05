#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os

#what to improve
#add cell locations 

def location(entry: str) -> set:
    """Extract subcellular locations supported by ``ECO:0000269`` evidence.

    Args:
        entry: Subcellular location text from a UniProt entry.

    Returns:
        A set of location strings backed by ``ECO:0000269`` evidence.

    Raises:
        ValueError: If splitting ``entry`` raises a ``ValueError``.
    """

    expLocations = set()

    #separates all locations in the subcellular locations
    try:
        locations = entry.split("}")
    except ValueError as err:
        raise ValueError("Error in subcellular locations: File is not Uniprot or has been corrupted") from err

    for i in range(len(locations)):
        sublocations = locations[i].split("{")
        #avoids IndexErrors
        if len(sublocations) > 1:
            if re.search("ECO:0000269", sublocations[1]):
                expLocations.add(sublocations[0])

    return expLocations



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

            for line in infile:

                #always the first line of a new entry, so we save regardless
                if line.startswith("ID"):

                    #sets/resets all flags and list
                    skip, inCC, inSeq = False, False, False
                    countSet = set()
                    locString, sequence = str(), str()
                    #the ID is surrounded by whitespaces and is composed of wordchars
                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entryID = match.group(1) 
                    else:
                        raise ValueError("Error in file: There is at least one entry without valid ID")

                elif line.startswith("OS"):
                    #searches for a match of the desired species in the OS line
                    if not re.search(species, line, re.IGNORECASE):
                        #if it's not our species, we will skip this entry
                        skip = True  

                #we're in the cc lines, we need to look for the experimentally confirmed entries, we need at least 2
                elif line.startswith("CC   -!- SUBCELLULAR LOCATION:") and not skip:
                    inCC = True
                    vals = line.split()
                    #we don't want the "CC..." part
                    locString += " ".join(vals[4:])

                #marks the end of the desired cc lines
                #if the line is another CC -!- line, if it's just not a CC line or has the "Note =" part basically
                elif not skip and inCC and re.search("Note=",line):
                    inCC = False
                    vals = line.split()

                    #might be necessary values before the Note=
                    for i in range(len(vals)):
                        if re.search("Note=", vals[i]):
                            break
                    #if i > 1: -> will recheck if this is needed later
                    locString += " ".join(vals[:i])
                    countSet = location(locString)

                elif not skip and inCC and(line.startswith("CC   -!- ") or not line.startswith("CC   ")):
                    inCC = False
                    countSet = location(locString)

                #if we reach the sequence part and we don't want to skip
                elif line.startswith("SQ ") and not skip:
                    if len(countSet) <= 1:
                        #if there's 0 or 1 items in the list, it's not enough, so we skip this entry
                        skip = True

                    inSeq = True
                    #gets the expected number of aminoacids
                    words = line.split()
                    numAa = int(words[2])       

                #if we reach the end of the entry and we DON'T want to skip this entry
                elif line.startswith("//") and not skip:
                    inSeq = False
                    if len(sequence) != numAa:
                        raise ValueError(f"Error in {entryID}: got {len(sequence)} aa, expected {numAa} aa")

                    #locs = " ".join(countSet) -> preparing for having the locs in the header, not doing it now
                    #outfile.write(f">{entryID}\t{locs}\n")
                    outfile.write(f">{entryID}\n")

                    #writing in chunks of 60 bases
                    while sequence != "":
                        outfile.write(sequence[:60] + "\n")                 
                        sequence = sequence[60:]   
                    outfile.write("\n")                   

                #if we're in the middle of the desired cc lines and we're not skipping
                elif inCC and not skip:
                    vals = line.split()
                    locString += " ".join(vals[1:])

                #if we're in the mid of the sequence and we're not skipping
                elif inSeq and not skip:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence
                
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err

multiregions("uniprot_sprot.dat", "megatest3.txt", "Homo sapiens")
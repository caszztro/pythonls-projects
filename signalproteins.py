#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
import re #, math, sys, os


def signalproteins(filenamein: str, filenameout: str, species: str) -> None:

    try:
        with open(filenamein, "r") as infile, open(filenameout, "w") as outfile:

            for line in infile:

                if line.startswith("ID"):

                    #new entry, we reset the vars
                    signal = False
                    propeptide = False
                    correctSpecies = False
                    inSeq = False

                    match = re.search(r"\s+(\w+)\s+", line)
                    if match:
                        entry_id = match.group(1) 
                    else:
                        infile.close()
                        outfile.close()
                        raise ValueError("Error in file: There is at least one entry without valid ID")
                    
                elif line.startswith("OS"):
                    #searches for a match of the desired species in the OS line
                    if re.search(species, line):
                        #if it's our species
                        correctSpecies = True  
                #if we have a signal peptide
                elif line.startswith("FT") and correctSpecies and re.search("SIGNAL", line):
                    signal = True

                #if there's a propeptide and there's a signal peptide before
                elif line.startswith("FT") and re.search("PROPEP", line) and signal and correctSpecies:
                    propeptide = True

                #if we reach the sequence part and there's at least a signal peptide or a propeptide
                elif line.startswith("SQ ") and signal and correctSpecies:
                    inSeq = True
                    sequence = str()

                    words = line.split()
                    numAa = int(words[2])       #gets the expected number of aminoacids

                #if we reach the end of the entry and we DON'T want to skip this entry
                elif line.startswith("//") and signal and correctSpecies:
                    inSeq = False
                    if len(sequence) != numAa:
                        infile.close()
                        outfile.close()
                        raise ValueError(f"Error in {entry_id}: got {len(sequence)} aa, expected {numAa} aa")

                    #we remove the first peptide (signal)
                    sequence = sequence[1:]
                    if propeptide:
                        #if there's also a propeptide, we also remove it
                        sequence = sequence[1:]

                    outfile.write(f">{entry_id}\n")
                    #writing in chunks of 60 bases
                    while sequence != "":
                        outfile.write(sequence[:60] + "\n")                 
                        sequence = sequence[60:]   
                    outfile.write("\n")                   
                    #resets for next sequence
                    sequence = str()

                elif inSeq and signal and correctSpecies:
                    words = line.split()
                    sequence += "".join(words)  #getting rid of the whitespaces between the aminoacid sequence

    
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Error in filename: Input file not found: {filenamein}") from err


signalproteins("uniprot_sprot.dat", "testsignal.txt", "Homo sapiens")
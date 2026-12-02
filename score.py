#!/usr/bin/env python3

#LIBRARIES
import sys

#input is:
#fasta file
#transfac matrix table
# "a" prior
#score threshold

def matrixparsing(filename:str) -> dict:
    """Given an input TRANSFAC file, returns a dictionary where 
    the keys correspond to the position and the values the base counts in A C G T order"""
    try:
        infile = open(filename, "r")

    except FileNotFoundError:
        print("File doesn't exist")
        sys.exit(1)

    #setting the vars
    inMatrix = False
    matrix = dict()
    i = 0

    for line in infile:
        if line.startswith("PO"):
            inMatrix = True
        #no more needed info from here
        elif line.startswith("XX"):
            inMatrix = False
        elif inMatrix:
            vals = line.strip().split()
            matrix[i] = [int(val) for val in vals[1:5] if val.strip() != ""]
            i += 1

    infile.close()

    return matrix


def pseudomatrix(matrix:dict, prior:float) -> None:
    """Given a prior and a matrix, adds the prior to the matrix"""

    if prior <= 0 or prior >= 0.5:
        raise ValueError("The prior must be between 0 and 0.5 (not included)")

    priorlist = [prior, prior, 0.5 - prior, 0.5 - prior]

    for position in matrix.values():
        for j in range(len(priorlist)):
            position[j] += priorlist[j]


testmatrix = matrixparsing("transfac_M00302.txt")
pseudomatrix(testmatrix, 0.19)
print(testmatrix)


def normalizematrix(matrix):
    pass

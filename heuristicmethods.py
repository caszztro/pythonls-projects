#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
#import re , math, sys, os
import random #exception to other projects, will also use this

def filegenerator(filenameout: str, consumers: int, numItems: int, minVal: float = 0, maxVal: float = 100) -> None:
    """Generate a input file of consumer count and items.

    Args:
        filenameout: Path to the output text file to write.
        consumers: Number of consumers to record in the header line.
        numItems: Number of item values to generate and write.
        minVal: Lower bound of the distribution (must be non-negative and
            less than or equal to ``maxVal``). Defaults to 0.
        maxVal: Upper bound of the distribution (must be non-negative and
            greater than or equal to ``minVal``). Defaults to 100.

    Raises:
        ValueError: If ``consumers`` or ``numItems`` is not an integer value, if
            ``minVal`` or ``maxVal`` is negative, or if ``minVal`` is greater than ``maxVal``.
    """
    #error handling
    if not isinstance(consumers, int):
        raise ValueError(f"Error in consumers: The value {consumers} must be an integer.")
    if not numItems.is_integer():
        raise ValueError(f"Error in items: The value {numItems} must be an integer.")
    if minVal < 0 or maxVal < 0:
        raise ValueError(f"Error in range: Both {minVal} and {maxVal} must be positive.")
    if minVal > maxVal:
        raise ValueError(f"Error in range: The minimum {minVal} must be smaller than the maximum {maxVal}")

    #item generation
    items = list()

    for i in range(numItems):
        #using triangular, as we don't want only integers
        items.append(random.triangular(minVal, maxVal))

    #file writing
    with open(filenameout, "w") as outfile:
        outfile.write(f"Consumers: {consumers}\n")
        for item in items:
            #limiting to 1 decimal point
            outfile.write(f"{item:.1f}\n")

def methodwriting(header: str, methodDict: dict, filenameout: str, items: int, mode: str = "w") -> None:
    """Writes the summary table of a heuristic method.

    Args:
        header: Title describing the heuristic method.
        methodDict: Mapping of consumer labels to lists where index ``0`` holds
            the total assigned load and subsequent elements hold individual items.
        filenameout: Path to the output file to write or append.
        items: Total number of items available.
        mode: File open mode passed to ``open()``. Defaults to ``"w"``
    """
    #computes the minimum and maximum values as well as the difference between them to add to the header
    minVal, maxVal = float("inf"), float("-inf")

    for consumer in methodDict.keys():
        if methodDict[consumer][0] > maxVal:
            maxVal = methodDict[consumer][0]
        if methodDict[consumer][0] < minVal:
            minVal = methodDict[consumer][0]

    difference = maxVal - minVal

    with open(filenameout, mode) as outfile:
        #header writing
        outfile.write(f"{header}\tRange: {minVal:.1f}-{maxVal:.1f}\tDifference: {difference:.1f}\n")
        #consumer line writng
        for consumer in methodDict.keys():
            outfile.write(f"{consumer}\t")
        outfile.write("\n")

        #writing all the values, (+1 just in the extreme chance, ALL values go to the same consumer)
        for i in range(1, items+1):
            line = ""
            for consumer in methodDict.keys():
                try:
                    line += f"{methodDict[consumer][i]}\t"
                except IndexError:
                    pass
            #there are varying amounts of values for each consumer, if we're done with all, it breaks
            if not line.strip():
                break
            else:
                outfile.write(f"{line}\n")

        #writing the separator
        outfile.write("-----\t" * len(methodDict))
        outfile.write("\n")

        #writing the sums
        line = ""
        for consumer in methodDict.keys():
            line += f"{methodDict[consumer][0]:.1f}\t"
        outfile.write(f"{line}\n")
        outfile.write("\n")


def heuristicmethods(filenamein: str, filenameout: str):
    """Run load-balancing heuristics (Random Assignment, Round Robin, Min-Max Round Robin, Reverse Round Robin and Least Load)
      on item weights and write results.

    Args:
        filenamein: Path to the input text file containing a ``Consumers: <n>``
            header line followed by numeric item weights.
        filenameout: Path to output text file where the summary tables will be written.

    Raises:
        FileNotFoundError: If ``filenamein`` cannot be found.
        ValueError: If the consumer header is missing or invalid, or if a
            non-header line cannot be parsed as a float.
    """
    try:
        with open(filenamein, "r") as infile:
            items = list()

            for line in infile:

                if line.startswith("Consumers:"):
                    vals = line.strip().split()

                    #catching index errors
                    if len(vals) <= 1:
                        raise ValueError("Error in file: File is not of the correct format or has been corrupted." \
                        "Please ensure a number of consumers is specified in the header.")
                    
                    try:
                        consumers = int(vals[1])
                    except ValueError as err:
                        raise ValueError("Error in file: File is not of the correct format or has been corrupted." \
                        "Please ensure the number of consumers is a positive integer.")
                else:
                    try:
                        #gets all values from items
                        items.append(float(line.strip()))
                    except ValueError as err:
                        raise ValueError("Error in file: File is not of the correct format or has been corrupted" \
                        "Please ensure all lines, except header, consist solely of a number.") from err

    except FileNotFoundError as err:
        raise FileNotFoundError(f"Error in filename: Input file not found: {filenamein}") from err

    #building the consumer list, with a letter (or more) associated with each consumer
    alphabet = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
    consumList = list()

    #if there's less than 26 consumers, they all can be represented by 1 letter
    if consumers <= len(alphabet):
        for i in range(consumers):
            consumList.append(alphabet[i])

    #if not, first 26 are 1 letter and 2 letters after (AA, AB, AC...)
    else:
        for i in range(len(alphabet)):
            consumList.append(alphabet[i])
        remaining = consumers - len(alphabet)

        i = 0
        while remaining > len(alphabet):
            for j in range(len(alphabet)):
                consumList.append(f"{alphabet[i]}{alphabet[j]}")
            i += 1
            remaining -= len(alphabet)

        #the rest
        for j in range(remaining):
            consumList.append(f"{alphabet[i]}{alphabet[j]}")

    #RANDOMIZED ASSIGNMENT

    #the first item of all lists will be the sum of all subsequent items -> easier for the end
    randomDict = {key: [0] for key in consumList}

    for item in items:
        #assigns each item to a random consumer
        chosen = random.choice(consumList)
        randomDict[chosen][0] += item
        randomDict[chosen].append(item)

    #ROUND ROBIN

    robinDict = {key: [0] for key in consumList}
    #shuffles a random order for picking
    pickingOrder = consumList.copy()
    random.shuffle(pickingOrder)
    #we want from biggest to smallest - will be used for all methods onward
    sortedItems = sorted(items, reverse=True)

    i = 0
    for item in sortedItems:
        chosen = pickingOrder[i]
        robinDict[chosen][0] += item
        robinDict[chosen].append(item)

        i += 1
        #all have chosen, so restarts
        if i == len(pickingOrder):
            i = 0

    #MIN-MAX ROUND ROBIN
    minmaxDict = {key: [0] for key in consumList}
    pickingOrder = consumList.copy()
    random.shuffle(pickingOrder)

    left = 0
    right = len(sortedItems) - 1
    roundNum = 0

    while left <= right:
        #bool to know when we pick the largest or the smallest
        pickingLargest = (roundNum % 2 == 0)

        for consumer in pickingOrder:
            if left > right:
                break

            if pickingLargest:
                piece = sortedItems[left]
                left += 1
            else:
                piece = sortedItems[right]
                right -= 1

            minmaxDict[consumer][0] += piece
            minmaxDict[consumer].append(piece)

        roundNum += 1

    #REVERSE ROUND ROBIN
    reverseDict = {key: [0] for key in consumList}
    pickingOrder = consumList.copy()
    random.shuffle(pickingOrder)
    #we have both a shuffled order and also a reverse of that shuffled order
    reverseOrder = list(reversed(pickingOrder))
    reversing = False

    i = 0
    for item in sortedItems:
        if not reversing:
            chosen = pickingOrder[i]
            reverseDict[chosen][0] += item
            reverseDict[chosen].append(item)

            i += 1
            if i == len(consumList):
                i = 0
                reversing = True
        else:
            chosen = reverseOrder[i]
            reverseDict[chosen][0] += item
            reverseDict[chosen].append(item)
            i += 1
            if i == len(reverseOrder):
                i = 0
                reversing = False

    #LEAST LOAD

    leastDict = {key: [0] for key in consumList}

    minVal = float("inf")
    minPos = ""

    for item in sortedItems:
        #finding the position with the smallest sum
        for key in leastDict.keys():
            if leastDict[key][0] < minVal:
                minVal = leastDict[key][0]
                minPos = key

        #adds the item to the list and to the sum
        leastDict[minPos][0] += item
        leastDict[minPos].append(item)
        #now that is the "minimum value" (technically isn't obviously)
        minVal = leastDict[minPos][0]

    #outfile writing

    methodwriting("Method: Random Assignment", randomDict, filenameout, items=len(items))
    methodwriting("Method: Round Robin", robinDict, filenameout, items=len(items), mode = "a")
    methodwriting("Method: Min-Max Round Robin", minmaxDict, filenameout, items=len(items), mode = "a")
    methodwriting("Method: Reverse Round Robin", reverseDict, filenameout, items=len(items), mode = "a")
    methodwriting("Method: Least Load", leastDict, filenameout, items=len(items), mode = "a")

        
        

        







    



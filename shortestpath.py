#!/usr/bin/env python3

#LIBRARIES -> the goal is to use only these
#import re, math, sys, os

def graphconstruction(filenamein: str) -> tuple[int, list, dict]:
    """Build an undirected weighted graph representation from a tab-separated edge file.

    Args:
        filenamein: Path to the input tab-separated file containing three columns
            per line: source node, target node, and numeric edge weight.

    Returns:
        A three-element tuple ``(numVertices, edges, vertices)`` where
        ``numVertices`` is the total count of unique nodes, ``edges`` is a list
        of ``[u, v, float_weight]`` entries for both directions, and ``vertices``
        maps each uppercase node name to its integer index.

    Raises:
        FileNotFoundError: If ``filenamein`` does not exist.
        ValueError: If any line does not have exactly three tab-separated fields
            or if an edge weight cannot be converted to ``float``.
    """
    try:
        with open(filenamein, "r") as infile:

            numVertices = 0
            edges = list()
            vertices = dict()

            for line in infile:

                vals = line.strip().split("\t")

                if len(vals) != 3:
                    raise ValueError("Error in file: The file is not of correct format or has been corrupted. " \
                    "Please ensure all lines are in the following format (vertice   vertice    weight)")

                if vals[0].upper() not in vertices:
                    vertices[vals[0].upper()] = numVertices
                    numVertices += 1

                if vals[1].upper() not in vertices:
                    vertices[vals[1].upper()] = numVertices
                    numVertices += 1

                try:
                    #turning to weight to float as it doesn't necessarily have to be an integer
                    edges.append([vertices[vals[0].upper()], vertices[vals[1].upper()], float(vals[2])])
                    edges.append([vertices[vals[1].upper()], vertices[vals[0].upper()], float(vals[2])])

                except ValueError as err:
                    raise ValueError(f"Error in file: The vertice pair {vals[0]} - {vals[1]} is not of correct format or has been corrupted. " \
                    "Please ensure its weight is of numeric type.") from err

        return numVertices, edges, vertices
    
    except FileNotFoundError as err:
        raise FileNotFoundError(f"Input file not found: {filenamein}") from err


def bellmanford(numVertices: int, edges: list, vertices: dict, source: str) -> tuple[list, list]:
    """Compute shortest-path distances and predecessors from a source node using Bellman-Ford.

    Args:
        numVertices: Total number of vertices in the graph.
        edges: List of weighted directed edges formatted as ``[u, v, wt]``, where
            ``u`` and ``v`` are integer vertex indices and ``wt`` is the edge weight.
        vertices: Mapping from node name strings to their integer vertex indices.
        source: Name of the starting node present in ``vertices``.

    Returns:
        A tuple ``(distances, predecessors)`` where ``distances[i]`` is the shortest
        path cost from ``source`` to vertex ``i`` and ``predecessors[i]`` is the
        previous vertex index on that path (or ``None`` if unset).
    """
    sourceNum = vertices[source]
    distances = [float("inf")] * numVertices
    predecessors = [None] * numVertices
    distances[sourceNum] = 0

    for i in range(numVertices):
        for edge in edges:
            u, v, wt = edge

            if distances[u] != float("inf") and distances[u] + wt < distances[v]:

                if i == numVertices:
                    return [-1]

                distances[v] = distances[u] + wt
                predecessors[v] = u

    return distances, predecessors

def pathbuilding(predecessors: list, source: int, target: str) -> list:
    """Reconstruct the node-index path from ``source`` to ``target`` using predecessors.
    
    Args:
        predecessors: List mapping each vertex index to its predecessor vertex
            index on the shortest path, or ``None`` if no predecessor is set.
        source: Integer vertex index of the starting node.
        target: Integer vertex index of the destination node.

    Returns:
        A list of integer vertex indices starting with ``source`` and ending with
        ``target``, or ``[]`` if no valid path exists.
    """
    if source == target:
        return [source]

    path = list()
    #starts from the target and goes to the source
    current = target
    visited = set()

    while current is not None:

        if current in visited:
            #if it's a cycle/loop, it can't reach target
            return []
        
        visited.add(current)
        path.append(current)

        #ends when it reaches the source
        if current == source:
            #reverses so the source is the first item
            path.reverse()
            return path

        current = predecessors[current]

    #if it reaches None (no predecessor) without hitting the source, there's no path
    return []

def shortestpath(filenamein: str, source: str, ending: str):
    """Find and format the shortest path between two named nodes in a graph file.

    Args:
        filenamein: Path to the tab-separated weighted edge file.
        source: Name of the starting node.
        ending: Name of the destination node.

    Returns:
        A status message indicating if a node name is missing, if no path exists
        between ``source`` and ``ending``, or the formatted shortest path and
        total weight.
    """
    numVertices, edges, vertices = graphconstruction(filenamein)

    source, ending = source.strip().upper(), ending.strip().upper()

    if source not in vertices:
        return f"No node named {source}"
    elif ending not in vertices:
        return f"No node named {ending}"

    distances, predecessors = bellmanford(numVertices, edges, vertices, source)

    sourceNum, endingNum = vertices[source], vertices[ending]

    pathList = pathbuilding(predecessors, sourceNum, endingNum)

    if not pathList:
        return f"There is no path between {source} and {ending}"

    #building the path as a string
    path = ""
    for i in range(len(pathList)):
        #we have the value but we need the key
        key =  [k for k, v in vertices.items() if v == pathList[i]]
        path += f"{"".join(key)} -> "
    path = path.strip("-> ")

    return f"Shortest path: {path}, weight: {distances[endingNum]}"
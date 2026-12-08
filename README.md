# Life Science Python Projects

Repository for all optional projects from the `Python Programming for Life Science`course from DTU. These are only my resolutions and they were done as a way to prepare for the exam.

Beyond solving the projects, I aimed to add more functionalities to each project, with some still to be implemented. All changes are documented below.

All project ideas can be found [here](https://teaching.healthtech.dtu.dk/22118/index.php/Mini_projects) and all rights go to Peter Wad Sackett, the course responsible.

## Project Descriptions

### Project 1 - [Score sequence data with a PSSM](score.py)

Converts a TRANSFAC position frequency matrix into a log-likelihood Position Specific Scoring Matrix (PSSM) and scans DNA FASTA sequences to report motif occurrences scoring above a chosen threshold.

#### Inputs and Outputs
- **Inputs** a DNA FASTA file ([example](https://www.bioinformatics.nl/tools/crab_fasta.html)), a TRANSFAC position frequency matrix (files can be retrieved from [here](https://gene-regulation.com/pub/databases.html), a prior probability for the base "A" and a score threshold.
- Furthermore, if specified, instead of writing the PSSM matrix, the TRANSFAC matrix is transformed into a pseudo-count matrix or a normalized pseudo-count matrix.

- **Outputs** a file specifying the positions for each sequence where the sliding-window scores are above the threshold.

#### Additional functionalities
- Specification of type of matrix returned.
- Outputs both the positions and their location (e.g., 26 - 37 (CAGAGGCAAAGG): 5.906)

### Project 2 - [Human genes with activities in more than one region of the cell](regions.py)

Finds genes of a specified species in a multi-entry UNIPROT file which are experimentally proven to be targeted in more than one cellular region.

#### Inputs and Outputs
- **Inputs** a UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)) and desired species.
- **Outputs** a FASTA file with the ID and sequence of all genes that fit the specifications.

#### Additional functionalities
- Specification of desired species (not limited to `Homo sapiens`).

### Project 3 - [Heuristic methods for fair sharing](heuristicmethods.py)

Distributes items to a number of consumers considering 5 different methods (Random Assignment, Round Robin, Max-Min Round Robin, Reverse Round Robin and Least Load). 

Unlike the other projects, the input file is also generated here.

#### Inputs and Outputs - First File (Input)
- **Inputs** the number of consumers, number of items, and the minimum and maximum values for the items.
- **Outputs** a text file with the number of consumers and list of items with values in the range specified.

#### Inputs and Outputs - Second File (Output)
- **Inputs** the file generated beforehand.
- **Outputs** a text file with table summaries of the heuristic methods applied to the list of items.

#### Additional functionalities
- Specification of the range of values and respective difference in each method in the header.

### Project 4 - [Find the mature part of human genes with a signal peptide](signalproteins.py)

Finds genes of a specified species in a multi-entry UNIPROT file with a signal peptide (and a propeptide, if applicable).

#### Inputs and Outputs
- **Inputs** a UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)) and desired species.
- **Outputs** a FASTA file with the ID and sequence of all genes that fit the specifications.

#### Additional functionalities
- Specification of desired species (not limited to `Homo sapiens`).

### Project 5 - [Find short virus genes with disulfid bridges](disulfid.py)

Finds genes of a specified domain and length, in a multi-entry UNIPROT file, that contain intrachain disulfid bridges.

#### Inputs and Outputs
- **Inputs** a UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)), desired domain (e.g., `Viruses` or `Archaea`).
- Furthermore, minimum and maximum gene length can also be specified.

- **Outputs** a FASTA file with the ID, gene length, and sequence of all genes that fit the specifications.

#### Additional functionalities
- Specification of desired domain (not limited to `Viruses`).
- Specification of desired gene length (not limited to maximum of 150 amino acids).

### Project 6 - [Fun with biology - find english words](englishwords.py)

Finds words present in the sequences in a FASTA file.

This project also consists of two files: one made for [preparing the word file and converting UNIPROT files to FASTA](wordsfilecleaning.py) and other for [finding said words in the sequences](englishwords.py).

#### Inputs and Outputs - Word File 
- **Inputs** text file with one word per line, minimum and maximum length for the words.
- **Outputs** a clean text file with words with specified lengths and without specific characters.

#### Inputs and Outputs - FASTA File 
- **Inputs** UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)).
- **Outputs** a FASTA file with the ID and sequences of all entries.

#### Inputs and Outputs - Final File 
- **Inputs** a FASTA file, a word file, a threshold for the minimum total amount of letters for a sequence to be considered, and minimum and maximum length for the words.
- **Outputs** a FASTA file with the ID, found words and sequences of all entries that apply.

#### Additional functionalities
- Specification of minimum and maximum length for the words.
- Specification of threshold for total amount of letters needed.

### Project 7 - [Spider toxins](toxinfinder.py)

Finds all taxon-specific toxins in uniprot and outputs them in a FASTA file.

#### Inputs and Outputs
- **Inputs** UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)) and desired taxon (e.g., `Araneae`)
- **Outputs** a FASTA file with the ID and sequence of all entries that are classified as toxins according to the project.

#### Additional functionalities
- Specification of desired taxon (not limited to `Araneae`)

### Project 8 - [Positive proteins](sortbycharge.py)

Ranks the top $N$ sequences in a multi-entry UNIPROT file by `net charge` or by `net charge per molecular weight` at pH 7.

#### Inputs and Outputs
- **Inputs** UNIPROT file (files can be retrieved from [here](https://www.uniprot.org/)), amount of entries to save and whether the list should be ordered by negative charge instead.
- **Outputs** a FASTA file with the ID, charge, and sequence of all sequences that fit the specification.
- Furthermore, molecular weight is also represented in the output if it's ranked by `net charge per molecular weight`

#### Additional functionalities
- Choice between rank by negative or positive charge.
- Specification of amount of sequences to output.

### Project 9 - [Shortest path in a graph](shortestpath.py)

Finds the shortest path in graph. 

#### Inputs and Outputs
- **Inputs** a file with information about nodes and weights, a source and a target node.
- **Outputs**, if applicable, the shortest path between the nodes and its weight.

#### Additional functionalities
- Utilised Bellman-Ford algorithm so non-positive weights can also be used.

### AI Usage 

GenAI was only used to give feedback in already written code and to generate docstrings for the functions.

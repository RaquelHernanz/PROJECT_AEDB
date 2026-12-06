"""
Mutation operators for the genetic MSA algorithm. This module provides 
mutations, which add diversity to the population by changing where the gaps are placed.

Rules for every mutation operator:

- return a new MSA, never modify the original;
- never change the order of the residues;
- keep all rows with the same length;
- finish with clean_alignment;
- return an unchanged copy if the chosen sequence has no gaps.

"""
#-------------------------------------------- IMPORTS -------------------------------------------
import random as r
import utils
from utils import GAP, clean_alignment, print_msa, is_valid_msa


#-------------------------------------------- AUXILIARY FUNCTIONS -------------------------------------------

def find_gap_blocks(sequence: str) -> list[tuple[int, int]]:
    """
    Find the blocks of consecutive gaps in an aligned sequence.

    Parameters
    - sequence: str. A single line of an MSA.

    Returns: list[tuple[int, int]]. List of (start, end) positions of each gap block.

    Example
    seq1:  AC--GT  (2,4)
    seq2:  A-CGGT  (1,2)
    seq3:  -ACGT-  (0,1) and (5,6)

    """
    gap_blocks: list[tuple[int, int]] = []
    start: int = None

    for i in range(len(sequence)):
        if sequence[i] == GAP and start is None:
            start = i

        elif sequence[i] != GAP and start is not None:
            gap_blocks.append((start, i))
            start = None

    if start is not None:
        gap_blocks.append((start, len(sequence)))

    return gap_blocks


#------------------------- Mutation 1 :Gap insertion of random size at a random position on a single sequence ---------------------------

def insert_gap_block(msa: list[str], rng: r.Random) -> list[str]:
    """
    Insert a gap block of random size at a random position of a single sequence.

    Parameters
    - msa : list[str]. Alignment to mutate (must not be modified).
    - rng : random.Random. Random number generator.

    Returns: list[str]. New, valid MSA.

    Example
    With position 3 in sequence 2 chosen and k = 2
      row 2:  -AC + -- + GT-   →  -AC--GT-
      rest:   +"--" in the end →  A-CGGT--
    """

    #Step 1: We are going to copy the msa sequences
    copy: list[str] = list(msa)

    #Step 2: We chose a random sequence
    i: int = rng.randint(0,len(msa)-1)

    #Step3: And from that sequence we chose a random position
    position: int = rng.randint(0, len(msa[i]))

    #Step4: Number of GAPS to add randomly in each iteration of the function, 
    #       between 1-10, not too large
    k: int = rng.randint(1,utils.MAX_INSERT_SIZE) 

    #Step5: Add the GAPS in the sequences
    gaps = GAP*k
    copy[i] = copy[i][:position] + gaps + copy[i][position:]

    for j in range(len(copy)) :
        #We dont want to add again the GAPS from the sequence i
        if j!= i:
            copy[j] = copy[j] + gaps

    return clean_alignment(copy)

#------------------------- Mutation 2:Deletion of a random gap block ---------------------------

def delete_gap_block(msa: list[str], rng: r.Random) -> list[str]:
    """
    Delete a random gap block from a sequence*. 

    *To keep the alignment length intact, a gap block with the same length
    as the removed one is appended at the end of the modified sequence.
    Blocks that already end at the last column are ignored (deleting them
    would give the same sequence), so only rows with at least one
    non-final gap block can be chosen.

    Parameters
    - msa : list[str]. Alignment to mutate (must not be modified).
    - rng : random.Random. Random number generator.

    Returns: list[str]. New, valid MSA.

    Example:
    In row 1 it is detected a block in (2, 4)
      AC--GT  →  ACGT--

    """
    copy: list[str] = list(msa)

    # Step 1: keep, for each row, only the gap blocks that are not at the end
    candidates: list[tuple[int, list[tuple[int, int]]]] = []
    
    for i in range(len(copy)):
        blocks = [b for b in find_gap_blocks(copy[i]) if b[1] != len(copy[i])]
        if blocks:
            candidates.append((i, blocks))

    # Step 2: no deletable block in the whole MSA -> unchanged copy
    if not candidates:
        return copy
    
    # Step 3: choose a row and one of its deletable blocks
    position, blocks = rng.choice(candidates)
    start, end = rng.choice(blocks)

    # Step 4: remove the block and restore the length with gaps at the end
    seq: str = copy[position]
    copy[position] = seq[:start] + seq[end:] + GAP * (end - start)

    # Step 5: remove gap-only columns
    return clean_alignment(copy) 


#---------------- Mutation 7: Move a gap block one position in either direction -------------------

def move_gap_block(msa: list[str], rng: r.Random) -> list[str]:
    """
    Move a gap block one position in either direction.

    Parameters
    - msa : list[str]. Alignment to mutate (must not be modified).
    - rng : random.Random. Random number generator.

    Returns: list[str]. New, valid MSA.

    Example:
    In this sequence the block (2, 4)
      left:   AC--GT  →  A--CGT
      right:  AC--GT  →  ACG--T

    """
    copy: list[str] = list(msa)
    block_with_gaps: list[int] = []

    for j in range(len(msa)):
        if find_gap_blocks(msa[j]) != []:
            block_with_gaps.append(j)

    if block_with_gaps == []:
        return copy

    # Step1: Chose a random position inside block_with_gaps
    pos: int = rng.randint(0, len(block_with_gaps)-1)
    
    #And take the real sequence index stored in that position
    i: int = block_with_gaps[pos]

    #Step 2: Obtain all the GAPS positions inside a sequence
    block_positions: list[tuple[int, int]] = find_gap_blocks(copy[i])

    # K will be used for choosing a random GAP position from the sequence
    k: int = rng.randint(0, len(block_positions)-1)
    (start, end) = block_positions[k]

    #Step3: We will move randomly to the left or right the GAP
    direction: str = ""
    x: int = rng.randint(0,1) #If 0 = LEFT, if 1 = RIGHT
    
    if x == 0:
        direction = "LEFT"
    else:
        direction = "RIGHT"

    #If there is a sequence composed 100% of gaps
    if start == 0 and end == len(copy[i]):
        return copy
    
    """
    We should ckeck if the movement is posible:

    s = 0 → nothing to the left to move because it is the end
    of the sequence (without this check, seq[start-1] = seq[-1] 
    would silently grab the last character)

    With this ckeck: direction ← right
    We can move to the right instead
    """

    if (direction == "LEFT" and start == 0):
        direction = "RIGHT"
    elif (direction == "RIGHT" and end == len(copy[i])):
        direction = "LEFT" 

    seq_copy: str = copy[i]
    new_seq: str = ""


    """
    How the movement works: 
    left:     ""  + -  + A  + CGGT  →  -ACGGT
              (after de start-1) (block) (residue start-1) (desde e)

    right:    A   + C  + -  + GGT   →  AC-GGT
              (before the start) (residue e) (block) (desde end+1)
    """
    if (direction == "LEFT"):
        before = seq_copy[:start-1]
        residue = seq_copy[start-1]
        block = seq_copy[start:end]
        rest = seq_copy[end:]
        new_seq = before + block + residue + rest

    else:
        before = seq_copy[:start]
        block = seq_copy[start:end]
        residue = seq_copy[end]
        rest = seq_copy[end+1:]
        new_seq = before + residue + block + rest

    copy[i] = new_seq

    return clean_alignment(copy)

#---------------- Mutation 15:  Delete gap blocks from multiple sequences at the same position -------------------

def delete_multi_gap_blocks(msa: list[str], rng: r.Random) -> list[str]:
    """
    Delete gap blocks from multiple sequences at the same position.

    A random column that contains a gap in at least one row is chosen
    (gap blocks at the end of a row are ignored). In every row that has
    a gap in that column, the whole gap block covering it is removed and
    the same number of gaps is appended at the end of that row, so all
    rows keep the same length. Rows without a gap in that column are not
    changed. Gap-only columns are then removed.

    Parameters
    - msa : list[str]. Alignment to mutate (must not be modified).
    - rng : random.Random. Random number generator.

    Returns: list[str]. New, valid MSA (unchanged copy if no row has
             a non-final gap block).

    Example (column 2 chosen)
      AC--GT-  →  ACGT---   block (2, 4) removed
      A--CGT-  →  ACGT---   block (1, 3) removed
      ACCGTTA  →  ACCGTTA   no gap in column 2
    """
    copy: list[str] = list(msa)
    length = len(copy[0]) #Length of the sequences

    cols = set() #They have to be unique in this case

    #1. Search for the columns gap blocks
    for row in copy:
        for (start, end) in find_gap_blocks(row):
            if (end != length):
                cols.update(range(start,end)) #Consider we are going from start to end-1

    if (len(cols) == 0):
        return copy

    #2. Select randomly a gap block position where to do the mutation
    choice = rng.choice(sorted(cols))

    # 3. Search for the sequences with the same gap block and exchange it
    for i in range(len(copy)):
        for (start, end) in find_gap_blocks(copy[i]):
            if (start <= choice < end) and end != length:
                copy[i] = copy[i][:start]+copy[i][end:]+GAP*(end-start)
                break
    
    return clean_alignment(copy)
    

#----------------------- MUTATE FUNCTION --------------------------

def mutate(msa: list[str], rng: r.Random):
    """
    Apply one mutation operator chosen at random.

    Parameters
    - msa : list[str]. Alignment to mutate (not modified).
    - rng : random.Random. Random number generator.

    Returns: tuple[list[str], int].
    - new_msa: new, valid MSA.
    - i: key of the mutation used in utils.MUTATION (0 INSERT, 1 DELETE, 2 MOVE, ...).
    """
    #We choose randomly the mutation we apply
    # We can reuse the rng object
    i: int = rng.randint(0,3)
    if (i == 0):
        return insert_gap_block(msa, rng), i
    elif (i == 1):
        return delete_gap_block(msa, rng), i
    elif (i == 2):
        return move_gap_block(msa, rng), i
    else:
        return delete_multi_gap_blocks(msa,rng), i



################################# TEST ###############################################
if __name__ == "__main__":

    msa = ["AC--GT",
           "A-CGGT",
           "-ACGT-"]
    originales = ["ACGT", "ACGGT", "ACGT"]
    rng = r.Random(1) #For this we have a seed of 1 for this test

    # find_gap_blocks
    print(find_gap_blocks("--AC-G---"))   # expected: [(0, 2), (4, 5), (6, 9)]
    print(find_gap_blocks("ACGT"))        # expected: []

    print("\nOriginal:")
    print_msa(msa)

    print("\ninsert_gap_block:")
    resultado = insert_gap_block(msa, rng)
    print_msa(resultado)
    print("¿Valid?", is_valid_msa(resultado, originales))

    print("\ndelete_gap_block:")
    resultado = delete_gap_block(msa, rng)
    print_msa(resultado)
    print("¿Valid?", is_valid_msa(resultado, originales))

    print("\ndelete_gap_block (row 0 has only a final gap):")
    msa2 = ["ACGT--", "AC-GTT"]
    for s in range(5):
        res = delete_gap_block(msa2, r.Random(s))
        print(res, is_valid_msa(res, ["ACGT", "ACGTT"]))
    # expected every time: ['ACGT-', 'ACGTT'] True

    print("\nmove_gap_block:")
    resultado = move_gap_block(msa, rng)
    print_msa(resultado)
    print("¿Valid?", is_valid_msa(resultado, originales))

    print(delete_multi_gap_blocks(["AC-GT", "AC-GT", "ACCGT"], rng))
    # expected: ['ACGT-', 'ACGT-', 'ACCGT']

    print(delete_multi_gap_blocks(["ACGT", "ACGT"], rng))   # ['ACGT', 'ACGT']
    print(delete_multi_gap_blocks(["ACG-", "AC--"], rng))   # ['ACG-', 'AC--']

    print("\nmutate:")
    resultado, i = mutate(msa, rng)
    print_msa(resultado)
    print(i) #Should be 2 or move the gap
    print("¿Valid?", is_valid_msa(resultado, originales))

    print("\n¿Original without changes?", msa == ["AC--GT", "A-CGGT", "-ACGT-"])

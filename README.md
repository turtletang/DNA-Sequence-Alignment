# DNA Sequence Alignment using Dynamic Programming

This project implements two classical dynamic programming algorithms for DNA sequence alignment:

- **Needleman–Wunsch** (Global alignment)  
- **Smith–Waterman** (Local alignment)

We analyze and compare their **theoretical complexity** and **empirical runtime** using Python.

## Features

- Python implementations with traceback
- Runtime analysis on synthetic DNA data (50–10,000 nt)
- Plotting empirical vs. theoretical runtime

## How to Run

1. Install dependencies:

   ```bash
   pip install matplotlib scipy
2. Run experiment:

   ```bash
   python runtime.py
   ```
3. Test codes and visualisation are included in the final reports

## Future Work

- Port to C++ for speed
- Optimize memory (e.g., Hirschberg’s algo)
- Real DNA datasets (e.g., from NCBI)
